// lsrtde.hpp
// L-SRTDE: Success Rate-based Adaptive Differential Evolution
// Stanovov & Semenkin, IEEE CEC 2024 (Algorithm 1). Header-only, C++14 or later.
//
// Line numbers in comments refer to Algorithm 1 in the paper.
// Indices are 0-based throughout.

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <exception>
#include <functional>
#include <limits>
#include <mutex>
#include <numeric>
#include <random>
#include <stdexcept>
#include <thread>
#include <vector>


namespace lsrtde {

using Vec = std::vector<double>;
using Objective = std::function<double(const Vec&)>;

struct Options {
    Vec lower, upper;             // box bounds, one entry per parameter (defines D)
    long long max_evals = 0;      // NFE_max; 0 -> 10000 * D
    int pop_init = 0;             // N_max;   0 -> 20 * D
    int pop_min = 4;              // N_min (must be >= 4)
    int mem_size = 5;             // H: number of Cr memory cells
    double kp = 3.0;              // selective pressure for r2
    unsigned long long seed = 12345;
    double target_f = -std::numeric_limits<double>::infinity(); // optional early stop
    std::vector<Vec> initial_points;  // optional warm start (e.g. last calibration)
    std::function<void(int, long long, double)> on_generation;  // optional: (g, NFE, best f)
    // 1 -> exact Algorithm 1 (sequential). >1 -> batched generations: all N
    // trials are built from the start-of-generation population, evaluated in
    // parallel, then selected in order. 0 -> one thread per hardware core.
    // With threads != 1 the objective must be thread-safe; results depend on
    // the seed only, not on the thread count.
    int threads = 1;
};

struct Result {
    Vec x;            // x_top_best
    double f;         // f(x_top_best)
    long long evals;  // NFE used
    int generations;
};

namespace detail {
// Same as std::clamp, which needs C++17.
template <class T>
inline const T& clamp(const T& v, const T& lo, const T& hi) {
    return v < lo ? lo : (hi < v ? hi : v);
}

// Sort population and fitness together, ascending by fitness.
inline void sort_by_fitness(std::vector<Vec>& x, Vec& f) {
    std::vector<size_t> idx(f.size());
    std::iota(idx.begin(), idx.end(), size_t{0});
    std::stable_sort(idx.begin(), idx.end(),
                     [&](size_t a, size_t b) { return f[a] < f[b]; });
    std::vector<Vec> xs;
    Vec fs;
    xs.reserve(x.size());
    fs.reserve(f.size());
    for (size_t id : idx) {
        xs.push_back(std::move(x[id]));
        fs.push_back(f[id]);
    }
    x.swap(xs);
    f.swap(fs);
}

// Run body(0..n-1) on up to `threads` threads (the caller's included).
// The first exception thrown by body is rethrown here.
template <class Body>
inline void parallel_for(int n, int threads, Body&& body) {
    std::atomic<int> next{0};
    std::exception_ptr err;
    std::mutex err_mutex;
    auto worker = [&] {
        for (int i; (i = next++) < n;) {
            try {
                body(i);
            } catch (...) {
                std::lock_guard<std::mutex> lock(err_mutex);
                if (!err) err = std::current_exception();
                next = n;  // stop handing out work
            }
        }
    };
    std::vector<std::thread> pool;
    for (int t = 1; t < std::min(threads, n); ++t) pool.emplace_back(worker);
    worker();
    for (std::thread& th : pool) th.join();
    if (err) std::rethrow_exception(err);
}
}  // namespace detail

inline Result minimize(const Objective& objective, const Options& opt) {
    // ---- Line 1: inputs ----------------------------------------------------
    const int D = static_cast<int>(opt.lower.size());
    if (D == 0 || static_cast<int>(opt.upper.size()) != D)
        throw std::invalid_argument("lower/upper must be non-empty and of equal size");
    for (int j = 0; j < D; ++j)
        if (!(opt.lower[j] < opt.upper[j]))
            throw std::invalid_argument("each lower bound must be < upper bound");
    for (const Vec& p : opt.initial_points)
        if (static_cast<int>(p.size()) != D)
            throw std::invalid_argument("initial_points must have dimension D");

    
    const long long NFE_max = opt.max_evals > 0 ? opt.max_evals : 10000LL * D;
    const int N_max = opt.pop_init > 0 ? opt.pop_init : 20 * D;
    const int N_min = opt.pop_min;
    const int H = opt.mem_size;
    if (N_min < 4 || N_max < N_min || H < 1)
        throw std::invalid_argument("need pop_min >= 4, pop_init >= pop_min, mem_size >= 1");
    if (opt.threads < 0) throw std::invalid_argument("threads must be >= 0");
    const int threads = opt.threads > 0
        ? opt.threads
        : std::max(1, static_cast<int>(std::thread::hardware_concurrency()));

    std::mt19937_64 rng(opt.seed);
    std::uniform_real_distribution<double> U01(0.0, 1.0);
    std::normal_distribution<double> N01(0.0, 1.0);
    auto randi = [&](int m) {  // uniform integer in 0..m-1
        return std::uniform_int_distribution<int>(0, m - 1)(rng);
    };

    long long NFE = 0;
    // Finite sentinel, well below DBL_MAX, so fitness gains stay finite and
    // summable in the Lehmer-mean weights.
    const double BAD = 1e30;
    auto call = [&](const Vec& x) {  // failed evaluations (NaN/inf) count as very bad
        const double v = objective(x);
        return std::isfinite(v) ? v : BAD;
    };
    auto evaluate = [&](const Vec& x) {
        ++NFE;
        return call(x);
    };
    // f[i] = objective(x[i]) for i < n, in parallel when threads > 1.
    auto evaluate_batch = [&](const std::vector<Vec>& x, Vec& f, int n) {
        detail::parallel_for(n, threads, [&](int i) { f[i] = call(x[i]); });
        NFE += n;
    };

    // ---- Lines 3-4: constants and adaptive state --------------------------
    int N = N_max;
    Vec M_Cr(H, 1.0);
    double SR = 0.5;
    int k = 0, g = 0, nc = 0;

    // ---- Lines 5-6: initialization + evaluation ---------------------------
    std::vector<Vec> xnew(N, Vec(D));
    Vec fnew(N);
    for (int i = 0; i < N; ++i) {
        const bool warm = i < static_cast<int>(opt.initial_points.size());
        for (int j = 0; j < D; ++j)
            xnew[i][j] = warm
                ? detail::clamp(opt.initial_points[i][j], opt.lower[j], opt.upper[j])
                : opt.lower[j] + U01(rng) * (opt.upper[j] - opt.lower[j]);
    }
    evaluate_batch(xnew, fnew, N);

    // ---- Line 7: copy to top population (kept sorted: pbest relies on it) -
    std::vector<Vec> xtop = xnew;
    Vec ftop = fnew;
    detail::sort_by_fitness(xtop, ftop);

    std::vector<Vec> xtemp;  // successful trials of this generation
    Vec ftemp, S_Cr, S_df, w;
    // Trials of the current generation: vector, actual Cr, fitness of its base
    // vector x_new[r1], and its own fitness. Sequential mode uses slot 0 only.
    std::vector<Vec> U(threads > 1 ? N_max : 1, Vec(D));
    Vec Cra(U.size()), fbase(U.size()), fu(U.size());

    // ---- Line 8: main loop ------------------------------------------------
    while (NFE < NFE_max && ftop[0] > opt.target_f) {
        // Line 9 (+ reset of x_temp, i.e. m = 1)
        S_Cr.clear(); S_df.clear(); xtemp.clear(); ftemp.clear();

        // Line 10: sort x_new together with its fitness
        detail::sort_by_fitness(xnew, fnew);

        // Line 11: rank weights e^{-kp*i/N}, i = 1..N -> distribution for r2
        w.resize(N);
        for (int i = 0; i < N; ++i) w[i] = std::exp(-opt.kp * (i + 1) / double(N));
        std::discrete_distribution<int> pick_r2(w.begin(), w.end());

        // Lines 13 & 21: depend only on SR, which is fixed during a generation
        const double mF = 0.4 + 0.25 * std::tanh(5.0 * SR);
        const double pb = 0.7 * std::exp(-7.0 * SR);
        const int n_pbest = std::max(2, static_cast<int>(pb * N));  // text: max(2, pb*N)

        // Lines 13-30: build trial for target i into slot t
        auto make_trial = [&](int i, int t) {
            Vec& u = U[t];
            // Lines 14-16: F ~ N(mF, 0.02), resampled until in (0,1)
            double F;
            do { F = mF + 0.02 * N01(rng); } while (F <= 0.0 || F >= 1.0);

            // Lines 17-19: Cr from a random memory cell, clipped to [0,1]
            const int r = randi(H);
            const double Cr = detail::clamp(M_Cr[r] + 0.05 * N01(rng), 0.0, 1.0);

            // Lines 20-26: r1, r2 index x_new; pbest, r3 index x_top
            const int r1 = randi(N);
            int pbest, r2, r3;
            do {
                pbest = randi(n_pbest);
                r2 = pick_r2(rng);
                r3 = randi(N);
            } while (pbest == r1 || r2 == r1 || r3 == r1 ||
                     pbest == r2 || pbest == r3 || r2 == r3);

            // Lines 27-30: mutation (Eq. 7), binomial crossover with the base
            // vector x_new[r1], actual Cr, bound handling
            const Vec& base = xnew[r1];
            const int jrand = randi(D);
            int n_changed = 0;
            for (int j = 0; j < D; ++j) {
                if (U01(rng) < Cr || j == jrand) {
                    double v = base[j]
                             + F * (xtop[pbest][j] - xnew[i][j])
                             + F * (xnew[r2][j] - xtop[r3][j]);
                    // midpoint-target (the paper does not specify a method)
                    if (v < opt.lower[j])      v = 0.5 * (opt.lower[j] + base[j]);
                    else if (v > opt.upper[j]) v = 0.5 * (opt.upper[j] + base[j]);
                    u[j] = v;
                    ++n_changed;
                } else {
                    u[j] = base[j];
                }
            }
            Cra[t] = n_changed / double(D);
            fbase[t] = fnew[r1];
        };

        // Lines 32-40: selection against x_new[r1]. Strict <, as in Algorithm 1
        // (Eq. 8 uses <=, but then BAD-vs-BAD ties count as successes and
        // failed evaluations flood x_new).
        auto select = [&](int t) {
            if (fu[t] < fbase[t]) {
                S_Cr.push_back(Cra[t]);
                S_df.push_back(fbase[t] - fu[t]);
                xtemp.push_back(U[t]);
                ftemp.push_back(fu[t]);
                xnew[nc] = U[t];
                fnew[nc] = fu[t];
                nc = (nc + 1) % N;
            }
        };

        if (threads == 1) {
            // Line 12: exact Algorithm 1; each trial sees earlier replacements
            for (int i = 0; i < N && NFE < NFE_max; ++i) {
                make_trial(i, 0);
                fu[0] = evaluate(U[0]);  // Line 31
                select(0);
            }
        } else {
            // Batched: build all trials from the start-of-generation population,
            // evaluate them in parallel, then select in the original order.
            // A trial is compared with its base vector as it was when the trial
            // was built, even if that slot of x_new was replaced meanwhile.
            const int n = static_cast<int>(std::min<long long>(N, NFE_max - NFE));
            for (int i = 0; i < n; ++i) make_trial(i, i);
            evaluate_batch(U, fu, n);  // Line 31
            for (int i = 0; i < n; ++i) select(i);
        }

        // Success rate for the next generation (missing from the pseudocode)
        const int NS = static_cast<int>(S_Cr.size());
        SR = NS / double(N);

        // Line 42: LPSR
        int N_next = static_cast<int>(std::lround(
            double(N_min - N_max) / double(NFE_max) * double(NFE) + N_max));
        N_next = detail::clamp(N_next, N_min, N);

        // Lines 43-44: merge x_top with x_temp, keep the N_next best
        for (size_t s = 0; s < xtemp.size(); ++s) {
            xtop.push_back(std::move(xtemp[s]));
            ftop.push_back(ftemp[s]);
        }
        detail::sort_by_fitness(xtop, ftop);
        xtop.resize(N_next);
        ftop.resize(N_next);

        // Lines 45-47: shrink x_new by removing its worst members
        if (N_next < N) {
            detail::sort_by_fitness(xnew, fnew);
            xnew.resize(N_next);
            fnew.resize(N_next);
        }

        // Line 48: M_Cr,k update with weighted Lehmer mean (Eqs. 4-5)
        if (NS > 0) {
            const double sum_df = std::accumulate(S_df.begin(), S_df.end(), 0.0);
            const bool equal_w = !(sum_df > 0.0) || !std::isfinite(sum_df);
            double num = 0.0, den = 0.0;
            for (int s = 0; s < NS; ++s) {
                const double wj = equal_w ? 1.0 / NS : S_df[s] / sum_df;
                num += wj * S_Cr[s] * S_Cr[s];
                den += wj * S_Cr[s];
            }
            if (den > 0.0) M_Cr[k] = 0.5 * (M_Cr[k] + num / den);
        }

        // Line 49
        k = (k + 1) % H;
        ++g;
        N = N_next;
        nc %= N;

        if (opt.on_generation) opt.on_generation(g, NFE, ftop[0]);
    }

    // ---- Line 51 ----------------------------------------------------------
    return Result{xtop[0], ftop[0], NFE, g};
}

}  // namespace lsrtde
