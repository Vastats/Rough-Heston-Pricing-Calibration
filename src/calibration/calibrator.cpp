#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <string>
#include "calibration/calibrator.hpp"
#include "optimiser/lsrtde.hpp"

namespace Cali{

    CaliResult calibrate(const Mkt::MarketData& mkt, const std::vector<std::vector<double>>& iv_mkt){

        // ---- Checks on the market data ----
        mkt.validate();
        if (mkt.maturity_days.back() > NumSet::T_max_days){
            throw std::invalid_argument("calibrate: longest maturity (" + std::to_string(mkt.maturity_days.back())
                + " days) exceeds NumSet::T_max_days (" + std::to_string(NumSet::T_max_days) + ")");
        }
        if (iv_mkt.size() != mkt.maturity_days.size()){
            throw std::invalid_argument("calibrate: one row of implied volatilities per maturity required");
        }
        int n_quotes = 0;
        for (const auto& row : iv_mkt){
            if (row.size() != mkt.strikes.size()){
                throw std::invalid_argument("calibrate: one implied volatility per strike required");
            }
            for (double iv : row) if (std::isfinite(iv)) n_quotes++;
        }
        if (n_quotes == 0){
            throw std::invalid_argument("calibrate: no market quotes");
        }

        // ---- L-SRTDE ----
        lsrtde::Options opt;
        opt.lower = NumSet::lower;
        opt.upper = NumSet::upper;
        opt.max_evals = NumSet::max_evals;
        opt.seed = NumSet::seed;
        opt.threads = 1;                    // Adams is already parallel over ksi (also: best tracking below is serial)
        lsrtde::Vec x0;
        if (NumSet::use_init){
            const auto& p = NumSet::init_par;
            x0 = {p.gamma, p.rho, p.nu, p.alpha, p.theta, NumSet::init_v_0};
            const char* names[] = {"gamma", "rho", "nu", "alpha", "theta", "v_0"};
            for (size_t j = 0; j < x0.size(); j++){
                if (x0[j] < opt.lower[j] || x0[j] > opt.upper[j]){
                    throw std::invalid_argument(std::string("calibrate: initial ") + names[j] + " = "
                        + std::to_string(x0[j]) + " outside the DE bounds [" + std::to_string(opt.lower[j])
                        + ", " + std::to_string(opt.upper[j]) + "]");
                }
            }
            opt.initial_points = {x0};
        }

        std::printf("Calibration: %d quotes, %zu maturities x %zu strikes, budget %lld evaluations\n",
                    n_quotes, mkt.maturity_days.size(), mkt.strikes.size(), opt.max_evals);
        std::printf("  %8s %6s %15s %9s %9s %9s %9s %9s %9s %9s\n", "evals", "gen", "best objective",
                    "gamma", "rho", "nu", "alpha", "theta", "v_0", "time [s]");
        std::fflush(stdout);

        const auto t0 = std::chrono::steady_clock::now();
        auto elapsed = [&t0](){
            return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        };
        auto print_row = [&](const char* evals, const char* gen, double f, const lsrtde::Vec& x, const char* note){
            std::printf("  %8s %6s %15.8e %9.5f %9.5f %9.5f %9.5f %9.5f %9.5f %9.1f%s\n", evals, gen, f,
                        x[0], x[1], x[2], x[3], x[4], x[5], elapsed(), note);
            std::fflush(stdout);
        };

        // Starting parameters (one evaluation outside the DE budget)
        if (NumSet::use_init){
            print_row("start", "-", objective(x0, mkt, iv_mkt), x0, "");
        }
        else{
            std::printf("  %8s %6s  random initial population (NumSet::use_init = false)\n", "start", "-");
        }

        // Best parameters so far: the DE keeps its best member, so the best evaluated point is the DE's best
        lsrtde::Vec best_x(6, 0.0);
        double best_f = std::numeric_limits<double>::infinity();
        auto loss = [&](const lsrtde::Vec& x){
            const double f = objective(x, mkt, iv_mkt);
            if (f < best_f){
                best_f = f;
                best_x = x;
            }
            return f;
        };

        // Progress: print when the evaluation count passes the next multiple of progress_every
        long long next_report = NumSet::progress_every;
        opt.on_generation = [&](int g, long long nfe, double best){
            if (nfe >= next_report){
                const std::string e = std::to_string(nfe), gs = std::to_string(g);
                print_row(e.c_str(), gs.c_str(), best, best_x, "");
                while (next_report <= nfe) next_report += NumSet::progress_every;
            }
        };

        const lsrtde::Result res = lsrtde::minimize(loss, opt);

        CaliResult out;
        out.par = NumSet::ModelParams{res.x[0], res.x[1], res.x[2], res.x[3], res.x[4]};
        out.v_0 = res.x[5];
        out.objective = res.f;
        out.evals = res.evals;
        out.generations = res.generations;
        out.seconds = elapsed();

        const std::string e = std::to_string(out.evals), gs = std::to_string(out.generations);
        print_row(e.c_str(), gs.c_str(), out.objective, res.x, "  (final)");
        return out;
    }


    CaliResult calibrate_from_csv(const std::string& path){
        const Mkt::IVSurface surf = Mkt::read_iv_csv(path);
        const Mkt::MarketData mkt = Mkt::flat_rate(NumSet::S_0, NumSet::r, surf.maturity_days, surf.strikes);
        return calibrate(mkt, surf.iv);
    }

}
