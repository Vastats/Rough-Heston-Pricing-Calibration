#include <exception>
#include "riccati/ksi_parallel.hpp"

namespace FRic {

    KsiParallelAdams::KsiParallelAdams(NumSet::ModelParams par, const double omega, const int K,
        const double dt)
        : p(par), ksi(NumSet::ksi_grid(omega)), K(K), dt(dt) {}

    std::vector<std::vector<std::complex<double>>> KsiParallelAdams::solve() const {
        AdamsWeights w(p.alpha, K, dt);
        SolverAdams solver(p, K);
        int N = static_cast<int>(ksi.size());
        std::vector<std::vector<std::complex<double>>> results(N);
        std::exception_ptr ep;
        #pragma omp parallel for
        for (int j = 0; j < N; j++) {
            try {
                results[j] = solver.solve(w, ksi[j]);
            } catch (...) {
                #pragma omp critical
                ep = std::current_exception();
            }
        }
        if (ep) std::rethrow_exception(ep);
        return results;
    }

}
