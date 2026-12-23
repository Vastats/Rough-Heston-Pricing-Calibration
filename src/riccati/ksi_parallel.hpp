#ifndef FRIC_KSI_PARALLEL_HPP
#define FRIC_KSI_PARALLEL_HPP

#include <vector>
#include <complex>

#include "riccati/fractional_adams.hpp"
#include "settings.hpp"

/*
Documentation:
Parallel (OpenMP) fractional Adams on top of the ksi grid of NumSet:
    ksi_j = j*du + i*omega, j = 0..N   and   t_k = k*dt, k = 0..K   (T_max = K*dt)
Every ksi is an independent Riccati problem => one thread per ksi.
*/

namespace FRic{

    class KsiParallelAdams {
        public:
            KsiParallelAdams(NumSet::ModelParams par, const double omega = NumSet::omega, const int K = NumSet::K,
                const double dt = NumSet::dt);
            // Inputs:
            //        par -- rHeston model parameters
            //        omega -- imaginary shift of the ksi grid (u-grid from NumSet)
            //        K, dt -- step number and mesh, solve on [0, K*dt]

            std::vector<std::vector<std::complex<double>>> solve() const;
            /*
                Output: (N+1) x (K+1) matrix, K as in the initialiser
                - rows are for ksi
                - columns are for t
            */

            const std::vector<std::complex<double>>& grid() const { return ksi; }
            // Output: the (N+1) ksi grid used by solve()

        private:
            NumSet::ModelParams p;
            std::vector<std::complex<double>> ksi;
            int K;
            double dt;
    };
}

#endif
