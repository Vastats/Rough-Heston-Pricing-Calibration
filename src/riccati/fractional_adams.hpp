#ifndef FRIC_FRAC_ADAMS_HPP
#define FRIC_FRAC_ADAMS_HPP

#include <vector>
#include <complex>

#include "settings.hpp"

/*
Documentation:
Fractional Adams predictor-corrector (Diethelm, Ford & Freed) for the rHeston fractional Riccati equation
    D^alpha h(ksi, t) = F(ksi, h(ksi, t)),   h(ksi, 0) = 0,   t in [0, K*dt]
with
    F(ksi, h) = -1/2 (ksi^2 + i ksi) + gamma (i ksi rho nu - 1) h + (gamma nu)^2 / 2 h^2
on the uniform mesh t_k = k*dt, k = 0..K.
*/

namespace FRic{

    struct AdamsWeights {
        std::vector<double> beta_seq;       // Vector of size K (we only need the difference k-j which is at most K)
        std::vector<double> alpha_interior; // Vector of size K (as appears in MT)
        std::vector<double> alpha_boundary; // Vector of size K+1 (the first element is unused =>
                                            // effectively K elements)
        double alpha_last;

        AdamsWeights(const double alpha, const int K, const double dt);
        /*
            Inputs:
            - alpha -- fractional order (the weights depend on the model only through alpha)
            - K -- step number, (K+1) discretisation points
            - dt -- mesh of the time grid
        */
    };


    class SolverAdams{
        public:

            SolverAdams(NumSet::ModelParams p, const int K);
            // Inputs:
            // - rHeston model parameters p
            // - step number K, (K+1) discretisation points

            std::vector<std::complex<double>> solve(const AdamsWeights& w, const std::complex<double> ksi) const;
            /*
                Inputs:
                - fractional Adams weights w (contains both alphas and betas)
                - ksi

                Output:
                - Vector h of size (K+1) => h[k] = h(ksi, t_k)
            */

        private:
            NumSet::ModelParams par;
            int stepnumber;     // K
            double quad_term;   // (gamma nu)^2 / 2 -- to avoid recomputations

            std::complex<double> F(const std::complex<double> ksi, const std::complex<double> h) const;

            std::complex<double> corrector(const int n, const std::vector<std::complex<double>>& Fvals,
                    const std::complex<double> ksi, const AdamsWeights& w) const;
            /*  Predicts and corrects the next step n = k+1

                Inputs:
                - Fvals -- F(ksi, h_j) for j = 0..n-1 (already computed)
            */
    };
}

#endif
