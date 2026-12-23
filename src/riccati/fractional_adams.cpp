#include <cmath>
#include "riccati/fractional_adams.hpp"

using namespace std::complex_literals;

namespace FRic {

    // ----------------------------------------------------------------
    // AdamsWeights
    // ----------------------------------------------------------------
    AdamsWeights::AdamsWeights(const double alpha, const int K, const double dt) {
        double beta  = alpha + 1.0;
        double coeff_beta  = std::pow(dt, alpha) / std::tgamma(alpha + 1);
        double coeff_alpha = std::pow(dt, alpha) / std::tgamma(alpha + 2);

        // --- beta_seq[m] = coeff * ((m+1)^alpha - m^alpha), m = 0..K-1 ---
        beta_seq.resize(K);
        double pow_m  = 0.0;
        double pow_m1 = 1.0;
        beta_seq[0] = coeff_beta * pow_m1;
        for (int m = 1; m < K; m++) {
            pow_m  = pow_m1;
            pow_m1 = std::pow(m + 1.0, alpha);
            beta_seq[m] = coeff_beta * (pow_m1 - pow_m);
        }

        // --- alpha_interior[m] = coeff * ((m+2)^beta + m^beta - 2*(m+1)^beta), m = 0..K-1 ---
        alpha_interior.resize(K);
        pow_m         = 0.0;
        pow_m1        = 1.0;
        double pow_m2 = std::pow(2.0, beta);
        alpha_interior[0] = coeff_alpha * (pow_m2 - 2.0 * pow_m1 + pow_m);
        for (int m = 1; m < K; m++) {
            pow_m  = pow_m1;
            pow_m1 = pow_m2;
            pow_m2 = std::pow(m + 2.0, beta);
            alpha_interior[m] = coeff_alpha * (pow_m2 + pow_m - 2.0 * pow_m1);
        }

        // --- alpha_boundary[n] = a_{0,n} = coeff * ((n-1)^beta - (n-1-alpha)*n^alpha), depends on n ---
        alpha_boundary.resize(K + 1);
        alpha_boundary[0] = 0.0;  // Unused
        for (int n = 1; n <= K; n++) {
            alpha_boundary[n] = coeff_alpha * (std::pow(n - 1.0, beta)
                              - (n - 1 - alpha) * std::pow(n, alpha));
        }

        // --- alpha_last = a_{n,n} = coeff_alpha, constant ---
        alpha_last = coeff_alpha;
    }

    // ----------------------------------------------------------------
    // SolverAdams
    // ----------------------------------------------------------------
    SolverAdams::SolverAdams(NumSet::ModelParams p, const int K) : par(p), stepnumber(K) {
        quad_term = 0.5 * par.gamma * par.gamma * par.nu * par.nu;
    }

    std::complex<double> SolverAdams::F(const std::complex<double> ksi, const std::complex<double> h) const {
        return 0.5 * (-ksi * ksi - 1.0i * ksi)
             + par.gamma * (1.0i * ksi * par.rho * par.nu - 1.0) * h
             + quad_term * h * h;
    }

    std::complex<double> SolverAdams::corrector(const int n, const std::vector<std::complex<double>>& Fvals,
        const std::complex<double> ksi, const AdamsWeights& w) const {

        // Fused prediction + correction in one pass over Fvals
        std::complex<double> pr  = 0.0;
        std::complex<double> res = 0.0;
        for (int j = 0; j < n; j++) {
            pr  += w.beta_seq[n - 1 - j] * Fvals[j];        // predictor weight
            res += w.alpha_interior[n - 1 - j] * Fvals[j];  // interior corrector weight
        }

        // Replace j=0 interior term with the boundary term a_{0,n}
        res += (w.alpha_boundary[n] - w.alpha_interior[n - 1]) * Fvals[0];

        // Predictor enters the final corrector term
        res += w.alpha_last * F(ksi, pr);

        return res;
    }

    std::vector<std::complex<double>> SolverAdams::solve(const AdamsWeights& w,
        const std::complex<double> ksi) const {

        std::vector<std::complex<double>> h(stepnumber + 1);
        std::vector<std::complex<double>> Fvals(stepnumber);    // F(ksi, h_j), each evaluated once
        h[0] = 0.0;

        for (int n = 1; n <= stepnumber; n++) {
            Fvals[n - 1] = F(ksi, h[n - 1]);
            h[n] = corrector(n, Fvals, ksi, w);
        }
        return h;
    }

} // namespace FRic
