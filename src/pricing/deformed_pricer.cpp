#include <cmath>
#include <numbers>
#include <stdexcept>
#include "pricing/deformed_pricer.hpp"
#include "pricing/pricer.hpp"
#include "riccati/fractional_adams.hpp"

using namespace std::complex_literals;

namespace PrR{

    SinhContour thesis_contour(const NumSet::ModelParams& par, const double T){

        SinhContour c{0.325762041, 1.014615984, 0.2, 0.01, 0};
        // omega + b sin(omega1) cosh(y) < d2(T)
        const double cosh_max = (omega_bounds(par, T).upper - c.omega) / (c.b * std::sin(c.omega1));
        if (!(cosh_max > 1.0)){
            throw std::domain_error("thesis_contour: the contour starts outside the analyticity strip");
        }
        c.N = static_cast<int>(std::acosh(cosh_max) / c.mesh);
        return c;
    }


    DeformedPricer::DeformedPricer(const NumSet::ModelParams& par, const double T, const SinhContour& contour,
        const int K_adams)
    : par(par), T(T), mesh(contour.mesh),
      ksi(contour.N + 1), dksi(contour.N + 1), A(contour.N + 1), B(contour.N + 1)
    {
        const double bc = contour.b * std::cos(contour.omega1);
        const double bs = contour.b * std::sin(contour.omega1);
        const double dt = T / K_adams;
        const double gnu = par.gamma * par.nu;

        const FRic::AdamsWeights w(par.alpha, K_adams, dt);
        const FRic::SolverAdams solver(par, K_adams);

        #pragma omp parallel for
        for (int j = 0; j <= contour.N; j++){
            const double y = j * mesh;
            ksi[j]  = {bc * std::sinh(y), contour.omega + bs * std::cosh(y)};
            dksi[j] = {bc * std::cosh(y),                 bs * std::sinh(y)};

            // F(ksi, u) = c0 + c1 u + c2 u^2
            const std::complex<double> c0 = -0.5 * (ksi[j] * ksi[j] + 1.0i * ksi[j]);
            const std::complex<double> c1 = par.gamma * (1.0i * ksi[j] * par.rho * par.nu - 1.0);
            const double c2 = 0.5 * gnu * gnu;

            const std::vector<std::complex<double>> h = solver.solve(w, ksi[j]);
            std::complex<double> a = 0.0, b = 0.0;
            for (int k = 0; k <= K_adams; k++){             // classical trapezoid in t
                const double weight = (k == 0 || k == K_adams) ? 0.5 : 1.0;
                a += weight * h[k];
                b += weight * (c0 + c1 * h[k] + c2 * h[k] * h[k]);
            }
            A[j] = a * dt;
            B[j] = b * dt;
        }
    }


    double DeformedPricer::put(const double S_0, const double K, const double v_0, const double r) const {

        const double K_tilde = std::exp(-r * T) * K;
        const double lm = std::log(S_0 / K_tilde);

        std::complex<double> sum = 0.0;
        for (size_t j = 0; j < ksi.size(); j++){
            const std::complex<double> Phi = std::exp(par.gamma * par.theta * A[j] + v_0 * B[j]);
            sum += (j == 0 ? 0.5 : 1.0) * Phi * std::exp(1.0i * ksi[j] * lm) / (ksi[j] * (ksi[j] + 1.0i)) * dksi[j];
        }
        return -K_tilde / std::numbers::pi * mesh * sum.real();
    }

}
