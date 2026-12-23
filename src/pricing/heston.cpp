#include <cmath>
#include <numbers>
#include "pricing/heston.hpp"

namespace heston{

    Pricer::Pricer(const double kappa, const double m, const double sigma0, const double rho, const double r)
        : kappa(kappa), m(m), sigma0(sigma0), rho(rho), r(r) {}


    double Pricer::flat_put(const double X_0, const double v_0, const double K, const double T,
        const int N, const double omega, const double mesh) const {

        const std::complex<double> I(0.0, 1.0);
        const double log_inv_K = -std::log(K);          // ln(1/K)

        auto integrand = [&](const std::complex<double>& ksi){
            return std::exp(I * ksi * log_inv_K) * char_function(T, X_0, v_0, ksi) / (ksi * (ksi + I));
        };

        double sum = 0.5 * integrand(I * omega).real(); // endpoint i*omega, weighted by 1/2
        #pragma omp parallel for reduction(+:sum)
        for (int j = 1; j <= N; ++j){
            sum += integrand(std::complex<double>(j * mesh, omega)).real();
        }
        return -K * std::exp(-r * T) / std::numbers::pi * mesh * sum;
    }


    double Pricer::deformed_put(const double X_0, const double v_0, const double K, const double T,
        const int N, const double omega, const double mesh, const double b, const double omega1) const {

        const std::complex<double> I(0.0, 1.0);
        const double log_inv_K = -std::log(K);
        const double bc = b * std::cos(omega1);
        const double bs = b * std::sin(omega1);

        auto integrand = [&](const double y){
            const std::complex<double> ksi (bc * std::sinh(y), omega + bs * std::cosh(y));
            const std::complex<double> dksi(bc * std::cosh(y),         bs * std::sinh(y));
            return std::exp(I * ksi * log_inv_K) * char_function(T, X_0, v_0, ksi) / (ksi * (ksi + I)) * dksi;
        };

        double sum = 0.5 * integrand(0.0).real();       // endpoint y = 0, weighted by 1/2
        #pragma omp parallel for reduction(+:sum)
        for (int j = 1; j <= N; ++j){
            sum += integrand(j * mesh).real();
        }
        return -K * std::exp(-r * T) / std::numbers::pi * mesh * sum;
    }


    std::complex<double> Pricer::char_function(const double T, const double X_0, const double v_0,
        const std::complex<double> ksi) const {

        const std::complex<double> I(0.0, 1.0);
        const double s2 = sigma0 * sigma0;

        const std::complex<double> b = kappa - sigma0 * rho * I * ksi;
        const std::complex<double> d = std::sqrt(b * b + ksi * (ksi + I) * s2); // principal branch

        const std::complex<double> alpha = (b - d) / s2;                        // negative root
        const std::complex<double> theta = sigma0 * rho * I * ksi - kappa + s2 * alpha;

        const std::complex<double> E     = std::exp(theta * T);
        const std::complex<double> denom = s2 * alpha - 2.0 * theta - s2 * alpha * E;

        const std::complex<double> B = alpha + 2.0 * theta * alpha * E / denom;
        const std::complex<double> A = (r * I * ksi + kappa * m * alpha) * T
                                     + (2.0 * kappa * m / s2) * std::log(-2.0 * theta / denom);

        return std::exp(I * ksi * X_0 + A + B * v_0);
    }

}
