#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include "pricing/pricer.hpp"
#include "lets_be_rational.h"

using namespace std::complex_literals;

namespace PrR{

    // ----------------------------------------------------------------
    // 1) Damping factor
    // ----------------------------------------------------------------
    OmegaBounds omega_bounds(const NumSet::ModelParams& par, const double T){

        if (!(T > 0.0)){
            throw std::invalid_argument("omega_bounds: T must be positive");
        }
        if (!(par.gamma > 0.0) || !(par.nu > 0.0)){
            throw std::invalid_argument("omega_bounds: gamma and nu must be positive");
        }
        if (!(std::abs(par.rho) < 1.0)){
            throw std::invalid_argument("omega_bounds: |rho| must be < 1");
        }
        if (!(par.alpha > 0.0 && par.alpha <= 1.0)){
            throw std::invalid_argument("omega_bounds: alpha must be in (0, 1]");
        }

        // g(T) = gamma + alpha T^{-alpha} / Gamma(1 - alpha)   (alpha = 1: 1/Gamma(0) = 0 => g = gamma)
        double g = par.gamma;
        if (par.alpha < 1.0){
            g += par.alpha * std::pow(T, -par.alpha) / std::tgamma(1.0 - par.alpha);
        }

        const double gn  = par.gamma * par.nu;  // (gamma nu)
        const double gn2 = gn * gn;             // (gamma nu)^2
        const double gn3 = gn2 * gn;            // (gamma nu)^3
        const double gn4 = gn2 * gn2;           // (gamma nu)^4

        // Delta(T) = (2 gn g - rho gn^2)^2 + gn^4 (1 - rho^2) > 0
        const double Delta = 4.0 * gn2 * g * g + gn4 - 4.0 * par.rho * gn3 * g;
        const double a_minus = (gn2 - 2.0 * par.rho * gn * g - std::sqrt(Delta)) / (2.0 * gn2 * (1.0 - par.rho * par.rho));

        OmegaBounds b;
        b.lower = (par.rho < 0.0) ? -1.0 / (par.rho * par.nu) : 0.0;  // -omega < 1/(rho nu) and omega > 0
        b.upper = -a_minus;                                             // a_-(T) < -omega
        return b;
    }


    std::vector<double> midpoint_omegas(const NumSet::ModelParams& par, const std::vector<int>& maturity_days){

        std::vector<double> omegas(maturity_days.size());
        for (size_t m = 0; m < maturity_days.size(); m++){
            const double T = static_cast<double>(maturity_days[m]) / NumSet::days_per_year;
            const OmegaBounds b = omega_bounds(par, T);
            omegas[m] = b.empty() ? std::numeric_limits<double>::quiet_NaN() : b.mid();
        }
        return omegas;
    }


    void write_csv(const std::string& path, const std::vector<int>& maturity_days, const std::vector<double>& strikes,
        const std::vector<std::vector<double>>& iv){

        if (iv.size() != maturity_days.size()){
            throw std::invalid_argument("write_csv: one row of implied volatilities per maturity required");
        }

        std::FILE* f = std::fopen(path.c_str(), "w");
        if (!f){
            throw std::runtime_error("write_csv: cannot open " + path);
        }

        // Header: days, strikes
        std::fprintf(f, "days");
        for (double K : strikes) std::fprintf(f, ",%.10g", K);
        std::fprintf(f, "\n");

        // One row per maturity
        for (size_t m = 0; m < maturity_days.size(); m++){
            std::fprintf(f, "%d", maturity_days[m]);
            for (size_t n = 0; n < strikes.size(); n++){
                const double x = (n < iv[m].size()) ? iv[m][n] : std::numeric_limits<double>::quiet_NaN();
                if (std::isnan(x)) std::fprintf(f, ",NaN");
                else               std::fprintf(f, ",%.10f", x);
            }
            std::fprintf(f, "\n");
        }

        if (std::fclose(f) != 0){
            throw std::runtime_error("write_csv: error while writing " + path);
        }
    }


    // ----------------------------------------------------------------
    // Initialiser: per maturity own omega, own ksi grid, one parallel Adams run on [0, T_m]
    // ----------------------------------------------------------------
    Pricer::Pricer(NumSet::ModelParams par, const std::vector<int>& maturity_days)
    : par(par),
      maturity_days(maturity_days)
    {
        check_maturities();
        omegas = midpoint_omegas(par, maturity_days);

        const int n_mat = static_cast<int>(maturity_days.size());
        ksi.resize(n_mat);
        A.resize(n_mat);
        B.resize(n_mat);

        for (int m = 0; m < n_mat; m++){
            if (std::isnan(omegas[m])) continue;                            // empty omega interval: not priced
            const int k_m = NumSet::adams_steps(maturity_days[m]);
            const double dt = static_cast<double>(maturity_days[m]) / NumSet::days_per_year / k_m;
            ksi[m] = NumSet::ksi_grid(omegas[m]);

            FRic::KsiParallelAdams solver(par, omegas[m], k_m, dt);
            integrate(m, dt, solver.solve());                               // h: (N+1) x (k_m+1)
        }
    }


    void Pricer::check_maturities() const {
        if (maturity_days.empty()){
            throw std::invalid_argument("Pricer: maturity grid is empty");
        }
        for (size_t m = 0; m < maturity_days.size(); m++){
            if (maturity_days[m] < 1 || maturity_days[m] > NumSet::T_max_days){
                throw std::invalid_argument("Pricer: maturity outside [1, T_max_days]");
            }
            if (m > 0 && maturity_days[m] <= maturity_days[m - 1]){
                throw std::invalid_argument("Pricer: maturities must be strictly increasing");
            }
        }
    }


    // ----------------------------------------------------------------
    // 2) Classical trapezoid in t, accumulated in one sweep per ksi:
    //    I_k = I_{k-1} + dt/2 (f_{k-1} + f_k),   I_0 = 0,   A[m] = I_{k_m}
    // ----------------------------------------------------------------
    void Pricer::integrate(const int m, const double dt, const std::vector<std::vector<std::complex<double>>>& h){

        const int s = static_cast<int>(ksi[m].size());             // N+1
        const int k_m = static_cast<int>(h[0].size()) - 1;
        const double half_dt = 0.5 * dt;

        A[m].assign(s, 0.0);
        B[m].assign(s, 0.0);

        #pragma omp parallel for
        for (int j = 0; j < s; j++){
            std::complex<double> a = 0.0, b = 0.0;
            std::complex<double> h_prev = h[j][0];
            std::complex<double> F_prev = F(ksi[m][j], h_prev);

            for (int k = 1; k <= k_m; k++){
                std::complex<double> h_k = h[j][k];
                std::complex<double> F_k = F(ksi[m][j], h_k);

                a += half_dt * (h_prev + h_k);
                b += half_dt * (F_prev + F_k);

                h_prev = h_k;
                F_prev = F_k;
            }

            A[m][j] = a;
            B[m][j] = b;
        }
    }


    std::vector<std::complex<double>> Pricer::Phi(const int m, const double v_0) const {
        const int s = static_cast<int>(ksi[m].size());
        const double gt = par.gamma * par.theta;

        std::vector<std::complex<double>> result(s);
        for (int j = 0; j < s; j++){
            result[j] = std::exp(gt * A[m][j] + v_0 * B[m][j]);
        }
        return result;
    }


    // ----------------------------------------------------------------
    // 3) Put prices: simplified trapezoid in ksi (only the left endpoint weighted 1/2)
    // ----------------------------------------------------------------
    std::vector<std::vector<double>> Pricer::put_prices(const Mkt::MarketData& mkt, const double v_0) const {

        mkt.validate();
        if (mkt.maturity_days != maturity_days){
            throw std::invalid_argument("Pricer: market maturities differ from the maturities of the initialiser");
        }

        const int n_mat = static_cast<int>(maturity_days.size());
        const int n_str = static_cast<int>(mkt.strikes.size());

        std::vector<std::vector<double>> prices(n_mat, std::vector<double>(n_str));

        for (int m = 0; m < n_mat; m++){
            if (std::isnan(omegas[m])){                                     // empty omega interval
                prices[m].assign(n_str, std::numeric_limits<double>::quiet_NaN());
                continue;
            }
            const int s = static_cast<int>(ksi[m].size());

            // Strike independent part: G_j = Phi(ksi_j, T_m) / (ksi_j (ksi_j + i)), left endpoint halved
            std::vector<std::complex<double>> G = Phi(m, v_0);
            for (int j = 0; j < s; j++){
                G[j] /= ksi[m][j] * (ksi[m][j] + 1.0i);
            }
            G[0] *= 0.5;

            for (int n = 0; n < n_str; n++){
                const double K = mkt.strikes[n];
                const double lm = std::log(mkt.forwards[m] / K);

                std::complex<double> sum = 0.0;
                for (int j = 0; j < s; j++){
                    sum += std::exp(1.0i * lm * ksi[m][j]) * G[j];
                }

                prices[m][n] = -(mkt.discounts[m] * K) / std::numbers::pi * NumSet::du * sum.real();
            }
        }

        return prices;
    }


    // ----------------------------------------------------------------
    // 4) Implied volatilities
    // ----------------------------------------------------------------
    std::vector<std::vector<double>> Pricer::implied_vols(const Mkt::MarketData& mkt, const double v_0) const {

        const std::vector<std::vector<double>> P = put_prices(mkt, v_0);
        std::vector<std::vector<double>> iv(P.size(), std::vector<double>(mkt.strikes.size()));

        for (size_t m = 0; m < P.size(); m++){
            const double T = mkt.maturity(static_cast<int>(m));
            const double F = mkt.forwards[m];
            for (size_t n = 0; n < mkt.strikes.size(); n++){
                const double K = mkt.strikes[n];
                const double p_u = P[m][n] / mkt.discounts[m];      // undiscounted (Black) put price

                // No-arbitrage bounds of the undiscounted put; outside them there is no implied volatility
                if (!(p_u > std::max(K - F, 0.0)) || !(p_u < K)){
                    iv[m][n] = std::numeric_limits<double>::quiet_NaN();
                    continue;
                }
                iv[m][n] = ImpliedBlackVolatility(p_u, F, K, T, -1.0);   // q = -1: put
            }
        }
        return iv;
    }


    // ----------------------------------------------------------------
    // 5) CSV output
    // ----------------------------------------------------------------
    void Pricer::implied_vols_to_csv(const std::string& path, const Mkt::MarketData& mkt, const double v_0) const {
        write_csv(path, mkt.maturity_days, mkt.strikes, implied_vols(mkt, v_0));
    }


    std::complex<double> Pricer::F(std::complex<double> xi, std::complex<double> u) const {
        const double gnu = par.gamma * par.nu;

        return -0.5 * (xi * xi + 1.0i * xi)                 // -1/2 (xi^2 + i xi)
             +  par.gamma * (1.0i * xi * par.rho * par.nu - 1.0) * u   //  gamma (i xi rho nu - 1) u
             +  0.5 * gnu * gnu * u * u;                    //  (gamma nu)^2 / 2  u^2
    }

}
