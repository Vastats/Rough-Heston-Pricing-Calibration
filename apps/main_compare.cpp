#include <cmath>
#include <cstdio>
#include <exception>
#include <limits>
#include <string>
#include <vector>

#include "lets_be_rational.h"
#include "market/market_data.hpp"
#include "pricing/deformed_pricer.hpp"
#include "pricing/heston.hpp"
#include "pricing/pricer.hpp"
#include "settings.hpp"

/*
Documentation:
The four pricers of the thesis on the same puts: Heston and rough Heston, each on the flat and the deformed contour.
Parameters of NumSet; Heston is the rough Heston model with alpha = 1.
Implied volatilities are written to results/four_pricers.csv, one line per maturity and strike (NaN: none exists).
*/

int main(){
    try{
        const std::vector<int> days{1, 7, 30, 365, 730};
        std::vector<double> strikes;
        for (int i = 0; i <= 14; i++) strikes.push_back(0.70 + 0.05 * i);

        const NumSet::ModelParams p = NumSet::par;
        const Mkt::MarketData mkt = Mkt::flat_rate(NumSet::S_0, NumSet::r, days, strikes);
        const auto rough_flat = PrR::Pricer(p, days).implied_vols(mkt, NumSet::v_0);

        // Flat Heston contour of the thesis programs. It lies outside the set D of Definition 1.16, which is sufficient but
        // not necessary for the moment E[S_T^{-omega}] to be finite; the flat and deformed prices agree.
        const double omega_heston = 4.52;
        const heston::Pricer heston_pricer(p.gamma, p.theta, p.gamma * p.nu, p.rho, NumSet::r);
        const double X_0 = std::log(NumSet::S_0);

        const std::string path = std::string(RESULTS_DIR) + "/four_pricers.csv";
        std::FILE* f = std::fopen(path.c_str(), "w");
        if (!f) throw std::runtime_error("cannot open " + path);
        std::fprintf(f, "days,strike,rough_flat,rough_deformed,heston_flat,heston_deformed\n");

        for (size_t m = 0; m < days.size(); m++){
            const double T = mkt.maturity(static_cast<int>(m)), F = mkt.forwards[m], D = mkt.discounts[m];
            const PrR::SinhContour c = PrR::thesis_contour(p, T);        // also used for Heston
            const PrR::DeformedPricer rough_deformed(p, T, c);

            for (size_t n = 0; n < strikes.size(); n++){
                const double K = strikes[n];
                auto iv = [&](const double put){
                    const double p_u = put / D;
                    if (!(p_u > std::max(K - F, 0.0)) || !(p_u < K)) return std::numeric_limits<double>::quiet_NaN();
                    return ImpliedBlackVolatility(p_u, F, K, T, -1.0);
                };
                const double row[] = {rough_flat[m][n], iv(rough_deformed.put(NumSet::S_0, K, NumSet::v_0, NumSet::r)),
                    iv(heston_pricer.flat_put(X_0, NumSet::v_0, K, T, NumSet::N, omega_heston, NumSet::du)),
                    iv(heston_pricer.deformed_put(X_0, NumSet::v_0, K, T, c.N, c.omega, c.mesh, c.b, c.omega1))};
                std::fprintf(f, "%d,%.2f", days[m], K);
                for (double x : row) std::isnan(x) ? std::fprintf(f, ",NaN") : std::fprintf(f, ",%.6f", x);
                std::fprintf(f, "\n");
            }
        }
        if (std::fclose(f) != 0) throw std::runtime_error("error while writing " + path);
        std::printf("%s\n", path.c_str());
    }
    catch (const std::exception& e){
        std::fprintf(stderr, "Error: %s\n", e.what());
        return 1;
    }
    return 0;
}
