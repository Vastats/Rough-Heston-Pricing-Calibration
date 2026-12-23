#include <cmath>
#include <cstdio>
#include <exception>
#include <fstream>
#include <iostream>
#include <string>

#include "pricing/pricer.hpp"
#include "market/market_data.hpp"
#include "settings.hpp"

/*
Documentation:
rHeston implied volatilities on the (maturity x strike) grid and with the parameters of NumSet.
The CSV is stored in results/rHeston_implied_vols.csv (RESULTS_DIR is set by CMake) and printed to
the terminal. Maturities without an admissible omega are not priced (NaN rows).
*/

int main(){
    try{
        const std::string path = std::string(RESULTS_DIR) + "/rHeston_implied_vols.csv";
        const Mkt::MarketData mkt = Mkt::flat_rate(NumSet::S_0, NumSet::r, NumSet::maturity_days, NumSet::strikes);

        PrR::Pricer pricer(NumSet::par, mkt.maturity_days);
        pricer.implied_vols_to_csv(path, mkt, NumSet::v_0);

        std::printf("omega per maturity:");
        for (size_t m = 0; m < mkt.maturity_days.size(); m++){
            const double om = pricer.get_omegas()[m];
            if (std::isnan(om)) std::printf("  %dd: NaN", mkt.maturity_days[m]);
            else                std::printf("  %dd: %.4f", mkt.maturity_days[m], om);
        }
        std::printf("\n\n%s\n", path.c_str());
        std::fflush(stdout);

        std::ifstream csv(path);
        std::cout << csv.rdbuf();
    }
    catch (const std::exception& e){
        std::fflush(stdout);
        std::fprintf(stderr, "Error: %s\n", e.what());
        return 1;
    }
    return 0;
}
