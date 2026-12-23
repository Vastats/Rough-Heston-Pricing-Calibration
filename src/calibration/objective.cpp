#include <algorithm>
#include <cmath>
#include <exception>
#include "calibration/objective.hpp"

namespace Cali{

    double objective(const NumSet::ModelParams& par, const double v_0, const Mkt::MarketData& mkt,
        const std::vector<std::vector<double>>& iv_mkt){

        // N_tot: number of observed quotes
        int N_tot = 0;
        for (const auto& row : iv_mkt){
            for (double iv : row){
                if (std::isfinite(iv)) N_tot++;
            }
        }
        if (N_tot == 0 || iv_mkt.size() != mkt.maturity_days.size()){
            return NumSet::penalty_empty;
        }
        if (!(v_0 > 0.0)){
            return NumSet::penalty_empty;
        }

        // ---- 1) omega interval for every maturity ----
        double violation = 0.0;
        bool empty = false;
        try{
            for (size_t m = 0; m < mkt.maturity_days.size(); m++){
                const PrR::OmegaBounds b = PrR::omega_bounds(par, mkt.maturity(static_cast<int>(m)));
                if (b.empty()){
                    empty = true;
                    violation = std::max(violation, b.lower - b.upper);     // (LB - UB(T))^+
                }
            }
        }
        catch (...){
            return NumSet::penalty_empty;           // parameters outside the domain of omega_bounds
        }
        if (empty){
            return NumSet::penalty_empty + violation;
        }

        // ---- 2) implied volatility error, failed pricings cost c_fail ----
        std::vector<std::vector<double>> iv;
        try{
            PrR::Pricer pricer(par, mkt.maturity_days);
            iv = pricer.implied_vols(mkt, v_0);
        }
        catch (...){
            return NumSet::c_fail;                  // every quote failed: N_fail = N_tot
        }

        double sum = 0.0;
        int N_fail = 0;
        for (size_t m = 0; m < iv_mkt.size(); m++){
            for (size_t n = 0; n < iv_mkt[m].size(); n++){
                if (!std::isfinite(iv_mkt[m][n])) continue;                 // no market quote
                if (n < iv[m].size() && std::isfinite(iv[m][n])){
                    const double e = iv[m][n] - iv_mkt[m][n];
                    sum += e * e;
                }
                else{
                    N_fail++;
                }
            }
        }

        return (sum + NumSet::c_fail * N_fail) / N_tot;
    }


    double objective(const std::vector<double>& x, const Mkt::MarketData& mkt,
        const std::vector<std::vector<double>>& iv_mkt){

        if (x.size() != 6){
            return NumSet::penalty_empty;
        }
        const NumSet::ModelParams par{x[0], x[1], x[2], x[3], x[4]};    // gamma, rho, nu, alpha, theta
        return objective(par, x[5], mkt, iv_mkt);                       // v_0
    }

}
