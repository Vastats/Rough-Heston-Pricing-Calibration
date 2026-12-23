#ifndef CALI_OBJECTIVE_HPP
#define CALI_OBJECTIVE_HPP

#include <vector>

#include "pricing/pricer.hpp"
#include "market/market_data.hpp"
#include "settings.hpp"

/*
Documentation:
Calibration objective for the rHeston model (prices by PrR::Pricer, midpoint omega per maturity).

Let N_tot be the number of market quotes (finite entries of iv_mkt). For parameters theta:
    1) If the omega interval (LB, UB(T)) is empty for some maturity T:
           L(theta) = penalty_empty + max_T (LB - UB(T))^+
       (no pricing is done)
    2) Else
           L(theta) = 1/N_tot * ( sum_{i in S(theta)} (IV_i - IV_i^*)^2 + c_fail * N_fail(theta) )
       S(theta) = quotes whose model implied volatility exists, N_fail(theta) = N_tot - |S(theta)|.
penalty_empty and c_fail are set in NumSet (settings.hpp).

The objective never throws: invalid parameters (outside the domain of omega_bounds, v_0 <= 0) return
penalty_empty, and a failure inside the pricing counts as N_fail = N_tot (=> L = c_fail).
*/

namespace Cali{

    double objective(const NumSet::ModelParams& par, const double v_0, const Mkt::MarketData& mkt,
        const std::vector<std::vector<double>>& iv_mkt);
    // Inputs:
    //        par -- rHeston model parameters
    //        v_0 -- initial variance
    //        mkt -- market data (maturities, strikes, forwards, discounts)
    //        iv_mkt -- (#maturities) x (#strikes) observed implied volatilities (decimals);
    //                  NaN marks a missing quote (not counted in N_tot)
    /*
        Output:
            L(theta) as in the documentation above
    */


    double objective(const std::vector<double>& x, const Mkt::MarketData& mkt,
        const std::vector<std::vector<double>>& iv_mkt);
    // Inputs:
    //        x -- {gamma, rho, nu, alpha, theta, v_0}   (DE parameter vector)
    //        mkt, iv_mkt -- as above
    /*
        Output:
            objective(par(x), v_0(x), mkt, iv_mkt); penalty_empty if x does not have 6 entries
    */

}

#endif
