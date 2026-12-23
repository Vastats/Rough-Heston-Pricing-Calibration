#ifndef CALI_CALIBRATOR_HPP
#define CALI_CALIBRATOR_HPP

#include <string>
#include <vector>

#include "calibration/objective.hpp"
#include "market/market_data.hpp"
#include "settings.hpp"

/*
Documentation:
Calibration of the rHeston model to observed implied volatilities.

    minimise  L(x)  over  x = {gamma, rho, nu, alpha, theta, v_0}  in the box [NumSet::lower, NumSet::upper]

with L the objective of objective.hpp (PrR::Pricer prices, midpoint omega per maturity, penalties for an empty
omega interval and for failed pricings) and L-SRTDE (optimiser/lsrtde.hpp) as optimiser.
DE settings (bounds, budget, seed, initial parameters, progress interval) are in NumSet, section 6.
The initial parameters (NumSet::init_par, NumSet::init_v_0) are one member of the initial population; the other
members are drawn uniformly in the box.

Progress: the best objective is printed every NumSet::progress_every objective evaluations.
*/

namespace Cali{

    struct CaliResult{
        NumSet::ModelParams par;    // calibrated gamma, rho, nu, alpha, theta
        double v_0;                 // calibrated initial variance
        double objective;           // L at the calibrated parameters
        long long evals;            // objective evaluations used
        int generations;            // DE generations
        double seconds;             // wall time
    };


    CaliResult calibrate(const Mkt::MarketData& mkt, const std::vector<std::vector<double>>& iv_mkt);
    // Inputs:
    //        mkt -- market data (maturities, strikes, forwards, discounts)
    //        iv_mkt -- (#maturities) x (#strikes) observed implied volatilities, NaN = missing quote
    /*
        Output:
            Calibrated parameters; throws if the market data cannot be priced on the time grid
            (a maturity above NumSet::T_max_days), if there are no quotes or if the initial parameters are
            outside the DE bounds.
    */


    CaliResult calibrate_from_csv(const std::string& path);
    // Input: path -- CSV of observed implied volatilities (format of Mkt::read_iv_csv)
    /*
        Output:
            calibrate(mkt, iv) with mkt = Mkt::flat_rate(NumSet::S_0, NumSet::r, maturities, strikes of the CSV)
    */

}

#endif
