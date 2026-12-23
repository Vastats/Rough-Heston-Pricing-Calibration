#ifndef MARKET_DATA_HPP
#define MARKET_DATA_HPP

#include <string>
#include <vector>

/*
Documentation:
Market inputs of the rHeston pricing / calibration as one unit:
    spot, maturity grid (in days, ACT/365), strike grid, and per maturity the forward F_m and discount factor D_m.

Pricing only needs (F_m, D_m) per maturity, so the way they are obtained (flat rate, rate curve + dividends,
implied from put-call parity, ...) lives entirely in the builder functions below.

Observed implied volatilities are read from a CSV file (maturities x strikes, same format as the pricer output):
    days,K_1,K_2,...,K_n
    T_1,iv_11,iv_12,...,iv_1n
    ...
implied volatilities in decimals; NaN / NA / empty cell = missing quote.
*/

namespace Mkt{

    struct MarketData{
        double S_0;                         // Spot
        std::vector<int> maturity_days;     // Maturities in days, strictly increasing
        std::vector<double> strikes;        // Common strike grid for all maturities
        std::vector<double> forwards;       // F_m -- one per maturity
        std::vector<double> discounts;      // D_m -- one per maturity

        double maturity(const int m) const;
        // Output: T_m in years (ACT/365)

        void validate() const;
        // Throws if the grids are empty / unordered / non-positive or forwards, discounts do not match the maturities
    };


    MarketData flat_rate(const double S_0, const double r, const std::vector<int>& maturity_days,
        const std::vector<double>& strikes);
    // Inputs:
    //        S_0 -- spot
    //        r -- flat continuously compounded risk free rate (no dividends)
    //        maturity_days -- maturities in days
    //        strikes -- strike grid
    /*
        Output:
            MarketData with F_m = S_0 * exp(r*T_m) and D_m = exp(-r*T_m)
    */



    struct IVSurface{
        std::vector<int> maturity_days;             // Row labels: maturities in days
        std::vector<double> strikes;                // Column labels: strikes
        std::vector<std::vector<double>> iv;        // (#maturities) x (#strikes), NaN = missing quote
    };


    IVSurface read_iv_csv(const std::string& path);
    // Input: path -- CSV file in the format of the documentation
    /*
        Output:
            Maturities, strikes and implied volatilities; throws if the file cannot be read or is malformed
            (non-integer maturity, row length different from the header, non-numeric entry).
    */

}

#endif
