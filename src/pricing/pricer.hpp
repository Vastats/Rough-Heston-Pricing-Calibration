#ifndef PRICER_RHESTON_HPP
#define PRICER_RHESTON_HPP

#include <vector>
#include <complex>
#include <string>

#include "riccati/ksi_parallel.hpp"
#include "market/market_data.hpp"
#include "settings.hpp"

/*
Documentation:
rHeston pricer, used both on its own (with CSV output of the implied volatilities) and inside the calibration.
Accurate rHeston put pricing on a (maturity x strike) grid: every maturity T_m gets its OWN damping factor
omega_m = midpoint of the admissible interval (d1, d2) at T_m, which minimises the bound on the discretisation
error of the flat contour.

1) Damping factor. Admissibility (European puts): omega > 0 and -omega in D_T, with (Definition 1.16)
    D_T = { a + ib : a < 1/(rho nu),  a_-(T) < a < a_+(T) }
    a_-(T) = ( (gamma nu)^2 - 2 rho gamma nu g(T) - sqrt(Delta(T)) ) / ( 2 (gamma nu)^2 (1 - rho^2) )
    a_+(T) = ( (gamma nu)^2 - 2 rho gamma nu g(T) + sqrt(Delta(T)) ) / ( 2 (gamma nu)^2 (1 - rho^2) )
    g(T) = gamma + alpha T^{-alpha} / Gamma(1 - alpha)
    Delta(T) = 4 (gamma nu)^2 g(T)^2 + (gamma nu)^4 - 4 rho (gamma nu)^3 g(T)
With a = -omega this gives omega in (d1, d2):
    d1 = max(0, -1/(rho nu))     (= 1/(|rho| nu) for rho < 0, fixed in T)
    d2 = -a_-(T)                 (decreasing in T)
(a_+(T) > 0 always, so -omega < a_+(T) holds for every omega > 0.)

2) Characteristic function. For every maturity: ksi grid ksi_j = j*du + i*omega_m (j = 0..N, from NumSet),
one parallel (over ksi) fractional Adams run on [0, T_m], t_k = k*T_m/k_m
(k_m = NumSet::adams_steps), and
    A[m][j] = int_0^{T_m} h(ksi_j, s) ds
    B[m][j] = int_0^{T_m} F(ksi_j, h(ksi_j, s)) ds      ( = I^{1-alpha} h (T_m) )
    Phi(ksi_j, T_m) = exp( gamma*theta*A[m][j] + v_0*B[m][j] )
A and B use the classical trapezoidal rule in t (both endpoints weighted 1/2).
=> v_0 (and theta) do not require a new Adams run.

3) Put price for maturity T_m and strike K (lm = log(F_m / K)):
    P(T_m, K) = -(D_m K / pi) * du * Re[ g_0 / 2 + sum_{j=1}^{N} g_j ],
    g_j = exp(i lm ksi_j) Phi(ksi_j, T_m) / (ksi_j (ksi_j + i))
i.e. the simplified trapezoidal rule in ksi (only the left endpoint weighted 1/2).

4) Implied volatility: Jaeckel's "Let's Be Rational" on the undiscounted put P/D_m.

5) CSV output (maturities x strikes):
    days,K_1,K_2,...,K_n
    T_1,iv_11,iv_12,...,iv_1n
    ...
   implied volatilities in decimals, NaN where no implied volatility exists.
*/

namespace PrR{

    struct OmegaBounds{
        double lower;   // d1
        double upper;   // d2

        bool empty() const { return !(lower < upper); }
        double mid() const { return 0.5 * (lower + upper); }
    };


    OmegaBounds omega_bounds(const NumSet::ModelParams& par, const double T);
    // Inputs:
    //        par -- rHeston model parameters (gamma > 0, nu > 0, |rho| < 1, alpha in (0,1])
    //        T -- maturity in years (> 0)
    /*
        Output:
            Admissible interval (d1, d2) for omega at maturity T (may be empty: check .empty())
    */


    std::vector<double> midpoint_omegas(const NumSet::ModelParams& par, const std::vector<int>& maturity_days);
    // Inputs:
    //        par -- rHeston model parameters
    //        maturity_days -- maturities in days (ACT/365)
    /*
        Output:
            omega_m = midpoint of (d1, d2) at T_m for every maturity; NaN if the admissible interval is empty
    */


    void write_csv(const std::string& path, const std::vector<int>& maturity_days, const std::vector<double>& strikes,
        const std::vector<std::vector<double>>& iv);
    // Inputs:
    //        path -- output file
    //        maturity_days -- row labels (days)
    //        strikes -- column labels
    //        iv -- (#maturities) x (#strikes) matrix (NaN written as NaN)
    /*
        Writes the matrix in the CSV format of the documentation (throws if the file cannot be written).
    */


    class Pricer{

        public:
            // Initialiser
            Pricer(NumSet::ModelParams par, const std::vector<int>& maturity_days);
            // Inputs:
            //        par -- rHeston model parameters
            //        maturity_days -- maturities in days, strictly increasing, 1 <= days <= NumSet::T_max_days
            //                         (throws otherwise)
            /*
                Computes the midpoint omegas and, per maturity with a non-empty omega interval, runs the parallel
                fractional Adams on [0, T_m] and fills A[m], B[m]. Maturities with an empty interval are not
                priced: their rows of prices / implied volatilities are NaN.
            */


            std::vector<std::vector<double>> put_prices(const Mkt::MarketData& mkt, const double v_0) const;
            // Inputs:
            //        mkt -- market data: strikes, forwards F_m, discounts D_m
            //               (mkt.maturity_days must equal the maturities of the initialiser -- throws otherwise)
            //        v_0 -- initial variance
            /*
                Output:
                    (#maturities) x (#strikes) matrix of put prices
                    - rows are for maturities
                    - columns are for strikes
                    - NaN rows for maturities with an empty omega interval
            */


            std::vector<std::vector<double>> implied_vols(const Mkt::MarketData& mkt, const double v_0) const;
            // Inputs: as in put_prices
            /*
                Output:
                    (#maturities) x (#strikes) matrix of Black implied volatilities of the rHeston put prices
                    (Jaeckel's "Let's Be Rational" on the undiscounted put P/D_m with forward F_m, strike K, T_m)
                    - NaN where the price is outside the no-arbitrage bounds max(K - F_m, 0) < P/D_m < K
            */


            void implied_vols_to_csv(const std::string& path, const Mkt::MarketData& mkt, const double v_0) const;
            // Inputs:
            //        path -- output file
            //        mkt, v_0 -- as in put_prices
            /*
                Writes implied_vols(mkt, v_0) to path in the CSV format of the documentation (throws if the file
                cannot be written).
            */


            const std::vector<double>& get_omegas() const { return omegas; }
            // Output: omega_m used for every maturity (NaN = empty interval, maturity not priced)


        private:
            NumSet::ModelParams par;
            std::vector<int> maturity_days;
            std::vector<double> omegas;                                 // omega_m per maturity

            std::vector<std::vector<std::complex<double>>> ksi;         // (#maturities) x (N+1): ksi grid per maturity
            std::vector<std::vector<std::complex<double>>> A;           // (#maturities) x (N+1)
            std::vector<std::vector<std::complex<double>>> B;           // (#maturities) x (N+1)


            void check_maturities() const;
            // Throws if maturity_days is empty, not strictly increasing or outside [1, T_max_days]

            void integrate(const int m, const double dt, const std::vector<std::vector<std::complex<double>>>& h);
            // Inputs:
            //        m -- maturity index
            //        dt -- Adams mesh of this maturity
            //        h -- (N+1) x (k_m+1) output of FRic::KsiParallelAdams::solve on [0, T_m]
            /*
                Classical trapezoid along t (one sweep per ksi, parallel over ksi), fills A[m] and B[m].
            */

            std::vector<std::complex<double>> Phi(const int m, const double v_0) const;
            /* Output:
                    (N+1) vector with Phi(ksi_j, T_m) for every ksi on the grid of maturity m
            */

            std::complex<double> F(std::complex<double> xi, std::complex<double> u) const;
    };

}

#endif
