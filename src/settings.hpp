#ifndef RHESTON_SETTINGS_HPP
#define RHESTON_SETTINGS_HPP

#include <vector>
#include <complex>

/*
Documentation:
Single place for every input of the rHeston calibration:
    1) Time grid           -- daily mesh (ACT/365) on [0, T_max]
    2) ksi grid            -- mesh, endpoint, contour shift
    3) Market inputs       -- spot, rate, maturity grid (in days), strike grid
    4) Model parameters    -- rHeston parameters (test values / initial guess)

Maturities are stored as INTEGER DAYS so that every maturity is exactly a grid point:
    T_m = days_m / 365,   Adams step number k_m = adams_steps(days_m), mesh T_m / k_m   (no floating point matching)

The model parameters are the rough Heston test case of Boyarchenko, de Innocentis & Levendorskii (2025), also used
in Chapter 4 of the thesis. Adjust the market inputs and the calibration settings to the data set.
*/

namespace NumSet{

    // ----------------------------------------------------------------
    // 1) Time grid
    // ----------------------------------------------------------------
    inline constexpr int days_per_year = 365;           // ACT/365
    inline constexpr int T_max_days = 2 * days_per_year; // Longest maturity covered: 730 days
    inline constexpr double T_max = static_cast<double>(T_max_days) / days_per_year;  // = 2.0

    inline constexpr int steps_per_day = 1;             // Adams sub-steps per day (1 => mesh = 1/365)
    inline constexpr int K = T_max_days * steps_per_day; // Adams step number -- (K+1) discretisation points
    inline constexpr double dt = T_max / K;             // Adams mesh

    inline constexpr int min_steps = 50;                // Fewest Adams steps for a maturity: short maturities get a finer
                                                        // mesh (one step for a 1 day option is off by up to 0.5 vol points)
    inline constexpr int adams_steps(const int days){
        // Output: Adams step number on [0, T_m], T_m = days / days_per_year
        const int k = days * steps_per_day;
        return k < min_steps ? min_steps : k;
    }


    // ----------------------------------------------------------------
    // 2) ksi grid: {ksi = u + i*omega : u in [0, E]}
    // ----------------------------------------------------------------
    inline constexpr int N = 2000;      // ksi step number -- (N+1) evaluation points, mesh = E / N
    inline constexpr double E = 1000.0;  // Right endpoint -- set by the SHORTEST maturity (Phi decays slowest there)
    inline constexpr double omega = 0.5;// Must be > 0 for the integral to return a PUT
                                        // (contour above both poles 0 and -i of 1/(ksi(ksi+i)));
                                        // requires E[S_T^{-omega}] < infinity
    inline constexpr double du = E / N; // ksi mesh

    inline std::vector<std::complex<double>> ksi_grid(const double om = omega){
        // Input: om -- imaginary shift (default: omega above)
        // Output: (N+1) vector with ksi_j = j*du + i*om, j = 0..N
        std::vector<std::complex<double>> ksi(N + 1);
        for (int j = 0; j <= N; j++){
            ksi[j] = std::complex<double>(j * du, om);
        }
        return ksi;
    }


    // ----------------------------------------------------------------
    // 3) Market inputs
    // ----------------------------------------------------------------
    inline constexpr double S_0 = 1;    // Spot
    inline constexpr double v_0 = 0.0392;     // Initial variance
    inline constexpr double r = 0.0;        // Flat risk free rate (Mkt::flat_rate builds forwards / discounts)

    // Maturities in days: strictly increasing, 1 <= days <= T_max_days
    inline const std::vector<int> maturity_days{1, 7, 30, 180, 365, 2*365};

    // Common strike grid for all maturities
    inline const std::vector<double> strikes{0.7, 0.8 ,0.85, 0.90, 0.95, 1.0, 1.05, 1.1, 1.15, 1.25};


    // ----------------------------------------------------------------
    // 4) Model parameters
    // ----------------------------------------------------------------
    // Convention of the Riccati right hand side:
    //    F(ksi, h) = -1/2 (ksi^2 + i ksi) + gamma (i ksi rho nu - 1) h + (gamma nu)^2 / 2 h^2
    struct ModelParams{
        double gamma;   // mean reversion speed
        double rho;     // spot / vol correlation
        double nu;      // vol of vol (enters as gamma*nu)
        double alpha;   // H + 1/2
        double theta;   // long run variance
    };

    inline constexpr ModelParams par{0.1, -0.681, 0.331, 0.62, 0.3156};


    // ----------------------------------------------------------------
    // 5) Calibration objective
    // ----------------------------------------------------------------
    inline constexpr double penalty_empty = 1000.0; // Base penalty if the omega interval is empty for some maturity
    inline constexpr double c_fail = 5.0;           // Cost of one failed pricing (implied volatility not available)


    // ----------------------------------------------------------------
    // 6) Calibration (L-SRTDE)
    // ----------------------------------------------------------------
    inline const char* const input_csv = "synthetic_iv.csv";   // Implied volatilities to calibrate to, in data/ (synthetic, see data/README.md)
    inline const char* const calibrated_csv = "rHeston_calibrated_iv.csv"; // Output of main_cali, in results/

    // Box bounds of the DE parameter vector x = {gamma, rho, nu, alpha, theta, v_0}
    inline const std::vector<double> lower{0.01, -0.99, 0.01, 0.01, 0.001, 0.001};
    inline const std::vector<double> upper{50,  0.00, 50, 1, 50, 50};

    inline constexpr long long max_evals = 20000;   // Objective evaluations (L-SRTDE default: 10000 * D)
    inline constexpr long long progress_every = 100;   // Print the best objective every progress_every evaluations
    inline constexpr unsigned long long seed = 12345;

    // Initialisation of the rHeston parameters: added to the initial DE population (the rest is uniform in the box)
    inline constexpr bool use_init = false;          // false: purely random initial population
    inline constexpr ModelParams init_par{0.1, -0.681, 0.331, 0.62, 0.3156};   // gamma, rho, nu, alpha, theta
    inline constexpr double init_v_0 = 0.0392;


}

#endif
