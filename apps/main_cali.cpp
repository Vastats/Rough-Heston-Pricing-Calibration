#include <cstdio>
#include <exception>
#include <fstream>
#include <iostream>
#include <string>
#include <omp.h>

#include "calibration/calibrator.hpp"
#include "pricing/pricer.hpp"
#include "market/market_data.hpp"
#include "settings.hpp"

/*
Documentation:
1) Reads the implied volatilities (CSV, maturities x strikes) from data/NumSet::input_csv
   (or from the path given as first argument). DATA_DIR and RESULTS_DIR are set by CMake.
2) Calibrates the rHeston parameters (Cali::calibrate, progress every NumSet::progress_every evaluations).
3) Prices the market grid with the calibrated parameters (PrR::Pricer) and writes the implied volatilities to
   results/NumSet::calibrated_csv, which is also printed to the terminal.

Usage: main_cali [market.csv]
*/

int main(int argc, char** argv){
    try{
        const std::string in_path = (argc > 1) ? argv[1] : std::string(DATA_DIR) + "/" + NumSet::input_csv;
        const std::string out_path = std::string(RESULTS_DIR) + "/" + NumSet::calibrated_csv;

        // 1) Market data
        const Mkt::IVSurface surf = Mkt::read_iv_csv(in_path);
        const Mkt::MarketData mkt = Mkt::flat_rate(NumSet::S_0, NumSet::r, surf.maturity_days, surf.strikes);
        std::printf("Market data: %s\n  S_0=%.4f r=%.4f (flat), threads: %d\n\n", in_path.c_str(), mkt.S_0, NumSet::r,
                    omp_get_max_threads());

        // 2) Calibration
        const Cali::CaliResult res = Cali::calibrate(mkt, surf.iv);

        const auto& p = res.par;
        std::printf("\nCalibrated rHeston parameters (objective %.8e, %lld evaluations, %.1f s)\n",
                    res.objective, res.evals, res.seconds);
        std::printf("  gamma = %.6f\n  rho   = %.6f\n  nu    = %.6f\n  alpha = %.6f  (H = %.6f)\n"
                    "  theta = %.6f\n  v_0   = %.6f\n\n",
                    p.gamma, p.rho, p.nu, p.alpha, p.alpha - 0.5, p.theta, res.v_0);

        // 3) Implied volatilities of the calibrated model on the market grid
        PrR::Pricer pricer(p, mkt.maturity_days);
        pricer.implied_vols_to_csv(out_path, mkt, res.v_0);

        std::printf("%s\n", out_path.c_str());
        std::fflush(stdout);
        std::ifstream csv(out_path);
        std::cout << csv.rdbuf();
    }
    catch (const std::exception& e){
        std::fflush(stdout);
        std::fprintf(stderr, "Error: %s\n", e.what());
        return 1;
    }
    return 0;
}
