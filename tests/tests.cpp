// Tests without external dependencies: every CHECK that fails is printed, the exit code is the number of failures > 0.
#include <cmath>
#include <complex>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "calibration/objective.hpp"
#include "lets_be_rational.h"
#include "market/market_data.hpp"
#include "optimiser/lsrtde.hpp"
#include "pricing/deformed_pricer.hpp"
#include "pricing/heston.hpp"
#include "pricing/pricer.hpp"
#include "riccati/fractional_adams.hpp"
#include "settings.hpp"

using namespace std::complex_literals;

static int failures = 0;

#define CHECK(cond) \
    do{ if (!(cond)){ failures++; std::printf("  FAILED %s:%d  %s\n", __FILE__, __LINE__, #cond); } } while (0)

template <class Fn>
static bool throws(Fn&& f){
    try{ f(); } catch (const std::exception&){ return true; }
    return false;
}


// Implied volatilities of the flat contour in Tables 4.4 (one year) and 4.5 (two years) of the thesis
static void thesis_tables(){
    const std::vector<double> strikes{0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 1.00, 1.05, 1.10, 1.15, 1.20, 1.25, 1.30, 1.35, 1.40};
    const std::vector<std::vector<double>> expected{
        {0.2484, 0.2464, 0.2445, 0.2428, 0.2411, 0.2395, 0.2380, 0.2366, 0.2353, 0.2340, 0.2327, 0.2315, 0.2304, 0.2293, 0.2283},
        {0.2625, 0.2611, 0.2599, 0.2587, 0.2575, 0.2564, 0.2554, 0.2544, 0.2535, 0.2526, 0.2518, 0.2510, 0.2502, 0.2494, 0.2487}};

    const Mkt::MarketData mkt = Mkt::flat_rate(1.0, 0.0, {365, 730}, strikes);
    const auto iv = PrR::Pricer(NumSet::par, mkt.maturity_days).implied_vols(mkt, 0.0392);
    for (size_t m = 0; m < expected.size(); m++)
        for (size_t n = 0; n < strikes.size(); n++)
            CHECK(std::abs(iv[m][n] - expected[m][n]) < 1e-4);      // the tables have four decimals
}


// Prices saved by the original thesis programs (six digits), strikes 0.70, 0.75, ..., 1.30
static void other_thesis_pricers(){
    struct Case{ double T; std::vector<double> rough_deformed, heston; };
    const std::vector<Case> cases{
        {1.0 / 12.0,
         {1.34474e-09, 1.25833e-07, 5.30248e-06, 0.000108185, 0.00114353, 0.00672343, 0.0238966, 0.056809, 0.101205, 0.150125, 0.200007, 0.25, 0.3},
         {1.81085e-11, 9.08574e-09, 1.19462e-06, 5.03562e-05, 0.00081315, 0.00594002, 0.0231226, 0.056517, 0.101191, 0.150139, 0.20001, 0.250001, 0.3}},
        {2.0,
         {0.0275742, 0.0394964, 0.0542977, 0.0720877, 0.0928941, 0.116672, 0.143315, 0.172672, 0.204558, 0.238769, 0.275089, 0.313304, 0.353202},
         {0.026886, 0.0387063, 0.0534269, 0.071161, 0.0919373, 0.11571, 0.14237, 0.171762, 0.203698, 0.23797, 0.274357, 0.312642, 0.352611}}};

    const NumSet::ModelParams p = NumSet::par;
    const heston::Pricer h(p.gamma, p.theta, p.gamma * p.nu, p.rho, 0.0);
    auto close = [](double x, double y){ return std::abs(x - y) < 1e-5 * y + 1e-14; };

    for (const Case& t : cases){
        const PrR::SinhContour c = PrR::thesis_contour(p, t.T);
        const PrR::DeformedPricer rough(p, t.T, c);
        for (size_t n = 0; n < t.heston.size(); n++){
            const double K = 0.70 + 0.05 * static_cast<double>(n);
            CHECK(close(rough.put(1.0, K, 0.0392, 0.0), t.rough_deformed[n]));
            CHECK(close(h.flat_put(0.0, 0.0392, K, t.T, 2000, 4.52, 0.5), t.heston[n]));
            CHECK(std::abs(h.deformed_put(0.0, 0.0392, K, t.T, c.N, c.omega, c.mesh, c.b, c.omega1) - t.heston[n])
                  < 1e-5 * t.heston[n] + 1e-14);
        }
    }
}


// Short maturities: the time grid of the pricer is fine enough (reference: 40 steps per day)
static void short_maturities(){
    const Mkt::MarketData mkt = Mkt::flat_rate(1.0, 0.0, {1, 7}, {0.95, 1.0, 1.05});
    const std::vector<std::vector<double>> expected{{0.21754, 0.19910, 0.18149}, {0.21055, 0.20184, 0.19352}};
    const auto iv = PrR::Pricer(NumSet::par, mkt.maturity_days).implied_vols(mkt, 0.0392);
    for (size_t m = 0; m < 2; m++)
        for (size_t n = 0; n < 3; n++) CHECK(std::abs(iv[m][n] - expected[m][n]) < 3e-5);
}


// alpha = 1: the fractional equation is the Heston Riccati ODE, whose solution is known in closed form
static void riccati_closed_form(){
    NumSet::ModelParams p = NumSet::par;
    p.alpha = 1.0;
    const int K = 365;
    const FRic::AdamsWeights w(p.alpha, K, NumSet::dt);
    const FRic::SolverAdams solver(p, K);

    for (double u : {0.0, 1.0, 5.0, 20.0}){
        const std::complex<double> ksi(u, 2.0);
        const std::complex<double> c = -0.5 * (ksi * ksi + 1.0i * ksi);
        const std::complex<double> b = p.gamma * (1.0i * ksi * p.rho * p.nu - 1.0);
        const double a = 0.5 * std::pow(p.gamma * p.nu, 2);
        const std::complex<double> d = std::sqrt(b * b - 4.0 * a * c);
        const std::complex<double> r = (-b - d) / (2.0 * a), g = (-b - d) / (-b + d);
        const std::complex<double> e = std::exp(-d * (K * NumSet::dt));
        const std::complex<double> exact = r * (1.0 - e) / (1.0 - g * e);
        CHECK(std::abs(solver.solve(w, ksi)[K] - exact) < 1e-5 * std::abs(exact));
    }
}


// Prices respect the no-arbitrage bounds and are increasing and convex in the strike; inversion returns the price
static void price_properties(){
    std::vector<double> strikes;
    for (int i = 0; i <= 12; i++) strikes.push_back(0.8 + 0.05 * i);
    const Mkt::MarketData mkt = Mkt::flat_rate(1.0, 0.03, {30, 365}, strikes);
    const PrR::Pricer pricer(NumSet::par, mkt.maturity_days);
    const auto P = pricer.put_prices(mkt, NumSet::v_0);
    const auto iv = pricer.implied_vols(mkt, NumSet::v_0);

    for (size_t m = 0; m < P.size(); m++){
        const double D = mkt.discounts[m], F = mkt.forwards[m];
        for (size_t n = 0; n < strikes.size(); n++){
            CHECK(P[m][n] > D * std::max(strikes[n] - F, 0.0));
            CHECK(P[m][n] < D * strikes[n]);
            CHECK(std::abs(D * Black(F, strikes[n], iv[m][n], mkt.maturity(static_cast<int>(m)), -1.0) - P[m][n]) < 1e-12);
            if (n > 0) CHECK(P[m][n] > P[m][n - 1]);
            if (n > 1) CHECK(P[m][n] - 2.0 * P[m][n - 1] + P[m][n - 2] > -1e-12);
        }
    }
}


static void objective_function(){
    const Mkt::MarketData mkt = Mkt::flat_rate(1.0, 0.0, {30, 180}, {0.9, 1.0, 1.1});
    const auto iv = PrR::Pricer(NumSet::par, mkt.maturity_days).implied_vols(mkt, NumSet::v_0);

    CHECK(Cali::objective(NumSet::par, NumSet::v_0, mkt, iv) < 1e-20);          // zero at the true parameters
    NumSet::ModelParams p = NumSet::par;
    p.rho = -0.5;
    CHECK(Cali::objective(p, NumSet::v_0, mkt, iv) > 1e-8);                     // positive elsewhere
    p = NumSet::par;
    p.rho = -0.01;                                                             // empty omega interval
    p.nu = 0.01;
    CHECK(PrR::omega_bounds(p, mkt.maturity(1)).empty());
    CHECK(Cali::objective(p, NumSet::v_0, mkt, iv) >= NumSet::penalty_empty);
    CHECK(Cali::objective(NumSet::par, -1.0, mkt, iv) == NumSet::penalty_empty);    // v_0 <= 0
}


static void csv_files(){
    const std::string path = (std::filesystem::temp_directory_path() / "rheston_test_iv.csv").string();
    PrR::write_csv(path, {7, 30}, {0.9, 1.1}, {{0.25, std::numeric_limits<double>::quiet_NaN()}, {0.2, 0.19}});
    const Mkt::IVSurface s = Mkt::read_iv_csv(path);
    CHECK((s.maturity_days == std::vector<int>{7, 30}));
    CHECK((s.strikes == std::vector<double>{0.9, 1.1}));
    CHECK(s.iv[0][0] == 0.25 && std::isnan(s.iv[0][1]) && s.iv[1][1] == 0.19);

    std::ofstream(path) << "days,0.9,1.1\n7,0.25\n";                            // row too short
    CHECK(throws([&]{ Mkt::read_iv_csv(path); }));
    std::ofstream(path) << "days,0.9\n7,abc\n";                                 // not a number
    CHECK(throws([&]{ Mkt::read_iv_csv(path); }));
    std::filesystem::remove(path);
}


static void optimiser(){
    lsrtde::Options opt;
    opt.lower = lsrtde::Vec(6, -5.0);
    opt.upper = lsrtde::Vec(6, 5.0);
    auto rosenbrock = [](const lsrtde::Vec& x){
        double s = 0.0;
        for (size_t j = 0; j + 1 < x.size(); j++)
            s += 100.0 * std::pow(x[j + 1] - x[j] * x[j], 2) + std::pow(1.0 - x[j], 2);
        return s;
    };
    CHECK(lsrtde::minimize(rosenbrock, opt).f < 1e-8);
}


int main(){
    const std::pair<const char*, void (*)()> tests[] = {
        {"thesis tables 4.4 and 4.5", thesis_tables}, {"other thesis pricers", other_thesis_pricers},
         {"short maturities", short_maturities},
        {"Riccati closed form (alpha = 1)", riccati_closed_form},
        {"price properties", price_properties},       {"calibration objective", objective_function},
        {"CSV files", csv_files},                     {"L-SRTDE on Rosenbrock", optimiser}};
    for (const auto& [name, test] : tests){
        const int before = failures;
        try{ test(); } catch (const std::exception& e){ failures++; std::printf("  EXCEPTION %s\n", e.what()); }
        std::printf("%s  %s\n", failures == before ? "ok    " : "FAILED", name);
    }
    return failures > 0;
}
