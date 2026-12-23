#include <cctype>
#include <cmath>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include "market/market_data.hpp"
#include "settings.hpp"

namespace Mkt{

    double MarketData::maturity(const int m) const {
        return static_cast<double>(maturity_days[m]) / NumSet::days_per_year;
    }


    void MarketData::validate() const {
        if (!(S_0 > 0.0)){
            throw std::invalid_argument("MarketData: spot must be positive");
        }
        if (maturity_days.empty() || strikes.empty()){
            throw std::invalid_argument("MarketData: maturity / strike grid is empty");
        }
        for (size_t m = 0; m < maturity_days.size(); m++){
            if (maturity_days[m] < 1 || (m > 0 && maturity_days[m] <= maturity_days[m - 1])){
                throw std::invalid_argument("MarketData: maturities must be >= 1 day and strictly increasing");
            }
        }
        for (size_t n = 0; n < strikes.size(); n++){
            if (!(strikes[n] > 0.0)){
                throw std::invalid_argument("MarketData: strikes must be positive");
            }
        }
        if (forwards.size() != maturity_days.size() || discounts.size() != maturity_days.size()){
            throw std::invalid_argument("MarketData: forwards / discounts must have one entry per maturity");
        }
        for (size_t m = 0; m < maturity_days.size(); m++){
            if (!(forwards[m] > 0.0) || !(discounts[m] > 0.0)){
                throw std::invalid_argument("MarketData: forwards / discounts must be positive");
            }
        }
    }


    MarketData flat_rate(const double S_0, const double r, const std::vector<int>& maturity_days,
        const std::vector<double>& strikes){

        MarketData mkt;
        mkt.S_0 = S_0;
        mkt.maturity_days = maturity_days;
        mkt.strikes = strikes;
        mkt.forwards.resize(maturity_days.size());
        mkt.discounts.resize(maturity_days.size());

        for (size_t m = 0; m < maturity_days.size(); m++){
            const double T = mkt.maturity(static_cast<int>(m));
            mkt.discounts[m] = std::exp(-r * T);
            mkt.forwards[m] = S_0 / mkt.discounts[m];
        }

        mkt.validate();
        return mkt;
    }



    // ----------------------------------------------------------------
    // CSV of observed implied volatilities
    // ----------------------------------------------------------------
    namespace{

        std::string trim(const std::string& x){
            const size_t a = x.find_first_not_of(" \t\r");
            if (a == std::string::npos) return "";
            const size_t b = x.find_last_not_of(" \t\r");
            return x.substr(a, b - a + 1);
        }

        std::vector<std::string> split(const std::string& line){
            std::vector<std::string> cells;
            std::stringstream ss(line);
            std::string cell;
            while (std::getline(ss, cell, ',')) cells.push_back(trim(cell));
            if (!line.empty() && line.back() == ',') cells.push_back("");
            return cells;
        }

        double to_number(const std::string& cell, const std::string& where){
            std::string low;
            for (char c : cell) low += static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
            if (low.empty() || low == "nan" || low == "na" || low == "n/a"){
                return std::numeric_limits<double>::quiet_NaN();
            }
            size_t used = 0;
            double x = 0.0;
            try{
                x = std::stod(cell, &used);
            }
            catch (...){
                used = 0;
            }
            if (used != cell.size()){
                throw std::invalid_argument("read_iv_csv: non-numeric entry '" + cell + "' at " + where);
            }
            return x;
        }

    }


    IVSurface read_iv_csv(const std::string& path){

        std::ifstream file(path);
        if (!file){
            throw std::runtime_error("read_iv_csv: cannot open " + path);
        }

        IVSurface surf;
        std::string line;
        int line_no = 0;
        bool header = true;

        while (std::getline(file, line)){
            line_no++;
            if (trim(line).empty()) continue;
            const std::vector<std::string> cells = split(line);
            const std::string where = path + ", line " + std::to_string(line_no);

            if (header){
                // days,K_1,...,K_n
                for (size_t n = 1; n < cells.size(); n++){
                    const double K = to_number(cells[n], where);
                    if (!std::isfinite(K)){
                        throw std::invalid_argument("read_iv_csv: missing strike at " + where);
                    }
                    surf.strikes.push_back(K);
                }
                if (surf.strikes.empty()){
                    throw std::invalid_argument("read_iv_csv: no strikes in the header at " + where);
                }
                header = false;
                continue;
            }

            // T_m,iv_m1,...,iv_mn
            if (cells.size() != surf.strikes.size() + 1){
                throw std::invalid_argument("read_iv_csv: row length differs from the header at " + where);
            }
            const double d = to_number(cells[0], where);
            if (!std::isfinite(d) || d != std::round(d)){
                throw std::invalid_argument("read_iv_csv: maturity must be an integer number of days at " + where);
            }
            surf.maturity_days.push_back(static_cast<int>(d));

            std::vector<double> row(surf.strikes.size());
            for (size_t n = 0; n < surf.strikes.size(); n++){
                row[n] = to_number(cells[n + 1], where);
            }
            surf.iv.push_back(row);
        }

        if (surf.maturity_days.empty()){
            throw std::invalid_argument("read_iv_csv: no maturities in " + path);
        }
        return surf;
    }

}
