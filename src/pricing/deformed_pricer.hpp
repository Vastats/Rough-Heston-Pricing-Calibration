#ifndef DEFORMED_PRICER_HPP
#define DEFORMED_PRICER_HPP

#include <complex>
#include <vector>

#include "settings.hpp"

/*
Documentation:
Rough Heston put prices on the sinh-deformed contour (Section 2.3 of the thesis)
    ksi(y) = b cos(omega1) sinh(y) + i (omega + b sin(omega1) cosh(y)),   y_j = j*mesh, j = 0..N
with the simplified trapezoidal rule in y. It needs far fewer nodes than the flat contour (pricing/pricer.hpp) and
is much faster, but loses accuracy at short maturities and extreme strikes.

The imaginary part of the contour increases with y, so it has to be truncated before it leaves the strip omega < d2(T) of
omega_bounds (pricing/pricer.hpp). thesis_contour takes the largest such N.
*/

namespace PrR{

    struct SinhContour{
        double omega;       // imaginary shift
        double b;           // deformation scale
        double omega1;      // deformation angle (radians)
        double mesh;        // mesh in y
        int N;              // (N+1) nodes
    };

    SinhContour thesis_contour(const NumSet::ModelParams& par, const double T);
    // Inputs:
    //        par -- rHeston model parameters
    //        T -- maturity in years
    /*
        Output:
            Contour of Chapters 3 and 4: omega = 0.325762041, b = 1.014615984, omega1 = 0.2, mesh = 0.01, and N the
            largest integer with Im ksi(N*mesh) < d2(T). Throws if there is none.
    */


    class DeformedPricer{

        public:
            DeformedPricer(const NumSet::ModelParams& par, const double T, const SinhContour& contour,
                const int K_adams = 100);
            // Inputs:
            //        par -- rHeston model parameters
            //        T -- maturity in years
            //        contour -- deformed contour
            //        K_adams -- step number of the fractional Adams scheme on [0, T]
            /*
                Runs the parallel fractional Adams scheme once; prices for any S_0, K, v_0, r reuse it.
            */

            double put(const double S_0, const double K, const double v_0, const double r) const;

        private:
            NumSet::ModelParams par;
            double T, mesh;
            std::vector<std::complex<double>> ksi, dksi;    // contour nodes and derivative with respect to y
            std::vector<std::complex<double>> A, B;         // int_0^T h ds and int_0^T F(ksi, h) ds per node
    };

}

#endif
