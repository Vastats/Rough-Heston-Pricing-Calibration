#ifndef HESTON_PRICER_HPP
#define HESTON_PRICER_HPP

#include <complex>

/*
Documentation:
Heston put prices by inverse Fourier transform (iFT), with the characteristic function in closed form
(branch-stable form, Proposition 1.8 of the thesis):
    dv_t = kappa (m - v_t) dt + sigma0 sqrt(v_t) dW_t
Two contours, both with the simplified trapezoidal rule (only the left endpoint weighted 1/2):
    1) flat       ksi = u + i*omega
    2) deformed   ksi = b cos(omega1) sinh(y) + i (omega + b sin(omega1) cosh(y))      (Section 2.3)

The rough Heston parameters with alpha = 1 are Heston with kappa = gamma, m = theta, sigma0 = gamma*nu.
*/

namespace heston{

    class Pricer{

        public:
            Pricer(const double kappa, const double m, const double sigma0, const double rho, const double r);
            // Inputs:
            //        kappa -- mean reversion speed
            //        m -- long run variance
            //        sigma0 -- vol of vol
            //        rho -- spot / vol correlation
            //        r -- risk free rate

            double flat_put(const double X_0, const double v_0, const double K, const double T,
                const int N, const double omega, const double mesh) const;
            // Inputs:
            //        X_0 -- log spot
            //        v_0 -- initial variance
            //        K, T -- strike, maturity in years
            //        N, mesh -- (N+1) nodes u_j = j*mesh
            //        omega -- damping factor (> 0 for puts, inside the analyticity strip)

            double deformed_put(const double X_0, const double v_0, const double K, const double T,
                const int N, const double omega, const double mesh, const double b, const double omega1) const;
            // Inputs: as above, with nodes y_j = j*mesh and
            //        b -- deformation scale
            //        omega1 -- deformation angle (radians)

        private:
            double kappa, m, sigma0, rho, r;

            std::complex<double> char_function(const double T, const double X_0, const double v_0,
                const std::complex<double> ksi) const;
    };

}

#endif
