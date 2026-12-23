# Options pricing and calibration: Heston and rough Heston

C++20 code for pricing European options in the Heston and rough Heston models and for calibrating rough Heston to an
implied volatility surface. It accompanies my master thesis in mathematics at ETH Zurich,
[*On Pricing Aspects of Vanilla Options in the Heston and Rough Heston Models*](docs/thesis.pdf) (2026).

**In one minute**

- **Problem.** In equity markets the volatility skew is steepest at short maturities. The classical Heston model
  struggles to reproduce this. The rough Heston model can, but it has no closed-form characteristic function, so every
  price needs the numerical solution of many fractional differential equations.
- **What I built.** Four Fourier pricers (two models, two integration contours), a parallel solver for the fractional
  Riccati equation, and a six-parameter calibration with a differential evolution optimiser.
- **What I found.** Deforming the integration contour cuts the time per rough Heston price from tens or hundreds of
  milliseconds to a few, but it loses accuracy for very short maturities and extreme strikes. The slower flat contour
  is the safer reference as it is mathematically more robust. On a personal note, it is very impressive to me that the deformation works in the first place.

![Implied volatility against strike for rough Heston and Heston at four maturities](docs/figures/smiles.png)

*Same parameters in both models. The rough Heston skew is much steeper at one week and one month, and the two models
nearly agree at two years. Data: [`results/four_pricers.csv`](results/four_pricers.csv).*

## Results

**Pricing.** The tests check the pricers against the thesis: the flat rough Heston pricer against the published tables
to four decimals of implied volatility, and the other three against the prices saved by the original programs. The
thesis reports these times per price on an Apple M1:

| Rough Heston, time per price | 1 day | 1 month | 1 year | 2 years |
|---|---|---|---|---|
| Flat contour | about 870 ms | about 65 ms | about 145 ms | about 560 ms |
| Deformed contour | about 2.8 ms | about 0.9 ms | about 1.6 ms | about 2.8 ms |

**Calibration.** The calibration is an extension that is not part of the thesis. It is tested on synthetic data: a
surface priced with known parameters, which the optimiser has to recover from a random start.

After 20,000 objective evaluations the calibrated model fits the 52 quotes with a root mean squared error of 0.028
volatility points and a largest error of 0.063 (for scale, the surface ranges from about 18 to 26 points).

| Parameter | True | Calibrated |
|---|---|---|
| $H = \alpha - 1/2$ (roughness) | 0.120 | 0.108 |
| $\rho$ (correlation) | -0.681 | -0.711 |
| $v_0$ (initial variance) | 0.0392 | 0.0393 |
| $\gamma\nu$ (effective vol of vol) | 0.0331 | 0.0299 |
| $\gamma\theta$ (effective drift) | 0.0316 | 0.0266 |
| $\gamma$ (mean reversion speed) | 0.100 | 0.020 |

The surface is recovered closely, but the parameters are not all pinned down. Mean reversion $\gamma$ is far from its
true value, and $\nu$ and $\theta$ move to compensate: the products $\gamma\nu$ and $\gamma\theta$ are much closer.
A good fit alone is therefore not evidence that $\gamma$, $\nu$ and $\theta$ are individually right.

## How it works

**1. Characteristic function.** With $\alpha = H + 1/2$, the rough Heston characteristic function is the exponential of
integrals of $h$, the solution of the fractional Riccati equation

$$D^\alpha h = -\tfrac12(\xi^2 + i\xi) + \gamma(i\xi\rho\nu - 1)h + \tfrac12(\gamma\nu)^2h^2, \qquad h(\xi, 0) = 0.$$

It is solved with a fractional Adams predictor-corrector scheme. The equations for different $\xi$ are independent, so
they run in parallel with OpenMP. For $\alpha = 1$ this is the classical Heston model, which has a closed form.

**2. Price.** The put is an integral along the line $\xi = u + i\omega$ in the complex plane:

$$P = -\frac{K e^{-rT}}{\pi}\,\mathrm{Re}\int_0^\infty e^{i\xi\log(F/K)}\,\frac{\Phi(\xi)}{\xi(\xi+i)}\,du .$$

**3. Contour.** The integral is only valid where the characteristic function is analytic. For rough Heston the thesis
derives an explicit range for $\omega$ from the moment bounds of El Euch and Rosenbaum. The flat pricer uses the
midpoint of that range, separately for each maturity.

**4. Deformed contour.** Bending the line with a hyperbolic sine makes the integrand decay faster, so fewer points are
needed. For rough Heston this step works well numerically but is not proven.

**5. Calibration.** The objective is the mean squared error in implied volatility, with penalties for parameters that
cannot be priced. L-SRTDE, an adaptive differential evolution method, minimises it without derivatives.

### Design choices

- **One damping factor per maturity.** The admissible range shrinks as maturity grows, so a single value would be
  poor for some maturities or not allowed at all.
- **Solve once, price many strikes.** The expensive part does not depend on the strike, the initial variance or the
  long-run variance, so one solve per maturity covers the whole strike grid.
- **Finer time steps for short maturities.** One step per day is enough for long maturities. For a one-day option it
  gave errors of up to half a volatility point, so every maturity gets at least 50 steps.
- **Quotes without information are left out.** Far from the spot at very short maturities, an option's time value is
  smaller than the rounding error of its price.

### Limitations

- The calibration has only been run on synthetic data, not on market quotes.
- Rates are flat and there are no dividends, although the pricer accepts any forward and discount factor per maturity.
- For very short maturities, implied volatilities far from the spot are rounding noise. This shows in the one-day and
  one-week rows of `four_pricers.csv`.

## Build and run

You need CMake 3.20 or later, a C++20 compiler and OpenMP (on macOS: `brew install cmake libomp`).

```sh
cmake -S . -B build
cmake --build build
ctest --test-dir build --output-on-failure
```

| Program | What it does | Output |
|---|---|---|
| `build/main_pricer` | Prices one rough Heston surface | `results/rHeston_implied_vols.csv` |
| `build/main_compare` | Runs all four pricers on the same options | `results/four_pricers.csv` |
| `build/main_cali [file.csv]` | Calibrates rough Heston; allow about two hours on four cores | `results/rHeston_calibrated_iv.csv` |

Model parameters, grids and calibration settings are in [`src/settings.hpp`](src/settings.hpp).
`python scripts/plot_smiles.py` redraws the figure and needs matplotlib.

## Where things are

| Path | Contents |
|---|---|
| `src/riccati/` | Fractional Adams solver, parallel over the integration grid |
| `src/pricing/` | Flat and deformed rough Heston pricers, Heston pricers |
| `src/calibration/` | Objective function and calibration |
| `src/optimiser/` | L-SRTDE optimiser, header only |
| `src/market/` | Forwards, discount factors and CSV input |
| `apps/`, `tests/` | The three programs and the tests |
| `data/` | Synthetic surface used for the calibration |
| `third_party/` | Peter Jäckel's *Let's Be Rational*, under its own notice |

## References

- S. Boyarchenko, M. de Innocentis, S. Levendorskiĭ (2025), *Fast Reliable Pricing and Calibration of the Rough Heston
  Model*, [arXiv:2508.15080](https://arxiv.org/abs/2508.15080)
- O. El Euch, M. Rosenbaum (2018), *Perfect Hedging in Rough Heston Models*, Annals of Applied Probability 28
- O. El Euch, M. Rosenbaum (2019), *The Characteristic Function of Rough Heston Models*, Mathematical Finance 29
- K. Diethelm, N. J. Ford, A. D. Freed (2002), *A Predictor-Corrector Approach for the Numerical Solution of Fractional
  Differential Equations*, Nonlinear Dynamics 29
- P. Jäckel (2015), *Let's Be Rational*, Wilmott 2015
- V. Stanovov, E. Semenkin (2024), *Success Rate-based Adaptive Differential Evolution L-SRTDE for CEC 2024
  Competition*, IEEE CEC 2024

## Licence

The code is released under the [MIT licence](LICENSE). This does not cover the thesis (`docs/thesis.pdf`), which
remains all rights reserved, or the code in `third_party/`, which keeps its own notices.
