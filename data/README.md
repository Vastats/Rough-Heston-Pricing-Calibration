# Data

`synthetic_iv.csv` is **not market data**. It is an implied volatility surface priced by `main_pricer` with the
parameters in `src/settings.hpp`, used to check that the calibration recovers a surface the model can produce.

Format: one row per maturity (in days), one column per strike, implied volatilities in decimals. `NaN` marks a missing
quote.

Quotes that carry no information are left out. For very short maturities and strikes far from the spot, the option's
time value is below the rounding error of the price, so its implied volatility is noise. This includes the 1 day quote
at strike 0.70 and the 7 day quote at strike 1.25.
