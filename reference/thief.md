# Temporal hierarchical forecasting

Takes a time series as input and produces forecasts using the temporal
hierarchical approach of Athanasopoulos et al (2017).

## Usage

``` r
thief(
  y,
  m = NULL,
  h = frequency(y) * 2,
  comb = c("struc", "mse", "ols", "bu", "shr", "sam"),
  usemodel = c("ets", "arima", "theta", "naive", "snaive"),
  forecastfunction = NULL,
  aggregatelist = NULL,
  ...
)
```

## Arguments

- y:

  Time series input. The seasonal period is `frequency(y)`.

- m:

  Deprecated. The seasonal period is always taken from `frequency(y)`.

- h:

  Forecast horizon, a positive whole number. Defaults to two seasonal
  periods.

- comb:

  Combination method of temporal hierarchies, taking one of the
  following values:

  - `"struc"`: Structural scaling - weights from temporal hierarchy

  - `"mse"`: Variance scaling - weights from in-sample MSE

  - `"ols"`: Unscaled OLS combination weights

  - `"bu"`: Bottom-up combination – i.e., all aggregate forecasts are
    ignored.

  - `"shr"`: GLS using a shrinkage (to block diagonal) estimate of
    residuals

  - `"sam"`: GLS using sample covariance matrix of residuals

- usemodel:

  Model used for forecasting each aggregation level:

  - `"ets"`: exponential smoothing, using the
    [`forecast::ets()`](https://pkg.robjhyndman.com/forecast/reference/ets.html)
    function.

  - `"arima"`: arima, using the
    [`forecast::auto.arima()`](https://pkg.robjhyndman.com/forecast/reference/auto.arima.html)
    function.

  - `"theta"`: theta method, using the
    [`forecast::thetaf()`](https://pkg.robjhyndman.com/forecast/reference/forecast.theta_model.html)
    function.

  - `"naive"`: random walk forecasts

  - `"snaive"`: seasonal naive forecasts, based on the last year of
    observed data.

- forecastfunction:

  User-defined function to be used instead of `usemodel`. The function
  must take a time series as the first argument, and the forecast
  horizon as the second argument. It must return an object of class
  `forecast`.

- aggregatelist:

  Optional vector of the orders of temporal aggregation to use, as in
  [`tsaggregates()`](https://pkg.robjhyndman.com/thief/reference/tsaggregates.md).
  It must include 1 (the series itself) and `frequency(y)` (the annual
  series). By default, all factors of `frequency(y)` are used.

- ...:

  Arguments to be passed to the time series modelling function (such as
  `ets` or `auto.arima`), or to `forecastfunction`. They are used at
  every level of aggregation, so they must suit both seasonal and
  non-seasonal series: for example, `model = "AAA"` in
  [`forecast::ets()`](https://pkg.robjhyndman.com/forecast/reference/ets.html)
  fails for the annual series.

## Value

forecast object. It contains the reconciled point forecasts (`mean`),
fitted values and residuals, but no prediction intervals.

## Details

This function computes the temporal aggregates of `y` using
[`tsaggregates()`](https://pkg.robjhyndman.com/thief/reference/tsaggregates.md),
then calculates all forecasts using the model function specified by
`usemodel` or `forecastfunction`, and finally reconciles the forecasts
using
[`reconcilethief()`](https://pkg.robjhyndman.com/thief/reference/reconcilethief.md).
The reconciled forecasts of `y` are returned.

[`forecast::ets()`](https://pkg.robjhyndman.com/forecast/reference/ets.html)
cannot model seasonal periods greater than 24. With the default
`usemodel = "ets"`, any level with a higher frequency (such as the
weekly and fortnightly levels of weekly data) is modelled without
seasonality, with a warning. Use `usemodel = "arima"` or a
`forecastfunction` such as
[`forecast::stlf()`](https://pkg.robjhyndman.com/forecast/reference/forecast.stl.html)
to model that seasonality.

## References

Athanasopoulos, G., Hyndman, R.J., Kourentzes, N., and Petropoulos, F.
(2017) Forecasting with temporal hierarchies. *European Journal of
Operational Research*, **262**(1), 60–74.
[doi:10.1016/j.ejor.2017.02.046](https://doi.org/10.1016/j.ejor.2017.02.046)

## See also

[`reconcilethief()`](https://pkg.robjhyndman.com/thief/reference/reconcilethief.md)

## Author

Rob J Hyndman and Nikolaos Kourentzes

## Examples

``` r
# \donttest{

# Select ARIMA models for all series using auto.arima()
z <- thief(AEdemand[, 12], usemodel = "arima")
plot(z)


# Use your own function
ftbats <- function(y, h, ...) {
  forecast(tbats(y), h, ...)
}
z <- thief(AEdemand[, 12], forecastfunction = ftbats)
plot(z)

# }
```
