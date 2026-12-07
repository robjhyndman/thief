# Changelog

## thief (development version)

- Reconciliation is now done internally rather than with the hts
  package, which is no longer a dependency
- `comb = "sam"` and `comb = "shr"` now give an error when the residual
  covariance matrix is singular, rather than unreliable forecasts. This
  happens when the residuals are linearly dependent across levels, as
  with naive and seasonal naive models.
- Fixed warning and incorrect prediction intervals in
  [`reconcilethief()`](https://pkg.robjhyndman.com/thief/reference/reconcilethief.md)
  when the forecast horizon is one period at the annual level
  ([\#19](https://github.com/robjhyndman/thief/issues/19))
- Reconciled forecasts from
  [`reconcilethief()`](https://pkg.robjhyndman.com/thief/reference/reconcilethief.md)
  keep the time attributes of the input forecasts, so the mean and
  prediction intervals line up exactly
- Deprecated the `m` argument of
  [`thief()`](https://pkg.robjhyndman.com/thief/reference/thief.md). The
  seasonal period is taken from `frequency(y)`.
- [`thief()`](https://pkg.robjhyndman.com/thief/reference/thief.md) with
  `comb = "shr"` or `"sam"` now works with naive and snaive models
- [`reconcilethief()`](https://pkg.robjhyndman.com/thief/reference/reconcilethief.md)
  now gives correct results when the forecasts are not ordered from
  finest to coarsest
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  of a `tsaggregates` object no longer show length-1 aggregates as zero
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  of a `tsaggregates` object can select series by name as well as by
  index
- [`tsaggregates()`](https://pkg.robjhyndman.com/thief/reference/tsaggregates.md)
  now aggregates the first series when `aggregatelist` omits 1, and
  gives an error for an invalid `m`
- [`reconcilethief()`](https://pkg.robjhyndman.com/thief/reference/reconcilethief.md)
  now returns the same aggregation levels as its input when the
  forecasts cover only some levels. Its `aggregatelist` argument is
  deprecated, as the levels are taken from the frequencies of the
  forecasts.
- `comb = "mse"` now weights each level correctly when only some
  aggregation levels are used
- [`reconcilethief()`](https://pkg.robjhyndman.com/thief/reference/reconcilethief.md)
  now checks that `mse` and `residuals` have one element per forecast
  series, and that the forecast frequencies are distinct and divide the
  largest one, giving clear errors instead of all-`NA` forecasts or
  cryptic messages
- `comb = "sam"` now gives an error, rather than unreliable forecasts,
  when there are too few periods of residuals to estimate the covariance
  matrix
- [`reconcilethief()`](https://pkg.robjhyndman.com/thief/reference/reconcilethief.md)
  now uses residuals on the original scale, so GLS reconciliation of
  Box-Cox models is correct
- [`reconcilethief()`](https://pkg.robjhyndman.com/thief/reference/reconcilethief.md)
  now discards partial years from residuals passed in the `residuals`
  argument, as it already did for residuals taken from forecast objects
- [`thief()`](https://pkg.robjhyndman.com/thief/reference/thief.md)
  gives a clear error when `frequency(y)` is not a whole number
- [`thief()`](https://pkg.robjhyndman.com/thief/reference/thief.md) now
  checks that `h` is a positive whole number, records the series name,
  labels forecasts from an anonymous `forecastfunction` as
  `"THieF-CUSTOM"`, and drops the package prefix from the label for a
  function such as
  [`forecast::naive`](https://pkg.robjhyndman.com/forecast/reference/forecast.rw_model.html)
- [`tsaggregates()`](https://pkg.robjhyndman.com/thief/reference/tsaggregates.md)
  now returns a `ts` as the first element when `y` is not a `ts`
- [`tsaggregates()`](https://pkg.robjhyndman.com/thief/reference/tsaggregates.md)
  now gives an error when `m` differs from the frequency of a `ts`
  input, rather than returning inconsistent aggregates
- ggplot2 moved from Imports to Suggests
- Replaced Travis CI with GitHub Actions

## thief 0.3

CRAN release: 2018-01-24

- Improved handling of `forecastfunction` argument in
  [`thief()`](https://pkg.robjhyndman.com/thief/reference/thief.md)
- Bug fixes
- pkgdown documentation

## thief 0.2

CRAN release: 2016-09-07

- First version on CRAN

## thief 0.1

GitHub release: 2016-08-22

- First version on github
