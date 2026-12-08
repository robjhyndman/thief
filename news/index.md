# Changelog

## thief (development version)

### Breaking changes

- [`reconcilethief()`](https://pkg.robjhyndman.com/thief/reference/reconcilethief.md)
  and [`thief()`](https://pkg.robjhyndman.com/thief/reference/thief.md)
  with `comb = "sam"` now give an error, rather than unreliable
  forecasts, when the residual covariance matrix is singular (as with
  naive and seasonal naive models) or there are too few periods of
  residuals to estimate it.
- The `m` argument of
  [`thief()`](https://pkg.robjhyndman.com/thief/reference/thief.md) and
  the `aggregatelist` argument of
  [`reconcilethief()`](https://pkg.robjhyndman.com/thief/reference/reconcilethief.md)
  are deprecated; both are now taken from the frequencies of the data.
- [`tsaggregates()`](https://pkg.robjhyndman.com/thief/reference/tsaggregates.md)
  now gives an error when `m` differs from the frequency of a `ts`
  input.

### Minor improvements and bug fixes

- hts is no longer a dependency, and ggplot2 has moved from Imports to
  Suggests.
- [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  and [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
  `tsaggregates` object can select series by name, and no longer show
  length-1 aggregates as zero.
- [`reconcilethief()`](https://pkg.robjhyndman.com/thief/reference/reconcilethief.md)
  fixes several bugs: incorrect prediction intervals for a one-period
  horizon at the annual level
  ([\#19](https://github.com/robjhyndman/thief/issues/19)), forecasts
  not ordered from finest to coarsest, `comb = "mse"` with only some
  aggregation levels, GLS reconciliation of Box-Cox models, and partial
  years in the `residuals` argument.
- [`reconcilethief()`](https://pkg.robjhyndman.com/thief/reference/reconcilethief.md)
  now returns the same aggregation levels and time attributes as its
  input, and checks its inputs more thoroughly.
- [`thief()`](https://pkg.robjhyndman.com/thief/reference/thief.md) with
  `comb = "shr"` now works with naive and seasonal naive models.
- [`thief()`](https://pkg.robjhyndman.com/thief/reference/thief.md)
  checks `h` and `frequency(y)` more thoroughly and labels forecasts
  from custom functions better.
- [`tsaggregates()`](https://pkg.robjhyndman.com/thief/reference/tsaggregates.md)
  now aggregates the first series when `aggregatelist` omits 1, and
  returns a `ts` as the first element when `y` is not a `ts`.

## thief 0.3

CRAN release: 2018-01-24

- [`thief()`](https://pkg.robjhyndman.com/thief/reference/thief.md)
  handles the `forecastfunction` argument better.
- Bug fixes.
- Added a pkgdown site.

## thief 0.2

CRAN release: 2016-09-07

- First version on CRAN.

## thief 0.1

GitHub release: 2016-08-22

- First version on GitHub.
