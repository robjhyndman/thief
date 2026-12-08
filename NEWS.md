# thief (development version)

## Breaking changes

- `reconcilethief()` and `thief()` with `comb = "sam"` now give an error, rather than unreliable forecasts, when the residual covariance matrix is singular (as with naive and seasonal naive models) or there are too few periods of residuals to estimate it.
- The `m` argument of `thief()` and the `aggregatelist` argument of `reconcilethief()` are deprecated; both are now taken from the frequencies of the data.
- `tsaggregates()` now gives an error when `m` differs from the frequency of a `ts` input.

## Minor improvements and bug fixes

- hts is no longer a dependency, and ggplot2 has moved from Imports to Suggests.
- `autoplot()` and `plot()` of a `tsaggregates` object can select series by name, and no longer show length-1 aggregates as zero.
- `reconcilethief()` fixes several bugs: incorrect prediction intervals for a one-period horizon at the annual level (#19), forecasts not ordered from finest to coarsest, `comb = "mse"` with only some aggregation levels, GLS reconciliation of Box-Cox models, and partial years in the `residuals` argument.
- `reconcilethief()` now returns the same aggregation levels and time attributes as its input, and checks its inputs more thoroughly.
- `thief()` with `comb = "shr"` now works with naive and seasonal naive models.
- `thief()` checks `h` and `frequency(y)` more thoroughly and labels forecasts from custom functions better.
- `tsaggregates()` now aggregates the first series when `aggregatelist` omits 1, and returns a `ts` as the first element when `y` is not a `ts`.

# thief 0.3

- `thief()` handles the `forecastfunction` argument better.
- Bug fixes.
- Added a pkgdown site.

# thief 0.2

- First version on CRAN.

# thief 0.1

<p class="text-muted">GitHub release: 2016-08-22</p>

- First version on GitHub.
