# Plot time series aggregates

Plots all temporal aggregations of a time series

## Usage

``` r
# S3 method for class 'tsaggregates'
plot(x, series = "all", ...)

# S3 method for class 'tsaggregates'
autoplot(object, series = "all", ...)
```

## Arguments

- x:

  `tsaggregates` object, produced by
  [`tsaggregates()`](https://pkg.robjhyndman.com/thief/reference/tsaggregates.md).

- series:

  The series to plot, given by their indexes or names. By default, all
  series are plotted.

- ...:

  Other arguments passed to
  [`stats::plot.ts()`](https://rdrr.io/r/stats/plot.ts.html) or
  [`forecast::autoplot.ts()`](https://pkg.robjhyndman.com/forecast/reference/autoplot.ts.html).

- object:

  `tsaggregates` object, produced by
  [`tsaggregates()`](https://pkg.robjhyndman.com/thief/reference/tsaggregates.md).

## Value

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) is called for
its side effect and returns `NULL` invisibly.
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
returns a ggplot object.

## Author

Rob J Hyndman

## Examples

``` r
deathagg <- tsaggregates(USAccDeaths)
plot(deathagg, series = c(1, 2, 4, 6))

plot(deathagg, series = c("Monthly", "Annual"))


library(ggplot2)
autoplot(deathagg)
```
