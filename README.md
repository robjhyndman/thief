# thief: Temporal HIErarchical Forecasting <img src="man/figures/logo.png" align="right" />

[![R-CMD-check](https://github.com/robjhyndman/thief/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/robjhyndman/thief/actions/workflows/R-CMD-check.yaml)
[![CRAN_Status_Badge](https://www.r-pkg.org/badges/version/thief)](https://cran.r-project.org/package=thief)
[![Downloads](https://cranlogs.r-pkg.org/badges/thief)](https://cran.r-project.org/package=thief)
[![Licence](https://img.shields.io/badge/licence-GPL--3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0.en.html)

The R package *thief* provides methods and tools for generating forecasts at different temporal frequencies using a hierarchical time series approach.

Authors: Rob J Hyndman and Nikolaos Kourentzes

This package implements the methods described in

Athanasopoulos, G., Hyndman, R.J., Kourentzes, N., and Petropoulos, F. (2017) [Forecasting with temporal hierarchies](https://robjhyndman.com/publications/temporal-hierarchies/). *European Journal of Operational Research*, **262**(1), 60--74. [doi:10.1016/j.ejor.2017.02.046](https://doi.org/10.1016/j.ejor.2017.02.046)

## Installation

You can install the **stable** version on [R CRAN](https://cran.r-project.org/package=thief).

```r
install.packages('thief', dependencies = TRUE)
```

You can install the **development** version from [Github](https://github.com/robjhyndman/thief)

```r
# install.packages("pak")
pak::pak("robjhyndman/thief")
```

## Usage

```s
library(thief)
thief(USAccDeaths)
```

## License

This package is free and open source software, licensed under GPL 3.
