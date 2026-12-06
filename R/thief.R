#' Temporal hierarchical forecasting
#'
#' Takes a time series as input and produces forecasts using
#' the temporal hierarchical approach of Athanasopoulos et al (2017).
#'
#' @param y        Time series input. The seasonal period is `frequency(y)`.
#' @param m        Deprecated. The seasonal period is always taken from `frequency(y)`.
#' @param h        Forecast horizon, a positive whole number. Defaults to two
#' seasonal periods.
#' @param comb     Combination method of temporal hierarchies, taking one of the following values:
#'
#' * `"struc"`: Structural scaling - weights from temporal hierarchy
#' * `"mse"`: Variance scaling - weights from in-sample MSE
#' * `"ols"`: Unscaled OLS combination weights
#' * `"bu"`: Bottom-up combination -- i.e., all aggregate forecasts are ignored.
#' * `"shr"`: GLS using a shrinkage (to block diagonal) estimate of residuals
#' * `"sam"`: GLS using sample covariance matrix of residuals
#'
#' @param usemodel    Model used for forecasting each aggregation level:
#'
#' * `"ets"`: exponential smoothing, using the [forecast::ets()] function.
#' * `"arima"`: arima, using the [forecast::auto.arima()] function.
#' * `"theta"`: theta method, using the [forecast::thetaf()] function.
#' * `"naive"`: random walk forecasts
#' * `"snaive"`: seasonal naive forecasts, based on the last year of observed data.
#'
#' @param forecastfunction User-defined function to be used instead of `usemodel`. The
#' function must take a time series as the first argument, and the forecast horizon
#' as the second argument. It must return an object of class `forecast`.
#' @param aggregatelist Optional vector of the orders of temporal aggregation
#' to use, as in [tsaggregates()]. It must include 1 (the series itself) and
#' `frequency(y)` (the annual series). By default, all factors of
#' `frequency(y)` are used.
#' @param ...   Arguments to be passed to the time series modelling function
#' (such as `ets` or `auto.arima`), or to `forecastfunction`. They are used at
#' every level of aggregation, so they must suit both seasonal and
#' non-seasonal series: for example, `model = "AAA"` in [forecast::ets()]
#' fails for the annual series.
#'
#' @details This function computes the temporal aggregates of `y` using
#' [tsaggregates()], then calculates all forecasts using the model function
#' specified by `usemodel` or `forecastfunction`, and finally reconciles the
#' forecasts using [reconcilethief()]. The reconciled forecasts of `y`
#' are returned.
#'
#' [forecast::ets()] cannot model seasonal periods greater than 24. With the
#' default `usemodel = "ets"`, any level with a higher frequency (such as the
#' weekly and fortnightly levels of weekly data) is modelled without
#' seasonality, with a warning. Use `usemodel = "arima"` or a
#' `forecastfunction` such as [forecast::stlf()] to model that seasonality.
#'
#' @return
#'   forecast object. It contains the reconciled point forecasts (`mean`),
#'   fitted values and residuals, but no prediction intervals.
#'
#' @references Athanasopoulos, G., Hyndman, R.J., Kourentzes, N., and
#' Petropoulos, F. (2017) Forecasting with temporal hierarchies.
#' *European Journal of Operational Research*, **262**(1), 60--74.
#' \doi{10.1016/j.ejor.2017.02.046}
#' @seealso [reconcilethief()]
#'
#' @examples
#' \donttest{
#'
#' # Select ARIMA models for all series using auto.arima()
#' z <- thief(AEdemand[, 12], usemodel = "arima")
#' plot(z)
#'
#' # Use your own function
#' ftbats <- function(y, h, ...) {
#'   forecast(tbats(y), h, ...)
#' }
#' z <- thief(AEdemand[, 12], forecastfunction = ftbats)
#' plot(z)
#' }
#' @export
#' @importFrom stats fitted
#' @author Rob J Hyndman and Nikolaos Kourentzes

thief <- function(
  y,
  m = NULL,
  h = frequency(y) * 2,
  comb = c("struc", "mse", "ols", "bu", "shr", "sam"),
  usemodel = c("ets", "arima", "theta", "naive", "snaive"),
  forecastfunction = NULL,
  aggregatelist = NULL,
  ...
) {
  series <- deparse(substitute(y), width.cutoff = 500L)[1L]
  comb <- match.arg(comb)
  if (is.null(forecastfunction)) {
    usemodel <- match.arg(usemodel)
  } else {
    # Label the method by the function's name, without any package prefix
    ff <- substitute(forecastfunction)
    if (is.call(ff) && identical(ff[[1]], quote(`::`))) {
      ff <- ff[[3]]
    }
    usemodel <- if (is.name(ff)) {
      deparse(ff)
    } else {
      "custom"
    }
  }

  # Check input is a univariate time series
  if (!inherits(y, "ts")) {
    stop("y must be a time series object", call. = FALSE)
  }
  if (NCOL(y) > 1L) {
    stop("y must be a univariate time series", call. = FALSE)
  }

  # The seasonal period is always the frequency of y
  if (!is.null(m)) {
    .Deprecated(
      msg = "The m argument of thief() is deprecated and will be removed. The seasonal period is taken from frequency(y); use ts() to set it."
    )
    if (m != frequency(y)) {
      stop(
        "m must equal frequency(y). To use a different seasonal period, set the frequency of y using ts()",
        call. = FALSE
      )
    }
  }
  m <- frequency(y)

  # Make sure the time series is seasonal
  if (m <= 1L) {
    stop("Seasonal period (m) must be greater than 1", call. = FALSE)
  }
  if (abs(m - round(m)) > 1e-8) {
    stop(
      "frequency(y) must be a whole number, as the seasonal period is used to aggregate the series",
      call. = FALSE
    )
  }
  if (length(y) < 2 * m) {
    stop("I need at least 2 periods of data", call. = FALSE)
  }
  if (!is.numeric(h) || length(h) != 1L || is.na(h) || h < 1 || h != round(h)) {
    stop("h must be a positive whole number", call. = FALSE)
  }

  # Check validity of aggregatelist argument
  if (!is.null(aggregatelist)) {
    if (!((1 %in% aggregatelist) && (m %in% aggregatelist))) {
      stop(
        "aggregatelist must include 1 (the series itself) and m (the annual aggregate)",
        call. = FALSE
      )
    }
  }

  # Compute aggregate
  aggy <- tsaggregates(y, aggregatelist = aggregatelist)

  # Compute forecasts
  frc <- th.forecast(
    aggy,
    h = h,
    usemodel = usemodel,
    forecastfunction = forecastfunction,
    ...
  )

  # Reconcile forecasts and fitted values
  bts <- reconcilethief(
    frc$forecast,
    comb,
    frc$mse,
    frc$residuals,
    returnall = FALSE
  )
  fits <- reconcilethief(
    frc$fitted,
    comb,
    frc$mse,
    frc$residuals,
    returnall = FALSE
  )
  # Pad fits to same length as data
  fits <- ts(c(rep(NA, length(y) - length(fits)), fits))
  tsp(fits) <- tsp(y)

  # Truncate to h forecasts
  tspb <- tsp(bts)
  bts <- ts(bts[1:h], start = tspb[1], frequency = tspb[3])

  # Construct forecast object to return
  out <- structure(
    list(
      x = y,
      series = series,
      mean = bts,
      fitted = fits,
      residuals = y - fits
    ),
    class = "forecast"
  )
  out$method <- paste0("THieF-", toupper(usemodel))
  return(out)
}

# Forecast each temporal aggregate in aggy. Returns lists of forecasts,
# fitted values and residuals, and a vector of in-sample MSEs.
# Nikolaos Kourentzes and Rob J Hyndman
th.forecast <- function(aggy, h, usemodel, forecastfunction, ...) {
  freq <- vapply(aggy, frequency, numeric(1))
  # Forecast whole years at every level, covering at least h periods of y
  H <- freq * ceiling(h / max(freq))
  out <- Map(
    th.forecast.loop,
    unname(aggy),
    H,
    MoreArgs = list(
      usemodel = usemodel,
      forecastfunction = forecastfunction,
      ...
    )
  )
  list(
    forecast = lapply(out, `[[`, "frc"),
    fitted = lapply(out, `[[`, "fitted"),
    residuals = lapply(out, `[[`, "resid"),
    mse = vapply(out, `[[`, numeric(1), "mse")
  )
}

# Forecast univariate series y for h periods, returning the forecasts,
# the fitted values and residuals for full years, and the in-sample MSE.
th.forecast.loop <- function(y, h, usemodel, forecastfunction, ...) {
  if (!is.null(forecastfunction)) {
    fc <- forecastfunction(y, h, ...)
  } else {
    fc <- switch(
      usemodel,
      ets = forecast::forecast(forecast::ets(y, ...), h = h),
      arima = forecast::forecast(forecast::auto.arima(y, ...), h = h),
      theta = forecast::thetaf(y, h = h, ...),
      naive = forecast::naive(y, h = h, ...),
      snaive = forecast::snaive(y, h = h, ...)
    )
  }

  # Fitted values and residuals on the original scale
  fitted <- fitted(fc)
  if (is.null(fitted) && !is.null(fc$residuals)) {
    fitted <- y - fc$residuals
  }
  if (is.null(fitted)) {
    stop("The forecasts must include fitted values or residuals", call. = FALSE)
  }
  resid <- y - fitted
  mse <- mean(resid^2, na.rm = TRUE)

  # Only keep full years, removing any partial year from the start
  m <- frequency(y)
  n <- trunc(length(y) / m) * m
  end <- tsp(y)[2]
  list(
    frc = fc$mean,
    mse = mse,
    fitted = ts(utils::tail(fitted, n), frequency = m, end = end),
    resid = ts(utils::tail(resid, n), frequency = m, end = end)
  )
}
