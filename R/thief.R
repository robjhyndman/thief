#' Temporal hierarchical forecasting
#'
#' Takes a time series as input and produces forecasts using
#' the temporal hierarchical approach of Athanasopoulos et al (2017).
#'
#' @param y        Time series input. The seasonal period is `frequency(y)`.
#' @param m        Deprecated. The seasonal period is always taken from `frequency(y)`.
#' @param h        Forecast horizon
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
#' @param aggregatelist User-selected list of forecast aggregates to consider
#' @param ...   Arguments to be passed to the time series modelling function
#' (such as `ets` or `auto.arima`), or to `forecastfunction`.
#'
#' @details This function computes the temporal aggregates of `y` using
#' [tsaggregates()], then calculates all forecasts using the model function
#' specified by `usemodel` or `forecastfunction`, and finally reconciles the
#' forecasts using [reconcilethief()]. The reconciled forecasts of `y`
#' are returned.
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
#' @import forecast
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
  comb <- match.arg(comb)
  if (is.null(forecastfunction)) {
    usemodel <- match.arg(usemodel)
  } else {
    # Label the method by the function's name, if it has one
    ff <- substitute(forecastfunction)
    usemodel <- if (
      is.name(ff) || (is.call(ff) && identical(ff[[1]], quote(`::`)))
    ) {
      deparse(ff)
    } else {
      "custom"
    }
  }

  # Check input is a univariate time series
  if (!inherits(y, "ts")) {
    stop("y must be a time series object")
  }
  if (NCOL(y) > 1L) {
    stop("y must be a univariate time series")
  }

  # The seasonal period is always the frequency of y
  if (!is.null(m)) {
    .Deprecated(
      msg = "The m argument of thief() is deprecated and will be removed. The seasonal period is taken from frequency(y); use ts() to set it."
    )
    if (m != frequency(y)) {
      stop(
        "m must equal frequency(y). To use a different seasonal period, set the frequency of y using ts()"
      )
    }
  }
  m <- frequency(y)

  # Make sure the time series is seasonal
  if (m <= 1L) {
    stop("Seasonal period (m) must be greater than 1")
  }
  if (length(y) < 2 * m) {
    stop("I need at least 2 periods of data")
  }
  if (!is.numeric(h) || length(h) != 1L || is.na(h) || h < 1 || h != round(h)) {
    stop("h must be a positive whole number")
  }

  # Check validity of aggregatelist argument
  if (!is.null(aggregatelist)) {
    if (!((1 %in% aggregatelist) && (m %in% aggregatelist))) {
      stop(
        "aggregatelist must include most disaggregate level (seasonal period m)
           AND most aggregated level (with seasonal period 1)"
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
    list(x = y, mean = bts, fitted = fits, residuals = y - fits),
    class = "forecast"
  )
  out$method <- paste("THieF-", toupper(usemodel), sep = "")
  return(out)
}

#-------------------------------------------------
th.forecast <- function(aggy, h = NULL, usemodel, forecastfunction, ...) {
  # Produce forecasts for multiple temporal aggregation levels with predefined models
  #
  # Inputs:
  #   aggy        List of time series to be forecast
  #   h           Forecast horizon. Default is m*2
  #   usemodel    Model used for forecasting each aggregation level
  #
  # Outputs:
  #   frc         Uncombined temporal hierarchy forecasts
  #   fitted      Uncombined temporal hierarchy fitted values
  #   residual    Uncombined temporal hierarchy residuals
  #   mse         Mean squared errors for each temporal aggregation level
  #   mseh        Mean squared errors per horizon for each temporal aggregation level
  #
  # Example:
  #   aggy <- tsaggregates(USAccDeaths)
  #   th.forecast(aggy,h=20)
  #
  # Nikolaos Kourentzes and Rob J Hyndman

  # Calculate forecast horizons
  n.k <- length(aggy)
  freq <- unlist(lapply(aggy, frequency))
  m <- max(freq)
  AL <- m / freq
  H <- m / AL * ceiling(h / m)

  # Initialise
  frc <- fitted <- resid <- mseh <- vector("list", n.k)
  mse <- vector("numeric", n.k)

  # Model estimation and forecasts
  for (k in 1:n.k) {
    temp <- th.forecast.loop(aggy[[k]], H[[k]], usemodel, forecastfunction, ...)
    frc[[k]] <- temp$frc
    fitted[[k]] <- temp$fitted
    resid[[k]] <- temp$resid
    mse[k] <- temp$mse
    mseh[[k]] <- temp$mseh
  }

  # Return forecasts
  # names(frc) <- names(fitted) <- names(resid) <- names(mseh) <- names(mse) <- names(aggy)

  return(list(
    forecast = frc,
    fitted = fitted,
    residuals = resid,
    mse = mse,
    mseh = mseh
  ))
}

#-------------------------------------------------
th.forecast.loop <- function(y, h, usemodel, forecastfunction, ...) {
  # Loop for model forecasts
  # Produce forecasts and other information for univariate series y
  # Forecast horizon h
  # Return list of forecasts, fitted values, residuals, mse, etc.

  m <- frequency(y)

  if (!is.null(forecastfunction)) {
    fc <- forecastfunction(y, h, ...)
    # Check if PI returned.
    if (!is.null(fc$lower)) {
      # Check only 80% PI is saved
      if (is.element(80, fc$level)) {
        fc$lower <- as.matrix(fc$lower)[, fc$level == 80]
      } else {
        fc$lower <- NULL
      }
    }
  } else if (usemodel == "ets") {
    fit <- try(forecast::ets(y, ...), silent = TRUE)
    # Do something simpler if ets model doesn't work
    # This is only necessary for versions of the package before 22 Aug 2016 (7.2beta)
    if (is.element("try-error", class(fit))) {
      # Use HW if there is enough data and the data is seasonal
      if (frequency(y) > 1L & length(y) >= 2 * frequency(y)) {
        fit <- fc <- forecast::hw(
          y,
          h = h,
          level = 80,
          initial = "simple",
          alpha = 0.2,
          beta = 0.1,
          gamma = 0.01
        )
      } else {
        # Otherwise just use Holt's
        fit <- fc <- forecast::holt(
          y,
          h = h,
          level = 80,
          initial = "simple",
          alpha = 0.2,
          beta = 0.1
        )
      }
    } else {
      fc <- forecast::forecast(fit, h = h, level = 80)
    }
  } else if (usemodel == "arima") {
    fit <- forecast::auto.arima(y, ...)
    fc <- forecast::forecast(fit, h = h, level = 80)
  } else if (usemodel == "theta") {
    fc <- forecast::thetaf(y, h = h, level = 80, ...)
  } else {
    # Seasonal naive forecast
    if (usemodel == "snaive") {
      # Naive forecast
      fc <- forecast::snaive(y, h = h, level = 80, ...)
    } else {
      fc <- forecast::naive(y, h = h, level = 80, ...)
    }
  }

  # Calculate fitted residuals and MSE
  fitted <- fitted(fc)
  if (is.null(fitted) & !is.null(fc$residuals)) {
    fitted <- y - fc$residuals
  }
  if (!is.null(fitted)) {
    resid <- y - fitted
  } else {
    resid <- NULL
  }
  mse <- mean(resid^2, na.rm = TRUE)

  # Only keep full years of fitted values and residuals
  # Remove partial year from start
  tspy <- tsp(y)
  fullyears <- trunc(length(y) / m)
  fitted <- ts(utils::tail(fitted, fullyears * m), frequency = m, end = tspy[2])
  resid <- ts(utils::tail(resid, fullyears * m), frequency = m, end = tspy[2])

  # Compute MSE and MSEH
  if (!is.null(fc$lower)) {
    mseh <- ((fc$mean - fc$lower) / stats::qnorm(0.9))^2
  } else {
    mseh <- NULL
  }

  return(list(
    frc = fc$mean,
    mse = mse,
    mseh = mseh,
    fitted = fitted,
    resid = resid
  ))
}
