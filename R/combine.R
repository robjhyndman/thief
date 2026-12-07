#' Reconcile temporal hierarchical forecasts
#'
#' Takes forecasts of time series at all levels of temporal aggregation
#' and combines them using the temporal hierarchical approach of Athanasopoulos et al (2017).
#'
#' @param forecasts List of forecasts. Each element must be a time series of forecasts,
#' or a forecast object.
#' The number of forecasts should be equal to k times the seasonal period for each series,
#' where k is the same across all series.
#' @param comb Combination method of temporal hierarchies, taking one of the following values:
#'
#' * `"struc"`: Structural scaling - weights from temporal hierarchy
#' * `"mse"`: Variance scaling - weights from in-sample MSE
#' * `"ols"`: Unscaled OLS combination weights
#' * `"bu"`: Bottom-up combination -- i.e., all aggregate forecasts are ignored.
#' * `"shr"`: GLS using a shrinkage (to block diagonal) estimate of residuals
#' * `"sam"`: GLS using sample covariance matrix of residuals
#'
#' @param mse A vector of one-step MSE values corresponding to each of the forecast series.
#' @param residuals List of residuals corresponding to each of the forecast models.
#' Each element must be a time series of residuals. If `forecasts` contains a list of
#' forecast objects, then the residuals will be extracted automatically and this argument
#' is not needed. However, it will be used if not `NULL`.
#' @param returnall If `TRUE`, a list of time series corresponding to the first argument
#' is returned, but now reconciled. Otherwise, only the most disaggregated series is returned.
#' @param aggregatelist Deprecated. The aggregation levels are taken from the
#' frequencies of `forecasts`.
#'
#' @return
#'   List of reconciled forecasts in the same format as `forecasts`, ordered
#'   from the most disaggregated to the most aggregated series.
#' If `returnall==FALSE`, only the most disaggregated series is returned.
#' @references Athanasopoulos, G., Hyndman, R.J., Kourentzes, N., and
#' Petropoulos, F. (2017) Forecasting with temporal hierarchies.
#' *European Journal of Operational Research*, **262**(1), 60--74.
#' \doi{10.1016/j.ejor.2017.02.046}
#' @seealso [thief()], [tsaggregates()]
#'
#' @examples
#' # Construct aggregates
#' aggts <- tsaggregates(USAccDeaths)
#'
#' # Compute forecasts
#' fc <- list()
#' for (i in seq_along(aggts)) {
#'   fc[[i]] <- forecast(auto.arima(aggts[[i]]), h = 2 * frequency(aggts[[i]]))
#' }
#'
#' # Reconcile forecasts
#' reconciled <- reconcilethief(fc)
#'
#' # Plot forecasts before and after reconcilation
#' par(mfrow = c(2, 3))
#' for (i in seq_along(fc)) {
#'   plot(reconciled[[i]], main = names(aggts)[i])
#'   lines(fc[[i]]$mean, col = "red")
#' }
#' @export
#' @importFrom forecast is.constant
#' @importFrom stats residuals
#' @author Rob J Hyndman

reconcilethief <- function(
  forecasts,
  comb = c("struc", "mse", "ols", "bu", "shr", "sam"),
  mse = NULL,
  residuals = NULL,
  returnall = TRUE,
  aggregatelist = NULL
) {
  comb <- match.arg(comb)
  if (!is.null(aggregatelist)) {
    .Deprecated(
      msg = "The aggregatelist argument of reconcilethief() is deprecated and ignored. The aggregation levels are taken from the frequencies of the forecasts."
    )
  }
  if (comb == "mse" && is.null(mse)) {
    stop("comb = \"mse\" needs the mse argument", call. = FALSE)
  }

  # If forecasts is a list of forecast objects, then
  # extract list of forecast time series and list of residual time series
  if (inherits(forecasts[[1]], "forecast")) {
    returnclass <- "forecast"
    origf <- forecasts
    # Grab residuals
    if (is.null(residuals)) {
      residuals <- list()
      for (i in seq_along(forecasts)) {
        residuals[[i]] <- residuals(forecasts[[i]], type = "response")
      }
    }
    # Grab forecasts
    for (i in seq_along(forecasts)) {
      forecasts[[i]] <- forecasts[[i]]$mean
    }
  } else {
    returnclass <- "ts"
  }

  if (comb == "mse" && length(mse) != length(forecasts)) {
    stop("mse must have one value per forecast series", call. = FALSE)
  }
  if (!is.null(residuals)) {
    if (length(residuals) != length(forecasts)) {
      stop("residuals must have one series per forecast series", call. = FALSE)
    }
    # Discard partial years at start of residual series
    for (i in seq_along(residuals)) {
      if (is.ts(residuals[[i]])) {
        tspy <- tsp(residuals[[i]])
        fullyears <- trunc(length(residuals[[i]]) / tspy[3])
        residuals[[i]] <- ts(
          utils::tail(residuals[[i]], fullyears * tspy[3]),
          frequency = tspy[3],
          end = tspy[2]
        )
      }
    }
  }

  # Find seasonal periods
  freq <- vapply(forecasts, frequency, numeric(1))
  if (length(freq) < 2L) {
    stop("Reconciliation needs at least two levels of aggregation", call. = FALSE)
  }
  if (min(freq) != 1L) {
    stop("Minimum seasonal period should be 1", call. = FALSE)
  }
  if (anyDuplicated(freq)) {
    stop("Each forecast series must have a different frequency", call. = FALSE)
  }
  m <- max(freq)
  if (any(abs(m / freq - round(m / freq)) > 1e-8)) {
    stop(
      "The frequency of each forecast series must divide the largest frequency",
      call. = FALSE
    )
  }
  # Put in order
  k <- rev(order(freq))
  forecasts <- forecasts[k]
  freq <- freq[k]
  # Keep everything else in the same order
  if (returnclass == "forecast") {
    origf <- origf[k]
  }
  if (!is.null(residuals)) {
    residuals <- residuals[k]
  }
  if (!is.null(mse)) {
    mse <- mse[k]
  }

  # Check series each have same equivalent lengths.
  lengths <- vapply(forecasts, length, integer(1))
  if (!is.constant(lengths / freq)) {
    stop("Forecast series must have the same equivalent lengths", call. = FALSE)
  }

  # Bottom up
  if (comb == "bu") {
    # Some combination
    bts <- forecasts[[1]]
  } else {
    # Summing matrix: one row per series in the hierarchy, from the most
    # aggregated level down to the bottom level, one column per bottom series
    smat <- summing_matrix(m / rev(freq))

    # Set up matrix of forecasts in the same structure: one column per year
    nc <- length(forecasts[[1]]) / m
    fmat <- do.call(rbind, lapply(rev(forecasts), matrix, ncol = nc))

    # OLS or WLS reconciliation
    if (comb %in% c("struc", "ols", "mse")) {
      # Variances of the base forecast errors
      if (comb == "struc") {
        w <- Matrix::rowSums(smat)
      } else if (comb == "ols") {
        w <- rep(1, nrow(smat))
      } else if (comb == "mse") {
        w <- rep(rev(mse), rev(freq))
      }
    } else {
      # GLS reconciliation
      # Set up matrix of residuals in right structure
      if (is.null(residuals)) {
        stop("GLS needs residuals", call. = FALSE)
      }
      nc <- length(residuals[[1]]) / m
      rmat <- do.call(rbind, lapply(rev(residuals), matrix, ncol = nc))
      # Drop periods with missing residuals (e.g., first obs of naive fits)
      rmat <- t(rmat)
      rmat <- rmat[stats::complete.cases(rmat), , drop = FALSE]
      # The sample covariance is singular unless there are more complete
      # periods of residuals than series in the hierarchy
      if (comb == "sam" && nrow(rmat) <= ncol(rmat)) {
        stop(
          "comb = \"sam\" needs more complete periods of residuals (",
          nrow(rmat),
          ") than series in the hierarchy (",
          ncol(rmat),
          "). Use comb = \"shr\" instead.",
          call. = FALSE
        )
      }
      w <- if (comb == "sam") crossprod(rmat) / nrow(rmat) else shrink_cov(rmat)
    }
    bts <- reconcile_bottom(fmat, smat, w)
    # Turn resulting reconciled forecasts back into a ts object
    bts <- ts(c(bts))
    tsp(bts) <- tsp(forecasts[[1]])
  }

  # Now figure out what to return
  # Aggregate the reconciled series to the same levels as the input
  aggregatelist <- m / freq
  if (returnall) {
    allts <- tsaggregates(bts, aggregatelist = aggregatelist)
    # Keep the input time attributes, which can differ from the aggregates
    # computed here by rounding error
    for (i in seq_along(allts)) {
      tsp(allts[[i]]) <- tsp(forecasts[[i]])
    }
  }
  if (returnclass == "ts") {
    # Just return time series
    if (!returnall) {
      return(bts)
    } else {
      return(allts)
    }
  } else {
    # return forecast objects
    if (!returnall) {
      adj <- as.numeric(bts) - as.numeric(origf[[1]]$mean)
      origf[[1]]$mean <- bts
      if (!is.null(origf[[1]]$lower)) {
        origf[[1]]$lower <- sweep(origf[[1]]$lower, 1, adj, "+")
        origf[[1]]$upper <- sweep(origf[[1]]$upper, 1, adj, "+")
      }
      return(origf[[1]])
    } else {
      for (i in seq_along(origf)) {
        adj <- as.numeric(allts[[i]]) - as.numeric(origf[[i]]$mean)
        origf[[i]]$mean <- allts[[i]]
        if (!is.null(origf[[i]]$lower)) {
          origf[[i]]$lower <- sweep(origf[[i]]$lower, 1, adj, "+")
          origf[[i]]$upper <- sweep(origf[[i]]$upper, 1, adj, "+")
        }
      }
      return(origf)
    }
  }
}

# Sparse summing matrix of a temporal hierarchy.
# k: aggregation orders, from the most aggregated level (k = m) to the
# bottom level (k = 1). Row j of level k sums bottom series (j-1)k+1, ..., jk.
summing_matrix <- function(k) {
  m <- max(k)
  # Row of each bottom series within each level, one column per level
  rows <- vapply(k, function(ki) (seq_len(m) - 1L) %/% ki + 1L, numeric(m))
  offset <- cumsum(c(0, m / k[-length(k)]))
  Matrix::sparseMatrix(
    i = c(sweep(rows, 2, offset, "+")),
    j = rep(seq_len(m), length(k)),
    x = 1,
    dims = c(sum(m / k), m)
  )
}

# Reconciled bottom level forecasts (S'W^{-1}S)^{-1} S'W^{-1} y.
# fmat: base forecasts, one row per series in the hierarchy, one column per year
# smat: sparse summing matrix
# w: vector of error variances (diagonal W) or error covariance matrix
reconcile_bottom <- function(fmat, smat, w) {
  if (is.matrix(w)) {
    # W is dense, so whiten with its Cholesky factor and solve densely
    r <- tryCatch(chol(w), error = function(e) {
      stop(
        "The residual covariance matrix is not positive definite ",
        "(for example, because the residuals are themselves coherent). ",
        "Use comb = \"shr\" or comb = \"struc\" instead.",
        call. = FALSE
      )
    })
    a <- backsolve(r, as.matrix(smat), transpose = TRUE)
    z <- backsolve(r, fmat, transpose = TRUE)
    qr.coef(qr(a), z)
  } else {
    # Diagonal W: sparse Cholesky solve of the normal equations
    a <- Matrix::Diagonal(x = 1 / sqrt(w)) %*% smat
    z <- fmat / sqrt(w)
    as.matrix(Matrix::solve(Matrix::crossprod(a), Matrix::crossprod(a, z)))
  }
}

# Shrinkage estimate of the residual covariance matrix, shrinking towards
# its diagonal (Schafer and Strimmer, 2005), with uncentred moments.
# x: residuals, one row per period, one column per series in the hierarchy
shrink_cov <- function(x) {
  n <- nrow(x)
  covm <- crossprod(x) / n
  tar <- diag(diag(covm))
  xs <- scale(x, center = FALSE, scale = sqrt(diag(covm)))
  v <- (crossprod(xs^2) - crossprod(xs)^2 / n) / (n * (n - 1))
  diag(v) <- 0
  d <- (stats::cov2cor(covm) - diag(nrow(covm)))^2
  lambda <- max(min(sum(v) / sum(d), 1), 0)
  lambda * tar + (1 - lambda) * covm
}
