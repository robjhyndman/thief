#' Non-overlapping temporal aggregation of a time series
#'
#' Computes the non-overlapping temporal aggregates of a time series: the sums
#' over every block of `k` consecutive observations, for each `k` that is a
#' factor of the seasonal period `m`.
#'
#' @param y Univariate time series. If it is not a `ts` object, it is treated
#' as a time series with frequency `m`.
#' @param m Integer seasonal period. Defaults to `frequency(y)`, and must equal
#' it when `y` is a `ts` object.
#' @param align Indicates how the aggregates are to be aligned:
#' either with the `start` of the series or the `end` of the series.
#' For forecasting purposes, it should be set to `end`.
#' @param aggregatelist Optional vector of the orders of aggregation `k` to
#' compute, such as `c(1, 3, 12)` for monthly, quarterly and annual series.
#' Values that are not factors of `m` are ignored. By default, all factors of
#' `m` are used.
#'
#' @return A list of time series of class `tsaggregates`, ordered by
#' increasing level of aggregation. The first element is `y` itself when 1 is
#' among the orders of aggregation, and the last is the "annual" series (the
#' series aggregated over all seasons) when `m` is among them. Observations
#' that do not make up a whole block are dropped, from the start of the series
#' if `align = "end"` and from the end if `align = "start"`.
#' @seealso [plot.tsaggregates()]
#'
#' @examples
#' tsaggregates(USAccDeaths)
#' @author Rob J Hyndman
#' @export

tsaggregates <- function(
  y,
  m = frequency(y),
  align = c("end", "start"),
  aggregatelist = NULL
) {
  align <- match.arg(align)
  n <- length(y)
  if (
    !is.numeric(m) ||
      length(m) != 1L ||
      is.na(m) ||
      m < 1 ||
      abs(m - round(m)) > 1e-8
  ) {
    stop("m must be a positive whole number", call. = FALSE)
  }
  m <- as.integer(round(m))
  if (is.ts(y) && abs(frequency(y) - m) > 1e-8) {
    stop(
      "m must equal frequency(y) when y is a ts. To use a different seasonal period, set the frequency of y using ts()",
      call. = FALSE
    )
  }

  # Find all factors of m
  mout <- seq_len(m)
  mout <- mout[m %% mout == 0L]
  mout <- mout[mout <= n]
  if (length(mout) == 0L) {
    stop("Series too short for aggregation", call. = FALSE)
  }

  # If user has specified aggregatelist, then consider only those aggregates
  if (!is.null(aggregatelist)) {
    mout <- mout[mout %in% aggregatelist]
  }
  if (length(mout) == 0L) {
    stop("No valid factors in aggregatelist argument", call. = FALSE)
  }

  k <- length(mout)
  y.out <- vector("list", k)
  # The original series is only an aggregate if period 1 is included
  first <- if (mout[1L] == 1L) 2L else 1L
  if (!is.ts(y)) {
    y <- ts(y, frequency = m)
  }
  if (first == 2L) {
    y.out[[1L]] <- y
  }
  for (i in seq_len(k)[seq_len(k) >= first]) {
    if (align == "end") {
      start <- n %% mout[i] + 1L
    } else {
      start <- 1L
    }
    nk <- trunc(n / mout[i])
    tmp <- matrix(y[start - 1L + seq_len(mout[i] * nk)], ncol = nk)
    y.out[[i]] <- ts(
      colSums(tmp),
      frequency = m / mout[i],
      start = tsp(y)[1] + (start - 1) / m
    )
  }
  names(y.out) <- paste("Period", m / mout)
  # Give names to common periods
  if (m == 4L) {
    names(y.out)[mout == 4L] <- "Annual"
    names(y.out)[mout == 2L] <- "Biannual"
    names(y.out)[mout == 1L] <- "Quarterly"
  } else if (m == 12L) {
    names(y.out) <- paste0(mout, "-Monthly")
    names(y.out)[mout == 12L] <- "Annual"
    names(y.out)[mout == 6L] <- "Biannual"
    names(y.out)[mout == 3L] <- "Quarterly"
    names(y.out)[mout == 1L] <- "Monthly"
  } else if (m == 7L) {
    names(y.out)[mout == 7L] <- "Weekly"
    names(y.out)[mout == 1L] <- "Daily"
  } else if (m %in% c(24L, 168L, 8760L)) {
    names(y.out) <- paste0(mout, "-Hourly")
    j <- mout %% 24L == 0L
    names(y.out)[j] <- paste0(mout[j] / 24L, "-Daily")
    j <- mout %% 168L == 0L
    names(y.out)[j] <- paste0(mout[j] / 168L, "-Weekly")
    j <- mout %% 8760L == 0L
    names(y.out)[j] <- paste0(mout[j] / 8760L, "-Yearly")
    names(y.out)[mout == 8760L] <- "Annual"
    names(y.out)[mout == 2190L] <- "Quarterly"
    names(y.out)[mout == 168L] <- "Weekly"
    names(y.out)[mout == 24L] <- "Daily"
    names(y.out)[mout == 1L] <- "Hourly"
  } else if (m %in% c(48L, 336L, 17520L)) {
    names(y.out) <- paste0(mout, "-Half-hourly")
    j <- mout %% 2L == 0L
    names(y.out)[j] <- paste0(mout[j] / 2L, "-Hourly")
    j <- mout %% 48L == 0L
    names(y.out)[j] <- paste0(mout[j] / 48L, "-Daily")
    j <- mout %% 336L == 0L
    names(y.out)[j] <- paste0(mout[j] / 336L, "-Weekly")
    j <- mout %% 17520L == 0L
    names(y.out)[j] <- paste0(mout[j] / 17520L, "-Yearly")
    names(y.out)[mout == 17520L] <- "Annual"
    names(y.out)[mout == 4380L] <- "Quarterly"
    names(y.out)[mout == 336L] <- "Weekly"
    names(y.out)[mout == 48L] <- "Daily"
    names(y.out)[mout == 2L] <- "Hourly"
    names(y.out)[mout == 1L] <- "Half-hourly"
  } else if (m == 52L) {
    names(y.out) <- paste0(mout, "-Weekly")
    names(y.out)[mout == 52L] <- "Annual"
    names(y.out)[mout == 26L] <- "Biannual"
    names(y.out)[mout == 13L] <- "Quarterly"
    names(y.out)[mout == 1L] <- "Weekly"
  }
  return(structure(y.out, class = "tsaggregates"))
}
