#' Plot time series aggregates
#'
#' Plots all temporal aggregations of a time series
#'
#' @param x `tsaggregates` object, produced by [tsaggregates()].
#' @param object `tsaggregates` object, produced by [tsaggregates()].
#' @param series The series to plot, given by their indexes or names. By
#' default, all series are plotted.
#' @param ... Other arguments passed to [stats::plot.ts()]
#' or [forecast::autoplot.ts()].
#'
#' @return `plot()` is called for its side effect and returns `NULL`
#' invisibly. `autoplot()` returns a ggplot object.
#'
#' @method plot tsaggregates
#'
#' @examples
#' deathagg <- tsaggregates(USAccDeaths)
#' plot(deathagg, series = c(1, 2, 4, 6))
#' plot(deathagg, series = c("Monthly", "Annual"))
#'
#' library(ggplot2)
#' autoplot(deathagg)
#' @author Rob J Hyndman
#' @export
#' @importFrom stats plot.ts
#' @importFrom graphics plot

plot.tsaggregates <- function(x, series = "all", ...) {
  tmp <- mts.from.tsaggregates(x, series, ...)
  args <- tmp$args
  args$x <- tmp$tsmat
  if (!("main" %in% names(args))) {
    args$main <- deparse(substitute(x))
  }
  if (length(tmp$series) == 1L && !("ylab" %in% names(args))) {
    args$ylab <- names(x)[tmp$series]
  }
  if (length(tmp$series) <= 6L && !("nc" %in% names(args))) {
    args$nc <- 1L
  }
  do.call(plot.ts, args)
}

#' @importFrom forecast autoplot
#' @rdname plot.tsaggregates
#' @method autoplot tsaggregates
#' @export

autoplot.tsaggregates <- function(object, series = "all", ...) {
  tmp <- mts.from.tsaggregates(object, series, ...)
  args <- tmp$args
  args$object <- tmp$tsmat
  args$facets <- TRUE
  if (!("main" %in% names(args))) {
    args$main <- deparse(substitute(object))
  }
  if (!("ylab" %in% names(args))) {
    if (length(tmp$series) == 1L) {
      args$ylab <- names(object)[tmp$series]
    } else {
      args$ylab <- ""
    }
  }
  do.call(autoplot, args)
}

#' @importFrom stats approx frequency is.ts time ts tsp "tsp<-"

mts.from.tsaggregates <- function(x, series, ...) {
  nseries <- length(x)

  if (identical(series, "all")) {
    series <- seq_len(nseries)
  } else if (is.character(series)) {
    unknown <- setdiff(series, names(x))
    if (length(unknown) > 0L) {
      stop(
        "Unknown series: ",
        paste(unknown, collapse = ", "),
        ". Choose from: ",
        paste(names(x), collapse = ", "),
        call. = FALSE
      )
    }
    series <- match(series, names(x))
  }
  if (length(series) > 10L) {
    stop("Too many series to plot. Please select a subset.", call. = FALSE)
  }
  if (min(series) < 1L || max(series) > nseries) {
    stop("series should be between 1 and ", nseries, call. = FALSE)
  }

  args <- list(...)

  # Create linearly interpolated mts object
  times <- time(x[[1]])
  tsmat <- matrix(0, nrow = length(times), ncol = nseries)

  tsmat[, 1] <- x[[1]]
  if (nseries > 1L) {
    for (j in 2:nseries) {
      if (length(x[[j]]) > 1L) {
        tsmat[, j] <- approx(time(x[[j]]), x[[j]], xout = times)$y
      } else {
        # approx() needs two points, so show the single value as a constant
        tsmat[, j] <- as.numeric(x[[j]])
      }
    }
  }
  tsmat <- ts(tsmat)
  tsp(tsmat) <- tsp(x[[1]])
  colnames(tsmat) <- names(x)
  tsmat <- tsmat[, series]

  if (!("xlab" %in% names(args))) {
    m <- frequency(x[[1]])
    if (m %in% c(4L, 12L, 8760L, 17520L)) {
      args$xlab <- "Year"
    } else if (m == 7L) {
      args$xlab <- "Week"
    } else if (m %in% c(24L, 48L)) {
      args$xlab <- "Day"
    } else if (m %in% c(168L, 336L)) {
      args$xlab <- "Week"
    } else {
      args$xlab <- "Time"
    }
  }

  return(list(tsmat = tsmat, args = args, series = series))
}
