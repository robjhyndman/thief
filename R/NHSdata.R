#' Accident and Emergency demand in the UK
#'
#' Weekly demand of Accident & Emergency departments in the UK,
#' from 7 November 2010 to 7 June 2015.
#'
#' @format A multiple time series (class `mts`) of 240 weekly observations
#' (frequency 52) on 13 series, in thousands:
#' \describe{
#'   \item{Columns 1--4}{A&E attendances at Type 1 (major A&E), Type 2
#'   (single specialty) and Type 3 (other A&E and minor injury unit)
#'   departments, and in total.}
#'   \item{Columns 5--8}{The same attendances, counting only those who
#'   spent more than 4 hours in A&E.}
#'   \item{Columns 9--12}{Emergency admissions via Type 1 A&E, via all A&E,
#'   other emergency admissions (not via A&E), and total emergency
#'   admissions.}
#'   \item{Column 13}{Number of patients spending more than 4 hours from the
#'   decision to admit to admission.}
#' }
#'
#' @source NHS England, A&E Attendances and Emergency Admissions statistics.
#'
#' @keywords datasets
#'
#' @examples
#' library(ggplot2)
#' autoplot(AEdemand, xlab = "Year", ylab = "Demand ('000)") +
#'   ggtitle("Accident & Emergency Demand in the UK") +
#'   theme(
#'     legend.position = "bottom", legend.title = element_blank(),
#'     legend.text = element_text(size = 6), legend.key.width = unit(0.4, "cm")
#'   ) +
#'   guides(colour = guide_legend(ncol = 2))
#'
#' \donttest{
#'
#' # Demonstration of the adjustment of all temporal aggregates
#' # using Total Emergency Admissions
#'
#' total <- AEdemand[, 12]
#' totalagg <- tsaggregates(total)
#' plot(totalagg, main = "Total Emergency Admissions")
#'
#' # Base forecasts
#' base <- list()
#' for (i in 1:5) {
#'   base[[i]] <- forecast(auto.arima(totalagg[[i]]))
#' }
#' base[[6]] <- forecast(auto.arima(totalagg[[6]]), h = 2)
#'
#' # Reconciled forecasts
#' reconciled <- reconcilethief(base)
#'
#' k <- 52 / vapply(reconciled, function(f) frequency(f$mean), numeric(1))
#' main <- paste0(names(totalagg), " (k=", k, ")")
#' par(mfrow = c(2, 3))
#' for (i in 6:1) {
#'   ylim <- range(base[[i]]$mean, base[[i]]$x, reconciled[[i]]$mean)
#'   plot(base[[i]],
#'     main = main[i], fcol = "white",
#'     PI = FALSE, ylim = ylim, xlim = c(2010.5, 2017.5)
#'   )
#'   polygon(c(2015.45, 2020, 2020, 2015.45),
#'     c(0, 0, 1e5, 1e5),
#'     col = "grey", border = FALSE
#'   )
#'   lines(base[[i]]$mean, col = "red", lty = 2)
#'   lines(reconciled[[i]]$mean, col = "blue")
#' }
#' }
"AEdemand"
