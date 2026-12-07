test_that("reconcilethief handles length-1 series with rounding differences in start (#19)", {
  set.seed(1)
  # Start times of tsaggregates() and forecast() differ by ~1e-13 here
  y <- ts(rnorm(101) + 10, start = c(1990, 1), frequency = 12)
  fc <- lapply(tsaggregates(y), function(x) {
    forecast::forecast(forecast::ets(x), h = frequency(x))
  })
  expect_false(identical(
    tsp(fc[[6]]$mean)[1],
    tsp(tsaggregates(fc[[1]]$mean)[[6]])[1]
  ))
  expect_no_warning(rec <- reconcilethief(fc))
  annual <- rec[[length(rec)]]
  expect_length(annual$mean, 1)
  expect_false(anyNA(annual$lower))
  expect_false(anyNA(annual$upper))
  expect_equal(dim(annual$lower), c(1, 2))
  # Intervals are shifted by the same adjustment as the mean
  adj <- as.numeric(annual$mean) - as.numeric(fc[[6]]$mean)
  expect_equal(as.numeric(annual$lower), as.numeric(fc[[6]]$lower) + adj)
})

make_fc <- function(y = USAccDeaths, h = 12) {
  lapply(tsaggregates(y), function(x) {
    forecast::forecast(forecast::ets(x), h = h / (12 / frequency(x)))
  })
}

test_that("reconcilethief makes forecasts coherent across all combinations", {
  fc <- make_fc()
  for (comb in c("struc", "mse", "ols")) {
    mse <- vapply(fc, function(f) mean(residuals(f)^2), numeric(1))
    rec <- reconcilethief(fc, comb = comb, mse = mse)
    expect_length(rec, length(fc))
    expect_s3_class(rec[[1]], "forecast")
    # Aggregates equal the sums of the reconciled bottom level
    expect_equal(as.numeric(rec[[length(rec)]]$mean), sum(rec[[1]]$mean))
    expect_equal(sum(rec[[3]]$mean), sum(rec[[1]]$mean))
  }
})

test_that("reconcilethief GLS combinations give coherent forecasts", {
  set.seed(1)
  # Quarterly data: 7 series in the hierarchy and 20 years of residuals.
  # Trend models, as mean models would give coherent residuals and
  # a singular covariance matrix
  y <- ts(rnorm(80, 100) + 1:80, frequency = 4)
  fc <- lapply(tsaggregates(y), function(x) {
    forecast::forecast(forecast::ets(x, model = "AAN"), h = frequency(x))
  })
  for (comb in c("shr", "sam")) {
    rec <- reconcilethief(fc, comb = comb)
    expect_equal(sum(rec[[2]]$mean), sum(rec[[1]]$mean))
    expect_equal(as.numeric(rec[[3]]$mean), sum(rec[[1]]$mean))
  }
})

test_that("comb = 'sam' errors when the sample covariance is singular", {
  set.seed(1)
  # Monthly data: 28 series but only 20 years of residuals
  fc <- make_fc(ts(rnorm(240, 100), frequency = 12))
  expect_error(reconcilethief(fc, comb = "sam"), "Use comb = \"shr\"")
  expect_no_error(reconcilethief(fc, comb = "shr"))
})

test_that("reconcilethief bottom-up keeps the bottom forecasts", {
  fc <- make_fc()
  rec <- reconcilethief(fc, comb = "bu")
  expect_equal(as.numeric(rec[[1]]$mean), as.numeric(fc[[1]]$mean))
})

test_that("reconcilethief returnall = FALSE returns only the bottom level", {
  fc <- make_fc()
  rec <- reconcilethief(fc, returnall = FALSE)
  expect_s3_class(rec, "forecast")
  expect_length(rec$mean, 12)
})

test_that("reconcilethief accepts plain ts lists", {
  fc <- lapply(make_fc(), function(f) f$mean)
  rec <- reconcilethief(fc, comb = "ols")
  expect_s3_class(rec, "tsaggregates")
  expect_equal(sum(rec[[length(rec)]]), sum(rec[[1]]))
  bts <- reconcilethief(fc, comb = "ols", returnall = FALSE)
  expect_s3_class(bts, "ts")
  expect_length(bts, 12)
})

test_that("reconcilethief validates input", {
  fc <- lapply(make_fc(), function(f) f$mean)
  expect_error(reconcilethief(fc[-length(fc)]), "Minimum seasonal period")
  bad <- fc
  bad[[1]] <- ts(bad[[1]][1:6], frequency = 12)
  expect_error(reconcilethief(bad), "same equivalent lengths")
  expect_error(reconcilethief(fc, comb = "shr"), "GLS needs residuals")
  expect_error(reconcilethief(fc, comb = "foo"), "should be one of")
})

test_that("reconcilethief does not depend on the order of the input list", {
  fc <- make_fc()
  mse <- vapply(fc, function(f) mean(residuals(f)^2), numeric(1))
  for (comb in c("struc", "mse")) {
    expect_no_warning(rec <- reconcilethief(fc, comb = comb, mse = mse))
    expect_no_warning(
      rec2 <- reconcilethief(rev(fc), comb = comb, mse = rev(mse))
    )
    expect_equal(rec2, rec)
  }
})

test_that("reconcilethief gives a clear error when comb = 'mse' has no mse", {
  expect_error(
    reconcilethief(make_fc(), comb = "mse"),
    "needs the mse argument"
  )
})

test_that("reconcilethief returns the input levels when only some are used", {
  fc <- lapply(
    tsaggregates(USAccDeaths, aggregatelist = c(1, 3, 12)),
    function(x) forecast::forecast(forecast::ets(x), h = frequency(x))
  )
  expect_no_warning(rec <- reconcilethief(fc))
  expect_length(rec, 3)
  expect_equal(
    vapply(rec, function(f) length(f$mean), integer(1)),
    c(12L, 4L, 1L),
    ignore_attr = TRUE
  )
  expect_equal(sum(rec[[2]]$mean), sum(rec[[1]]$mean))
  expect_equal(as.numeric(rec[[3]]$mean), sum(rec[[1]]$mean))
})

test_that("the aggregatelist argument of reconcilethief is deprecated", {
  fc <- lapply(make_fc(), function(f) f$mean)
  expect_warning(
    rec <- reconcilethief(fc, aggregatelist = c(1, 2, 3, 4, 6, 12)),
    "deprecated"
  )
  expect_equal(rec, reconcilethief(fc))
})

test_that("comb = 'mse' weights each level by its own mse with a subset of levels", {
  fc <- lapply(
    tsaggregates(USAccDeaths, aggregatelist = c(1, 3, 12)),
    function(x) forecast::forecast(forecast::ets(x), h = frequency(x))
  )
  mse <- c(1, 1e6, 1e6)
  expect_no_warning(rec <- reconcilethief(fc, comb = "mse", mse = mse))
  # A tiny bottom-level mse means the bottom forecasts barely change
  expect_equal(
    as.numeric(rec[[1]]$mean),
    as.numeric(fc[[1]]$mean),
    tolerance = 1e-4
  )
})

test_that("reconcilethief uses residuals on the original scale", {
  # With a Box-Cox transformation, innovation residuals are on the log scale
  fc <- lapply(tsaggregates(USAccDeaths), function(x) {
    forecast::forecast(forecast::ets(x, lambda = 0), h = frequency(x))
  })
  response <- lapply(fc, function(f) f$x - f$fitted)
  expect_equal(
    reconcilethief(fc, comb = "shr"),
    reconcilethief(fc, comb = "shr", residuals = response)
  )
})

test_that("reconcilethief trims user-supplied residuals to whole years", {
  set.seed(1)
  # 101 months: every level has a partial year at the start
  y <- ts(rnorm(101, 100), start = c(1990, 1), frequency = 12)
  fc <- lapply(tsaggregates(y), function(x) {
    forecast::forecast(forecast::ets(x), h = frequency(x))
  })
  res <- lapply(fc, function(f) f$x - f$fitted)
  expect_no_warning(rec <- reconcilethief(fc, comb = "shr", residuals = res))
  expect_equal(rec, reconcilethief(fc, comb = "shr"))
})

test_that("reconcilethief checks the lengths of mse and residuals", {
  fc <- make_fc()
  expect_error(
    reconcilethief(fc, comb = "mse", mse = 1:2),
    "mse must have one value per forecast series"
  )
  res <- lapply(fc, residuals)
  expect_error(
    reconcilethief(fc, comb = "shr", residuals = res[-1]),
    "residuals must have one series per forecast series"
  )
})

test_that("reconcilethief validates the frequencies of the forecasts", {
  expect_error(
    reconcilethief(list(ts(1:3))),
    "at least two levels"
  )
  expect_error(
    reconcilethief(
      list(ts(1:12, frequency = 12), ts(1:5, frequency = 5), ts(1)),
      comb = "ols"
    ),
    "divide"
  )
  expect_error(
    reconcilethief(
      list(ts(1:12, frequency = 12), ts(1:12, frequency = 12), ts(1)),
      comb = "ols"
    ),
    "different frequency"
  )
})

test_that("reconciled forecasts keep the time attributes of the input", {
  set.seed(1)
  y <- ts(rnorm(101) + 10, start = c(1990, 1), frequency = 12)
  fc <- lapply(tsaggregates(y), function(x) {
    forecast::forecast(forecast::ets(x), h = frequency(x))
  })
  rec <- reconcilethief(fc)
  for (i in seq_along(rec)) {
    expect_identical(tsp(rec[[i]]$mean), tsp(fc[[i]]$mean))
    expect_identical(tsp(rec[[i]]$mean), tsp(rec[[i]]$lower))
  }
  rects <- reconcilethief(lapply(fc, `[[`, "mean"))
  for (i in seq_along(rects)) {
    expect_identical(tsp(rects[[i]]), tsp(fc[[i]]$mean))
  }
})

test_that("summing_matrix sums blocks of bottom series at each level", {
  s <- as.matrix(summing_matrix(c(4, 2, 1)))
  expect_equal(
    s,
    rbind(
      c(1, 1, 1, 1),
      c(1, 1, 0, 0),
      c(0, 0, 1, 1),
      diag(4)
    )
  )
})

test_that("reconcilethief gives the GLS projection of the base forecasts", {
  set.seed(1)
  # Quarterly data: 7 series in the hierarchy and 20 years of residuals
  y <- ts(rnorm(80, 100) + 1:80, frequency = 4)
  fc <- lapply(tsaggregates(y), function(x) {
    forecast::forecast(forecast::ets(x, model = "AAN"), h = 2 * frequency(x))
  })
  s <- as.matrix(summing_matrix(c(4, 2, 1)))
  yhat <- rbind(
    matrix(fc[[3]]$mean, ncol = 2),
    matrix(fc[[2]]$mean, ncol = 2),
    matrix(fc[[1]]$mean, ncol = 2)
  )
  res <- cbind(
    matrix(residuals(fc[[3]]), byrow = TRUE, ncol = 1),
    matrix(residuals(fc[[2]]), byrow = TRUE, ncol = 2),
    matrix(residuals(fc[[1]]), byrow = TRUE, ncol = 4)
  )
  mse <- vapply(fc, function(f) mean(residuals(f)^2), numeric(1))
  wmat <- list(
    struc = diag(rowSums(s)),
    ols = diag(7),
    mse = diag(rep(rev(mse), c(1, 2, 4))),
    sam = crossprod(res) / nrow(res),
    shr = shrink_cov(res)
  )
  for (comb in names(wmat)) {
    winv <- solve(wmat[[comb]])
    bottom <- solve(t(s) %*% winv %*% s, t(s) %*% winv %*% yhat)
    rec <- reconcilethief(fc, comb = comb, mse = mse)
    expect_equal(as.numeric(rec[[1]]$mean), c(bottom), info = comb)
  }
})

test_that("shrink_cov shrinks the uncentred covariance towards its diagonal", {
  set.seed(1)
  x <- matrix(rnorm(60), ncol = 3)
  covm <- crossprod(x) / 20
  shr <- shrink_cov(x)
  # Diagonal is kept and off-diagonal elements are scaled by 1 - lambda
  expect_equal(diag(shr), diag(covm))
  ratio <- shr[upper.tri(shr)] / covm[upper.tri(covm)]
  expect_equal(ratio, rep(ratio[1], 3))
  expect_true(ratio[1] > 0 && ratio[1] < 1)
})

test_that("GLS gives a clear error when the residual covariance is singular", {
  set.seed(42)
  # Mean models at every level give residuals that are themselves coherent
  y <- ts(rnorm(80, 100), frequency = 4)
  fc <- lapply(tsaggregates(y), function(x) {
    forecast::forecast(forecast::Arima(x, order = c(0, 0, 0)), h = frequency(x))
  })
  expect_error(reconcilethief(fc, comb = "sam"), "not positive definite")
  expect_no_error(reconcilethief(fc, comb = "shr"))
})
