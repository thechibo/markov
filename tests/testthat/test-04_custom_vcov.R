test_that("custom transition covariances use row order and preserve point estimates", {
  x <- MarkovChain(c(0.4, 0.6), matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE))
  variance <- c(1, 4, 9, 16)
  covariance <- diag(variance) + 0.25
  diag(covariance) <- variance
  dense <- ci_p(x, n = 100, vcov = covariance)
  expect_equal(dense$std.error, c(0.1, 0.2, 0.3, 0.4))
  expect_equal(dense$estimate, ci_p(x, n = 100)$estimate)
  callback <- function(model, k) {
    expect_identical(model, x)
    expect_identical(k, 2L)
    Matrix::Diagonal(4, variance)
  }
  power <- ci_pk(x, k = 2L, n = 100, vcov = callback)
  expect_equal(power$std.error, dense$std.error)
  expect_equal(power$estimate, ci_pk(x, k = 2L, n = 100)$estimate)
  stationary <- ci_stat(x, n = 100, vcov = c(1, 4))
  expect_equal(stationary$std.error, c(0.1, 0.2))
  expect_identical(stationary$estimate, ci_stat(x, n = 100)$estimate)
})

test_that("custom covariance bypasses restrictions of the default estimator", {
  paths <- rep(c("a", "a", "b", "b", "a"), 6L)
  constraints <- rbind(a = c(a = NA, b = "p"), b = c(a = "p", b = NA))
  x <- fit(paths, constraints = constraints)
  expect_error(ci_p(x, n = 100), "unrestricted")
  expect_equal(ci_p(x, n = 100, vcov = rep(1, 4))$std.error, rep(0.1, 4))
  expect_equal(ci_stat(x, n = 100, vcov = c(1, 4))$std.error, c(0.1, 0.2))
  expect_equal(ci_rel(x, time = 2L, up = "a", n = 100, vcov = 1)$std.error, 0.1)
  expect_error(ci_stat(MarkovChain(c(1, 0), diag(2)), 100, vcov = c(1, 4)),
               "unique stationary distribution")
})

test_that("forecast and occupancy callbacks follow the documented output order", {
  x <- MarkovChain(c(0.4, 0.6), matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE))
  times <- c(2L, 0L, 2L)
  seen <- list()
  forecast_vcov <- function(model, time, initial, type) {
    expect_identical(model, x)
    expect_identical(time, times)
    expect_identical(type, "state")
    seen[[length(seen) + 1L]] <<- initial
    (seq_len(6L) + initial[["1"]]) ^ 2
  }
  result <- ci_state_prob(x, times, n = 100, initial = "1", vcov = forecast_vcov)
  expect_equal(result$std.error, (2:7) / 10)
  expect_identical(result$estimate, ci_state_prob(x, times, 100, initial = "1")$estimate)
  forecasts <- predict(x, list("1", "2", "1"), time = times, n = 100, vcov = forecast_vcov)
  expect_identical(seen, list(c("1" = 1, "2" = 0), c("1" = 1, "2" = 0), c("1" = 0, "2" = 1)))
  expect_identical(forecasts[[1L]], result)
  expect_identical(forecasts[[1L]], forecasts[[3L]])
  expect_equal(forecasts[[2L]]$std.error, (1:6) / 10)
  expect_error(predict(x, "1", vcov = 0), "Supply `n`", fixed = TRUE)

  paths <- list(c("1", "2"), c("2", "2", "1"))
  svg <- tempfile(fileext = ".svg")
  grDevices::svg(svg)
  on.exit(grDevices::dev.off())
  fitted <- plot_fit(x, paths, n = 100, vcov = function(model, observations, time) {
    expect_identical(model, x)
    expect_identical(observations, paths)
    expect_identical(time, 0:2)
    (1:6) ^ 2
  })
  expect_equal(as.vector(t(fitted$interval$std.error)), (1:6) / 10)
  expect_error(plot_fit(x, paths, vcov = 0), "Supply `n`", fixed = TRUE)
})

test_that("custom covariance is checked before constructing intervals", {
  x <- MarkovChain(c(0.4, 0.6), matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE))
  for (invalid in list(1, c(1, 2, 3, -1), c(1, 2, 3, NA_real_),
                       "not a function", function(x) NULL)) {
    expect_error(ci_p(x, 100, vcov = invalid), "4 finite nonnegative variances")
  }
  asymmetric <- diag(4)
  asymmetric[1, 2] <- 1
  for (invalid in list(diag(2), asymmetric, matrix(Inf, 4, 4),
                       Matrix::Diagonal(4, TRUE))) {
    expect_error(ci_p(x, 100, vcov = invalid), "finite symmetric numeric 4 by 4")
  }
  expect_error(ci_p(x, 100, vcov = diag(c(1, 1, 1, -1))), "nonnegative variances")
})

test_that("normal bootstrap intervals use supplied sampling-scale variances", {
  paths <- rep(c("a", "a", "b", "b", "a", "b"), 20L)
  set.seed(25)
  baseline <- boot_mc(paths, R = 12L, type = c("normal", "basic", "percentile"))
  set.seed(25)
  result <- boot_mc(paths, R = 12L, type = c("normal", "basic", "percentile"),
                    vcov = function(boot) {
                      expect_equal(boot$t, baseline$boot$t)
                      diag(c(1, 4, 9, 16) / 100)
                    })
  normal <- subset(result$summary, type == "normal")
  expect_equal(normal$std.error, (1:4) / 10)
  expect_equal(normal$upper - normal$boot_mean, stats::qnorm(0.975) * (1:4) / 10)
  expect_identical(subset(result$summary, type != "normal"),
                   subset(baseline$summary, type != "normal"))
  expect_error(boot_mc(paths, R = 12L, vcov = rep(0, 4)), "requires `type", fixed = TRUE)
})
