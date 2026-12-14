test_that("edge tables preserve direction, thresholds and self-transitions", {
  P <- StochMat(matrix(c(0.75, 0.25, 1, 0), 2, byrow = TRUE))
  expect_identical(trans_edges(P),
    data.frame(from = c("1", "1", "2"), to = c("1", "2", "1"),
               prob = c(0.75, 0.25, 1)))
  expect_identical(trans_edges(P, 0.75)$prob, c(0.75, 1))
  expect_equal(nrow(trans_edges(StochMat(matrix(0.5, 2, 2)), 1)), 0L)
  expect_error(trans_edges(P, NA_real_), "min_prob")
})

test_that("plots dispatch and condition fitted occupancy on follow-up", {
  output <- tempfile(fileext = ".pdf")
  grDevices::pdf(output)
  on.exit({
    grDevices::dev.off()
    unlink(output)
  })

  P <- StochMat(matrix(c(0.75, 0.25, 0.5, 0.5), 2, byrow = TRUE))
  x <- MarkovChain(c(1, 0), P)
  expect_identical(plot(P), trans_edges(P))
  expect_identical(plot(x, min_prob = 1), trans_edges(x, min_prob = 1))
  expect_equal(plot(StochMat(matrix(1)))$prob, 1)
  paths <- list(c("1", "2", "2"), c("2", "1"))
  comparison <- plot_fit(x, paths)
  expect_equal(comparison$n, c(2, 2, 1))
  expect_equal(unname(comparison$observed), rbind(c(0.5, 0.5),
    c(0.5, 0.5), c(0, 1)))
  expect_equal(unname(comparison$fitted), rbind(c(0.5, 0.5),
    c(0.625, 0.375), c(0.6875, 0.3125)))

  intervals <- plot_fit(ci_fixture(x, 400L), paths, interval = TRUE, level = 0.9)$interval
  # At step one the two rows of P receive equal weight. Stationary
  # probabilities are 2/3 and 1/3, and the two row blocks are independent.
  variance <- (0.75 * 0.25 / (2 / 3) + 0.5^2 / (1 / 3)) / 4
  expect_equal(unname(intervals$std.error[2L, ]), rep(sqrt(variance / 400), 2L))
  expect_equal(intervals$std.error[1L, ], c("1" = 0, "2" = 0))
  expect_equal(intervals$upper, comparison$fitted + qnorm(0.95) * intervals$std.error)
  expect_equal(intervals$lower, comparison$fitted - qnorm(0.95) * intervals$std.error)
  expect_true(all(is.finite(unlist(intervals))))
  longer <- ci_state_prob(ci_fixture(P, 400L), time = 2L, initial = "1", level = 0.9)
  expect_equal(unname(intervals$std.error[3L, ]), longer$std.error)
})

test_that("higher-order fit plots average over the starting histories still observed", {
  output <- tempfile(fileext = ".pdf")
  grDevices::pdf(output)
  on.exit({
    grDevices::dev.off()
    unlink(output)
  })

  histories <- c("b-a", "a-b", "a-a", "b-b")
  P <- matrix(c(0, 0.8, 0.2, 0,
                0.6, 0, 0, 0.4,
                0, 0.3, 0.7, 0,
                0.3, 0, 0, 0.7), 4, byrow = TRUE,
              dimnames = list(histories, histories))
  chain <- MarkovChain(setNames(c(0, 0, 0, 1), histories), P, order = 2)
  paths <- list(c("a", "b", "a", "b"), c("b", "a", "a"), c("a", "a"))
  plotted <- withVisible(plot_fit(chain, paths))
  comparison <- plotted$value
  expect_false(plotted$visible)
  expect_equal(comparison$time, 0:2)
  expect_equal(comparison$n, c(3, 2, 1))
  expect_identical(colnames(comparison$observed), c("b", "a"))
  expect_identical(dimnames(comparison$fitted), dimnames(comparison$observed))
  expect_equal(unname(comparison$observed),
               rbind(c(1 / 3, 2 / 3), c(0, 1), c(1, 0)))
  expect_equal(unname(comparison$fitted),
               rbind(c(1 / 3, 2 / 3), c(0.6, 0.4), c(0.76, 0.24)))
  expect_equal(plot_fit(chain$P, paths), comparison)

  result <- plot_fit(ci_fixture(chain, 200L), paths, interval = TRUE)
  starts <- setNames(c(0.5, 0.5, 0, 0), histories)
  expected <- ci_state_prob(ci_fixture(chain, 200L), time = 1L, initial = starts)
  expect_equal(unname(result$interval$std.error[2L, ]), expected$std.error)
  expect_identical(dimnames(result$interval$lower), dimnames(result$fitted))
})

test_that("higher-order fit plots validate starts and allow later unseen histories", {
  output <- tempfile(fileext = ".pdf")
  grDevices::pdf(output)
  on.exit({
    grDevices::dev.off()
    unlink(output)
  })

  histories <- c("c-a-a", "a-a-b", "a-b-b", "b-b-b")
  P <- diag(4)[c(2L, 3L, 4L, 4L), ]
  dimnames(P) <- list(histories, histories)
  chain <- MarkovChain(setNames(c(1, 0, 0, 0), histories), P, order = 3)
  comparison <- plot_fit(chain, c("c", "a", "a", "c"))
  expect_equal(comparison$time, 0:1)
  expect_equal(comparison$observed[, "c"], c("0" = 0, "1" = 1))
  expect_equal(comparison$fitted[, "c"], c("0" = 0, "1" = 0))
  expect_equal(comparison$fitted[, "b"], c("0" = 0, "1" = 1))
  expect_null(comparison$predictive)
  expect_equal(plot_fit(chain, c("c", "a", "a"))$time, 0L)
  expect_error(plot_fit(chain, list(c("c", "a", "a"), "b")), "Too short: 2")
  expect_error(plot_fit(chain, c("a", "a", "c")), "Starting histories absent.*a-a-c")
  expect_error(plot_fit(ci_fixture(chain, 100L), c("c", "a", "a", "c"), interval = TRUE),
               "The Markov Chain must be irreducible.", fixed = TRUE)
  result <- plot_fit(ci_fixture(chain, 100L), c("c", "a", "a"), interval = TRUE)
  expect_identical(result$interval$upper, result$fitted)
  expect_identical(result$interval$lower, result$fitted)
})

test_that("plot interval diagnostics identify invalid inference inputs", {
  path <- c("a", "a", "b", "b", "a")
  x <- fit(path)
  expect_error(plot_fit(MarkovChain(x$a, x$P), path, interval = TRUE),
               "Confidence intervals require a FittedMarkovChain returned by fit().", fixed = TRUE)
  expect_error(plot_fit(x, path, interval = TRUE, level = 1),
               "`level` must be a single finite number strictly between 0 and 1.",
               fixed = TRUE)
  constraints <- rbind(a = c(a = NA, b = "p"), b = c(a = "p", b = NA))
  restricted <- fit(path, constraints = constraints)
  expect_error(plot_fit(restricted, path, interval = TRUE),
               "The existing asymptotic covariance methods require an unrestricted fit.",
               fixed = TRUE)
})
test_that("transition graph requires a scalar label flag", {
  expect_error(plot(StochMat(diag(2)), labels = NA), "labels.*TRUE or FALSE")
})

test_that("plot_predict returns only future steps on the original index", {
  output <- tempfile(fileext = ".pdf")
  grDevices::pdf(output)
  on.exit({
    grDevices::dev.off()
    unlink(output)
  })

  states <- c("a", "b")
  P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE,
                       dimnames = list(states, states)))
  training <- path(c(rep(c("a", "b"), 25), "b"), step = 0:50)
  model <- new_fitted_markov_chain(MarkovChain(c(a = 1, b = 0), P), training, 50L)
  result <- withVisible(plot_predict(model, n = 2L))
  expect_false(result$visible)
  forecast <- result$value
  expect_equal(forecast$step, rep(51:52, each = 2))
  expect_equal(forecast$estimate, c(0.3, 0.7, 0.45, 0.55))
  expect_equal(forecast$std.error[1:2], rep(sqrt(0.3 * 0.7 / 0.4 / 50), 2))
  expect_equal(plot_predict(model, n = 1L)$step, c(51, 51))
  expect_error(plot_predict(model, n = 0L), "positive integer")
  expect_error(plot_predict(P, n = 2L), "fitted chain")
  expect_error(plot_fit(model, predictive = TRUE), "plot_predict")
})

test_that("plot_predict selects retained paths and uses the final model history", {
  output <- tempfile(fileext = ".pdf")
  grDevices::pdf(output)
  on.exit({
    grDevices::dev.off()
    unlink(output)
  })

  first <- path(rep(c("a", "a", "b", "b"), 4), step = 5:20)
  second <- path(rep(c("b", "b", "a", "a"), 4), step = 31:46)
  model <- fit(list(first = first, second = second), order = 2L)
  expect_error(plot_predict(model, 1L), "Select a retained trajectory")
  expect_error(plot_predict(model, 1L, path = "unknown"), "retained trajectory")
  result <- plot_predict(model, 2L, path = "second")
  expect_identical(result, plot_predict(model, 2L, path = 2L))
  expect_equal(result$step, rep(47:48, each = 2))
  expected <- predict(model, second, time = 1:2, interval = TRUE)
  expect_identical(result[names(expected)], expected)

  matrix_fit <- fit(rbind(first = c("a", "a", "b"), second = c("b", "a", "b")))
  expect_equal(plot_predict(matrix_fit, 1L, path = "first")$step, c(4, 4))
})

test_that("plot_predict starts at the last known step after missing observations", {
  output <- tempfile(fileext = ".pdf")
  grDevices::pdf(output)
  on.exit({
    grDevices::dev.off()
    unlink(output)
  })

  training <- as.path(c("a", NA, "b", "a", NA), step = 10:14)
  model <- fit(training)
  result <- plot_predict(model, 2L, vcov = numeric(4))
  expect_equal(result$step, rep(14:15, each = 2))
})
