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

  intervals <- plot_fit(x, paths, n = 400L, level = 0.9)$interval
  # At step one the two rows of P receive equal weight. Stationary
  # probabilities are 2/3 and 1/3, and the two row blocks are independent.
  variance <- (0.75 * 0.25 / (2 / 3) + 0.5^2 / (1 / 3)) / 4
  expect_equal(unname(intervals$std.error[2L, ]), rep(sqrt(variance / 400), 2L))
  expect_equal(intervals$std.error[1L, ], c("1" = 0, "2" = 0))
  expect_equal(intervals$upper, comparison$fitted + qnorm(0.95) * intervals$std.error)
  expect_equal(intervals$lower, comparison$fitted - qnorm(0.95) * intervals$std.error)
  expect_true(all(is.finite(unlist(intervals))))
  longer <- ci_state_prob(P, time = 2L, n = 400L, initial = "1", level = 0.9)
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

  result <- plot_fit(chain, paths, n = 200L)
  starts <- setNames(c(0.5, 0.5, 0, 0), histories)
  expected <- ci_state_prob(chain, time = 1L, n = 200L, initial = starts)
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
  expect_identical(comparison$predictive$lower, comparison$fitted)
  expect_identical(comparison$predictive$upper, comparison$fitted)
  expect_equal(plot_fit(chain, c("c", "a", "a"))$time, 0L)
  expect_error(plot_fit(chain, list(c("c", "a", "a"), "b")), "Too short: 2")
  expect_error(plot_fit(chain, c("a", "a", "c")), "Starting histories absent.*a-a-c")
  expect_error(plot_fit(chain, c("c", "a", "a", "c"), n = 100L),
               "The Markov Chain must be irreducible.", fixed = TRUE)
  result <- plot_fit(chain, c("c", "a", "a"), n = 100L)
  expect_identical(result$interval$upper, result$fitted)
  expect_identical(result$interval$lower, result$fitted)
})

test_that("plot interval diagnostics identify invalid inference inputs", {
  path <- c("a", "a", "b", "b", "a")
  x <- fit(path)
  expect_error(plot_fit(x, path, n = Inf),
               "`n` must be a single finite positive integer.", fixed = TRUE)
  expect_error(plot_fit(x, path, n = 100, level = 1),
               "`level` must be a single finite number strictly between 0 and 1.",
               fixed = TRUE)
  constraints <- rbind(a = c(a = NA, b = "p"), b = c(a = "p", b = NA))
  restricted <- fit(path, constraints = constraints)
  expect_error(plot_fit(restricted, path, n = 100),
               "The existing asymptotic covariance methods require an unrestricted fit.",
               fixed = TRUE)
})
test_that("transition graph requires a scalar label flag", {
  expect_error(plot(StochMat(diag(2)), labels = NA), "labels.*TRUE or FALSE")
})

test_that("default predictive limits use the active independent paths", {
  output <- tempfile(fileext = ".pdf")
  grDevices::pdf(output)
  on.exit({
    grDevices::dev.off()
    unlink(output)
  })

  labels <- c("a", "b")
  P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE,
                       dimnames = list(labels, labels)))
  paths <- list(c("a", "b", "a"), c("a", "a"), c("b", "b", "b"))
  level <- 0.7
  fit <- plot_fit(P, paths, level = level)
  expect_null(fit$interval)
  expect_identical(dimnames(fit$predictive$lower), dimnames(fit$fitted))
  expect_equal(fit$predictive$lower[1L, ], fit$observed[1L, ])
  expect_equal(fit$predictive$upper[1L, ], fit$observed[1L, ])
  expect_identical(fit$n, c(3L, 3L, 2L))

  # Enumerate every state assignment independently at steps one and two.
  alpha <- (1 - level) / 2
  for (t in 1:2) {
    starting <- if (t == 1L) c("a", "a", "b") else c("a", "b")
    powers <- if (t == 1L) P else P %*% P
    for (state in labels) {
      p <- powers[starting, state]
      outcomes <- as.matrix(expand.grid(rep(list(0:1), length(p))))
      weight <- apply(outcomes, 1L, function(z) prod(ifelse(z == 1L, p, 1 - p)))
      counts <- rowSums(outcomes)
      possible <- 0:length(p)
      cdf <- vapply(possible, function(k) sum(weight[counts <= k]), numeric(1))
      expected <- vapply(c(alpha, 1 - alpha), function(q) possible[which(cdf >= q)[1L]],
                         numeric(1)) / length(p)
      expect_equal(fit$predictive$lower[t + 1L, state], expected[1L])
      expect_equal(fit$predictive$upper[t + 1L, state], expected[2L])
    }
  }

  both <- plot_fit(P, paths, n = 100L, level = level)
  expect_identical(both$predictive, fit$predictive)
  expect_identical(dim(both$interval$upper), dim(fit$fitted))
  disabled <- plot_fit(P, paths, predictive = FALSE)
  expect_null(disabled$predictive)
  expect_identical(disabled$fitted, fit$fitted)
  expect_error(plot_fit(P, paths, predictive = NA), "predictive.*TRUE or FALSE")
  expect_error(plot_fit(P, paths, level = 1), "level")
})

test_that("predictive quantiles cover deterministic, binomial and large pooled cases", {
  alpha <- 0.025
  expect_identical(occupancy_predictive_limits(c(1, 0), c(3L, 1L), alpha), rep(0.75, 2))
  expect_equal(occupancy_predictive_limits(c(1, 0.25), c(3L, 10L), alpha),
               (3 + qbinom(c(alpha, 1 - alpha), 10L, 0.25)) / 13)

  # Two independent groups with equal success probabilities pool to a binomial.
  expected <- qbinom(c(alpha, 1 - alpha), 180L, 0.25) / 180
  expect_equal(occupancy_predictive_limits(c(0.25, 0.25), c(100L, 80L), alpha),
               expected)
  alpha <- 1e-10
  expect_equal(occupancy_predictive_limits(c(0.25, 0.25), c(100L, 80L), alpha),
               qbinom(c(alpha, 1 - alpha), 180L, 0.25) / 180)
})
