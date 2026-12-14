test_that("stationary intervals match the two-state delta formula", {
  p <- 0.2
  q <- 0.3
  P <- StochMat(rbind(a = c(a = 1 - p, b = p), b = c(a = q, b = 1 - q)))
  stationary <- c(q, p) / (p + q)
  variance <- (q^2 * p * (1 - p) / stationary[1L] +
               p^2 * q * (1 - q) / stationary[2L]) / (p + q)^4
  n <- 500L
  result <- ci_stat(ci_fixture(P, n), level = 0.9)
  expect_true(all(is.finite(as.matrix(result[c("estimate", "std.error", "lower", "upper")]))))
  expect_identical(result$state, c("a", "b"))
  expect_equal(result$estimate, stationary)
  expect_equal(result$std.error, rep(sqrt(variance / n), 2))
  expect_equal(result$lower, stationary - stats::qnorm(0.95) * sqrt(variance / n))
  expect_equal(result$upper, stationary + stats::qnorm(0.95) * sqrt(variance / n))
  expect_equal(ci_stat(ci_fixture(StochMat(matrix(1)), n))$std.error, 0)
  expect_error(ci_stat(ci_fixture(StochMat(diag(2)), n)), "irreducible")
  expect_error(ci_stat(P), "require a FittedMarkovChain")
})

test_that("forecast intervals use the full transition covariance", {
  P <- StochMat(rbind(a = c(a = 0.5, b = 0.2, c = 0.3),
                      b = c(a = 0.1, b = 0.7, c = 0.2),
                      c = c(a = 0.1, b = 0.4, c = 0.5)))
  initial <- c(a = 0.2, b = 0.3, c = 0.5)
  time <- c(5, 0, 1, 5, 3)
  n <- 200
  result <- ci_state_prob(ci_fixture(P, n), time, initial = rev(initial), level = 0.9)
  expect_true(all(is.finite(as.matrix(result[c("estimate", "std.error", "lower", "upper")]))))
  reference <- kronecker(matrix(initial, nrow = 1L), diag(3))
  expected <- unlist(lapply(time, function(k) {
    if (k == 0) return(numeric(3))
    diag(reference %*% vcov_p(P, k) %*% t(reference))
  }))
  expect_equal(result$time, rep(time, each = 3))
  expect_identical(result$state, rep(rownames(P), length(time)))
  expect_equal(result$estimate, as.vector(t(state_prob(P, time, initial))))
  expect_equal(result$std.error, sqrt(expected / n))
  expect_equal(result$upper, result$estimate + stats::qnorm(0.95) * sqrt(expected / n))

  candidate <- ci_state_prob(ci_fixture(P, n), 1L, initial = "b")
  one_step <- subset(ci_p(ci_fixture(P, n)), from == "b")
  expect_equal(candidate$std.error, one_step$std.error)
})

test_that("higher-order forecast intervals aggregate histories and support path lists", {
  histories <- c("a-a", "a-b", "b-a", "b-b")
  P <- rbind(c(0.7, 0.3, 0, 0), c(0, 0, 0.6, 0.4),
             c(0.2, 0.8, 0, 0), c(0, 0, 0.3, 0.7))
  dimnames(P) <- list(histories, histories)
  model <- MarkovChain(setNames(c(1, 0, 0, 0), histories), P, order = 2L)
  times <- c(2, 0, 5)
  n <- 250L
  newdata <- list(first = c("b", "a", "b"), second = c("b", "a"))
  result <- predict(ci_fixture(model, n), newdata, time = times, interval = TRUE, level = 0.85)
  expect_identical(names(result), names(newdata))
  starts <- list("a-b", "b-a")
  for (i in seq_along(starts)) {
    expect_equal(result[[i]], ci_state_prob(ci_fixture(model, n), times, level = 0.85,
                                            initial = starts[[i]]))
  }
  weights <- outer(c("a", "b"), c("a", "b", "a", "b"), "==") * 1
  reference <- kronecker(matrix(c(0, 1, 0, 0), nrow = 1L), weights)
  expected <- diag(reference %*% vcov_p(model, 5L) %*% t(reference))
  expect_equal(subset(result$first, time == 5)$std.error, sqrt(expected / n))
  history <- ci_state_prob(ci_fixture(model, n), 0L, initial = "a-b", type = "history")
  expect_identical(history$state, histories)
  expect_equal(history$estimate, c(0, 1, 0, 0))
  expect_equal(history$std.error, rep(0, 4))
  expect_true(is.matrix(predict(model, newdata[[1L]], time = times)))
})

test_that("forecast intervals handle long horizons, rare transitions and deterministic starts", {
  P <- StochMat(rbind(a = c(a = 0.8, b = 0.2), b = c(a = 0.3, b = 0.7)))
  long <- ci_state_prob(ci_fixture(P, 1200), 10^8, initial = "a")
  stationary <- ci_stat(ci_fixture(P, 1200))
  expect_equal(long$estimate, stationary$estimate, tolerance = 1e-12)
  expect_equal(long$std.error, stationary$std.error, tolerance = 1e-12)

  tiny <- 1e-18
  rare <- StochMat(rbind(a = c(a = 1 - tiny, b = tiny), b = c(a = tiny, b = 1 - tiny)))
  interval <- ci_state_prob(ci_fixture(rare, 1), time = 1, initial = "a")
  expect_equal(interval$std.error / sqrt(2 * tiny), c(1, 1), tolerance = 1e-14)

  reducible <- StochMat(diag(2))
  expect_equal(ci_state_prob(ci_fixture(reducible, 10), time = 0, initial = "1")$std.error, c(0, 0))
  expect_error(ci_state_prob(ci_fixture(reducible, 10), time = 1), "irreducible")
  expect_error(ci_state_prob(ci_fixture(P, 10), time = 1, initial = "missing"), "valid state names")
  expect_error(ci_state_prob(ci_fixture(P, 10), time = -1), "time")
  expect_error(ci_state_prob(ci_fixture(P, 10), time = 1, level = 1), "level.*between 0 and 1")
  constraints <- rbind(a = c(a = NA, b = "p"), b = c(a = "p", b = NA))
  model <- fit(c("a", "a", "b", "b", "a"), constraints = constraints)
  expect_error(ci_stat(model), "unrestricted fit")
  expect_error(predict(model, "a", interval = TRUE), "unrestricted fit")
})
#' @srrstats {TS3.0} A persistent two-state chain has widening forecast
#'   intervals over its first three horizons.
#' @srrstats {TS3.1} A faster-mixing two-state chain provides a contrasting
#'   example with narrowing intervals over the same horizons.
#' @srrstats {G5.7} At a fixed transition matrix and starting state, four
#'   times as many transitions halve forecast interval widths.
test_that("forecast interval widths depend on the chain and sample size", {
  forecast_width <- function(p, q, n) {
    P <- StochMat(rbind(a = c(a = 1 - p, b = p), b = c(a = q, b = 1 - q)))
    result <- ci_state_prob(ci_fixture(P, n), time = 1:3, initial = "a")
    with(result, (upper - lower)[state == "a"])
  }

  increasing <- forecast_width(0.1, 0.1, 1000L)
  decreasing <- forecast_width(0.5, 0.2, 1000L)
  expect_true(all(diff(increasing) > 0))
  expect_true(all(diff(decreasing) < 0))
  expect_equal(forecast_width(0.1, 0.1, 4000L), increasing / 2)
})

#' @srrstats {G5.9a} A near-machine-precision perturbation of a two-state
#'   transition matrix leaves forecast estimates and standard errors stable.
test_that("forecast intervals are stable under tiny stochastic perturbations", {
  P <- rbind(a = c(a = 0.8, b = 0.2), b = c(a = 0.3, b = 0.7))
  perturbation <- 4 * .Machine$double.eps
  perturbed <- P
  perturbed["a", ] <- P["a", ] + c(-perturbation, perturbation)

  baseline <- ci_state_prob(ci_fixture(StochMat(P), 1000L), time = c(1L, 3L, 80L), initial = "a")
  result <- ci_state_prob(ci_fixture(StochMat(perturbed), 1000L), time = c(1L, 3L, 80L), initial = "a")
  columns <- c("estimate", "std.error", "lower", "upper")
  expect_lt(max(abs(as.matrix(result[columns] - baseline[columns]))), 1e-13)
})

test_that("forecast intervals validate higher-order starting observations", {
  states <- c("a-b", "b-a")
  P <- matrix(c(0, 1, 1, 0), 2L, dimnames = list(states, states))
  model <- MarkovChain(setNames(c(1, 0), states), P, order = 2L)
  expect_error(predict(model, list(matrix(c("a", "b"), 1))), "atomic vector")
  expect_error(ci_state_prob(ci_fixture(model, 20), 1L, initial = 1), "one probability per history")
  expect_error(predict(model, c(NA_character_, "a")), "nonmissing, nonempty")
  result <- predict(ci_fixture(model, 20), c("a", "b"), time = 0:2, interval = TRUE)
  expect_equal(result$estimate, c(0, 1, 1, 0, 0, 1))
  expect_equal(result$std.error, rep(0, 6L))
  expect_equal(ci_state_prob(ci_fixture(model, 20), 0:2), result)
  expect_error(ci_state_prob(ci_fixture(StochMat(diag(2)), 20), 1L, initial = 1),
               "one probability per state")
})
