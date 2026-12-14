test_that("the missing-data estimate maximizes the observed likelihood", {
  x <- c("a", "a", NA, "b", "b", "a", "b")
  expect_message(model <- fit(x), "Missing observations detected.", fixed = TRUE)
  # p and q are the probabilities of a -> b and b -> a.
  reference <- function(par) {
    p <- par[1L]
    q <- par[2L]
    log1p(-p) + log(p * (2 - p - q)) + log1p(-q) + log(q) + log(p)
  }
  gradient <- function(par) {
    p <- par[1L]
    q <- par[2L]
    gap <- 1 / (2 - p - q)
    c(2 / p - 1 / (1 - p) - gap, 1 / q - 1 / (1 - q) - gap)
  }
  optimum <- stats::optim(c(0.5, 0.5), reference, gradient, method = "L-BFGS-B",
                          lower = 1e-8, upper = 1 - 1e-8,
                          control = list(fnscale = -1, factr = 1))
  expect_equal(c(model$P[1, 2], model$P[2, 1]), optimum$par, tolerance = 1e-6)
  expect_equal(as.numeric(logLik(model, paths = x)), optimum$value, tolerance = 1e-9)
  expect_equal(attr(logLik(model, paths = x), "nobs"), 5)
  expect_equal(AIC(model, paths = x), 4 - 2 * optimum$value)
  expect_equal(BIC(model, paths = x), 2 * log(5) - 2 * optimum$value)
  expect_error(ci_p(model), "complete-data covariance", fixed = TRUE)
})

test_that("omitted steps and missing observations preserve the same gap", {
  x <- c(1L, 1L, NA_integer_, 2L, 2L, 1L, 2L)
  indexed <- path(x[-3L], step = c(-2L, -1L, 1:4))
  model <- suppressMessages(fit(x))
  expect_message(indexed_model <- fit(indexed), "Missing observations detected.", fixed = TRUE)
  expect_equal(chain_parameters(indexed_model), chain_parameters(model))
  for (input in list(as.path(x), stats::ts(x, frequency = 4),
                     matrix(x, nrow = 1L), paths(indexed))) {
    alternative <- suppressMessages(fit(input))
    expect_equal(chain_parameters(alternative), chain_parameters(model))
    expect_identical(alternative$data, input)
    expect_equal(nobs(alternative), 5L)
  }
  expect_equal(logLik(model, paths = indexed), logLik(model, paths = x))

  y <- c(1L, 1L, 2L, 2L, 1L, 2L)
  expect_no_message(complete <- fit(y))
  expect_null(attr(complete$P, "missing_fit", exact = TRUE))
  expect_no_message(fit(y, order = 2L))
})

test_that("independent paths, missing ends and scoring windows are handled", {
  first <- c(NA, "a", "a", NA, "b", NA)
  second <- c(NA, "b", "b", "a", "b", NA)
  x <- list(first = first, second = second, absent = NA, singleton = "a")
  model <- suppressMessages(fit(x, states = c("b", "a")))
  P <- model$P
  Q <- P %*% P
  first_score <- log(P["a", "a"]) + log(Q["a", "b"])
  second_score <- log(P["b", "b"]) + log(P["b", "a"]) + log(P["a", "b"])
  expect_equal(as.numeric(model$a), c(1 / 3, 2 / 3))
  expect_equal(logLik(model, x, by_path = TRUE),
               c(first = first_score, second = second_score, absent = 0, singleton = 0))
  expect_equal(logLik(model, x, start = 5, by_path = TRUE),
               c(first = log(Q["a", "b"]), second = log(P["a", "b"]),
                 absent = 0, singleton = 0))
  expect_equal(logLik(model, x, start = 7, by_path = TRUE),
               c(first = 0, second = 0, absent = 0, singleton = 0))
  expect_equal(logLik(model, list(absent = NA), by_path = TRUE), c(absent = 0))
  expect_equal(attr(logLik(model, x), "nobs"), 5)
  trimmed <- list(first[2:5], second[2:5])
  expect_equal(suppressMessages(fit(trimmed, states = c("b", "a")))$P, P)
})

test_that("the missing-data fit checks assumptions and ambiguous estimates", {
  expect_error(fit(c(NA_real_, NaN)), "cannot contain NaN", fixed = TRUE)
  expect_error(fit(list(c(1, NA, Inf))), "cannot contain NaN", fixed = TRUE)
  expect_error(fit(c("a", NA, "")), "non-empty", fixed = TRUE)
  expect_error(fit(c("a", NA, "b"), states = "a"), "every observed state")
  expect_error(fit(c("a", NA, "b"), order = 2), "requires order = 1")
  restriction <- matrix(NA_character_, 2, 2, dimnames = list(c("a", "b"), c("a", "b")))
  expect_error(fit(c("a", NA, "b"), constraints = restriction),
               "no constraints", fixed = TRUE)
  expect_error(suppressMessages(fit(list("a", c(NA, "b")))), "same path", fixed = TRUE)
  expect_error(suppressMessages(fit(c(NA, NA))), "same path", fixed = TRUE)
  expect_error(fit(path("a", "b", step = c(-(2^52), 2^52))),
               "too large", fixed = TRUE)
  expect_warning(suppressMessages(fit(list(c("a", NA, "a"), c("b", NA, "b")))),
                 "effectively the same", fixed = TRUE)

  single <- suppressMessages(fit(c("a", NA, "a")))
  expect_equal(single$P[1L, 1L], 1)
  expect_equal(as.numeric(logLik(single, paths = c("a", NA, "a"))), 0)
})

test_that("matrix power derivatives agree with finite differences", {
  P <- matrix(c(0.7, 0.25, 0.3, 0.75), 2)
  W <- matrix(c(2, 3, -1, 4), 2)
  for (gap in c(1, 2, 3, 8, 17)) {
    score <- function(Q) {
      list(objective = sum(Q * W), gradient = W)
    }
    reference <- function(M) {
      M <- M / rowSums(M)
      Q <- diag(2)
      for (i in seq_len(gap)) Q <- Q %*% M
      sum(Q * W)
    }
    analytical <- differentiate_transition_power(P, gap, score)
    numeric_gradient <- vapply(seq_along(P), function(i) {
      delta <- matrix(0, 2, 2)
      delta[i] <- 1e-6
      (reference(P + delta) - reference(P - delta)) / (2e-6)
    }, numeric(1))
    expect_equal(analytical$objective, reference(P))
    expect_equal(as.vector(analytical$gradient), numeric_gradient, tolerance = 1e-7)
  }
})


test_that("very long observation gaps preserve stochastic probabilities", {
  x <- c("a", "a", "b", "b", "a", "b")
  with_gap <- function(gap) path(x, step = c(1, 2, gap + (2:5)))
  shorter <- suppressMessages(fit(with_gap(100L)))
  longer <- suppressMessages(fit(with_gap(2^51)))
  expect_equal(longer$P, shorter$P, tolerance = 1e-7)
  expect_equal(logLik(longer, with_gap(2^51)), logLik(shorter, with_gap(100L)))
})

test_that("a feasible and stationary optimizer result is required", {
  x <- c("a", "a", NA, "b", "b", "a", "b")
  result <- list(solution = rep(0, 4))
  testthat::local_mocked_bindings(nloptr = function(...) result, .package = "nloptr")
  expect_error(suppressMessages(fit(x)), "optimizer did not converge", fixed = TRUE)

  result <- list(solution = rep(0.5, 4))
  expect_error(suppressMessages(fit(x)), "optimizer did not converge", fixed = TRUE)
})
