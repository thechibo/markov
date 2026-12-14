make_stoch_mat <- function(values, states) {
  StochMat(matrix(
    values,
    nrow = length(states),
    byrow = TRUE,
    dimnames = list(states, states)
  ))
}

expect_stationary <- function(pi, P) {
  expect_s3_class(pi, "StochVec")
  expect_equal(sum(pi), 1, tolerance = 1e-10)
  expect_true(all(pi >= -1e-10))
  expect_equal(as.numeric(pi %*% P), as.numeric(pi), tolerance = 1e-10)
}

test_that("stat() computes the unique stationary distribution", {
  P <- make_stoch_mat(c(0.8, 0.2, 0.3, 0.7), c("A", "B"))
  observed <- stat(P)
  expect_stationary(observed, P)
  expect_equal(as.numeric(observed), c(0.6, 0.4), tolerance = 1e-12)
  expect_identical(names(observed), c("A", "B"))
})

test_that("stat() rejects negative transitions in a corrupted StochMat", {
  P <- StochMat(diag(2))
  P[1, 2] <- -0.1
  expect_error(stat(P), "must be >= 0")
})

test_that("stat() uses the cleaned transition matrix", {
  P <- make_stoch_mat(c(0, 1, 1, 0), c("A", "B"))
  P[1, ] <- c(-1e-17, 1 + 5e-13)
  observed <- stat(P)
  expect_equal(as.numeric(observed), c(0.5, 0.5), tolerance = 1e-15)
  expect_identical(names(observed), c("A", "B"))
})

test_that("stat() handles small transition rates without losing accuracy", {
  for (rate in c(1e-6, 1e-8, 1e-12, 1e-18)) {
    P <- make_stoch_mat(c(1 - rate, rate, 2 * rate, 1 - 2 * rate),
                        c("A", "B"))
    observed <- stat(P)
    expect_stationary(observed, P)
    expect_equal(as.numeric(observed), c(2 / 3, 1 / 3), tolerance = 1e-12)

    # A directed cycle with unequal rates has masses proportional to 1 / rate.
    P <- make_stoch_mat(c(1 - rate, rate, 0,
                         0, 1 - 2 * rate, 2 * rate,
                         3 * rate, 0, 1 - 3 * rate), c("A", "B", "C"))
    observed <- stat(P)
    expect_stationary(observed, P)
    expect_equal(as.numeric(observed), c(6, 3, 2) / 11, tolerance = 1e-12)
  }
})

test_that("stat() retains rare stationary probabilities in either state order", {
  for (rate in c(1e-18, .Machine$double.xmin / 8)) {
    P <- make_stoch_mat(c(0.5, 0.5, rate, 1 - rate), c("rare", "common"))
    expected <- rate / (0.5 + rate)

    for (states in list(c("rare", "common"), c("common", "rare"))) {
      reordered <- StochMat(P[states, states])
      observed <- stat(reordered)
      expect_identical(names(observed), states)
      expect_equal(observed[["rare"]] / expected, 1, tolerance = 1e-14)
    }
  }
})

test_that("vcov_p() stays finite for a representable rare stationary state", {
  P <- make_stoch_mat(c(0.5, 0.5, 1e-18, 1), c("rare", "common"))
  expect_true(all(is.finite(vcov_p(P))))
})

test_that("GTH recovers rare masses lost by intermediate underflow", {
  for (p in c(1e-160, 1e-200)) {
    P <- make_stoch_mat(c(1 - p, p, 0,
                         1 - p, 0, p,
                         0, p, 1 - p), c("A", "B", "C"))
    expected <- p / (1 + p)
    for (states in list(c("A", "B", "C"), c("C", "A", "B"))) {
      reordered <- StochMat(P[states, states])
      observed <- stat(reordered)
      expect_identical(names(observed), states)
      expect_equal(as.numeric(observed[c("B", "C")]) / expected, c(1, 1),
                   tolerance = 1e-12)
      expect_equal(as.numeric(stat_on_class(reordered, rev(states))[c("B", "C")]) /
                     expected, c(1, 1), tolerance = 1e-12)
    }
    expect_true(all(is.finite(vcov_p(P))))
    expect_equal(unname(rec_mean(P)[c("B", "C")]) * expected, c(1, 1),
                 tolerance = 1e-12)
  }
})

test_that("GTH returns zero for a stationary mass below the double range", {
  p <- 1e-200
  P <- make_stoch_mat(c(1 - p, p, 0, 1 - p, 0, p, 0, 1, 0), c("A", "B", "C"))
  observed <- stat(P)
  expect_equal(observed[["B"]] / (p / (1 + p^2)), 1, tolerance = 1e-12)
  expect_identical(observed[["C"]], 0)
})

test_that("covariance functions handle small transition rates", {
  a <- 1e-8
  b <- 2e-8
  P <- make_stoch_mat(c(1 - a, a, b, 1 - b), c("A", "B"))
  pi <- c(b, a) / (a + b)
  variance <- (b / (a + b)^2)^2 * a * (1 - a) / pi[1] +
    (a / (a + b)^2)^2 * b * (1 - b) / pi[2]
  expect_true(all(is.finite(vcov_p(P))))
  expect_true(all(is.finite(vcov_p(P, 2))))
  expect_equal(vcov_stat(P) / variance, matrix(c(1, -1, -1, 1), 2),
               tolerance = 1e-7)
})

test_that("stationary covariance and availability retain nearly absorbing transitions", {
  for (p in c(1e-12, 1e-16, 1e-18)) {
    P <- make_stoch_mat(c(1 - p, p, p, 1 - p), c("A", "B"))
    x <- MarkovChain(c(A = 1, B = 0), P)
    variance <- (1 - p) / (4 * p)
    expect_equal(vcov_stat(P) / variance, matrix(c(1, -1, -1, 1), 2),
                 tolerance = 1e-12)
    expect_equal(vcov_savail(x, "A") / variance, 1, tolerance = 1e-12)
    ci <- ci_savail(ci_fixture(x, 100), "A")
    expect_equal(ci$std.error / sqrt(variance / 100), 1, tolerance = 1e-12)
  }
})

test_that("stationary covariance handles fast cycles separated by rare exits", {
  p <- 1e-18
  q <- 2 * p
  P <- make_stoch_mat(c(0, 1, 0, 0, 1 - p, 0, p, 0,
                        0, 0, 0, 1, q, 0, 1 - q, 0), c("A", "B", "C", "D"))
  pi <- rep(c(q, p) / (2 * (p + q)), each = 2)
  variance <- (q / (2 * (p + q)^2))^2 * p * (1 - p) / pi[2] +
    (p / (2 * (p + q)^2))^2 * q * (1 - q) / pi[4]
  contrast <- c(1, 1, -1, -1)
  for (order in list(1:4, c(3, 2, 4, 1))) {
    observed <- vcov_stat(StochMat(P[order, order])) / variance
    expect_equal(observed, tcrossprod(contrast[order]), tolerance = 1e-12)
  }
})

test_that("stationary availability retains the covariance of nearly closed groups", {
  p <- 1e-18
  q <- 2 * p
  left <- c(0.13, 0.29, 0.58)
  right <- c(0.21, 0.33, 0.46)
  P <- rbind(matrix(c((1 - p) * left, p * right), 3, 6, byrow = TRUE),
             matrix(c(q * left, (1 - q) * right), 3, 6, byrow = TRUE))
  x <- MarkovChain(c(1, rep(0, 5)), P)
  # The two groups have transition probabilities p and q under aggregation.
  pi <- c(q, p) / (p + q)
  variance <- (q / (p + q)^2)^2 * p * (1 - p) / pi[1] +
    (p / (p + q)^2)^2 * q * (1 - q) / pi[2]
  expect_equal(vcov_savail(x, 1:3) / variance, 1, tolerance = 1e-12)
  expect_equal(vcov_savail(x, 4:6) / variance, 1, tolerance = 1e-12)
})

test_that("stat() returns a unique distribution for a periodic chain", {
  P <- make_stoch_mat(c(0, 1, 1, 0), c("A", "B"))
  observed <- stat(P)
  expect_stationary(observed, P)
  expect_equal(as.numeric(observed), c(0.5, 0.5), tolerance = 1e-12)
})

test_that("stat() assigns zero probability to transient states", {
  P <- make_stoch_mat(c(0, 1, 0, 0, 0, 1, 0, 1, 0), c("transient", "A", "B"))
  observed <- stat(P)
  expect_stationary(observed, P)
  expect_equal(as.numeric(observed), c(0, 0.5, 0.5), tolerance = 1e-12)
  expect_identical(names(observed), c("transient", "A", "B"))
})

test_that("stat() dispatches correctly for MarkovChain objects", {
  P <- make_stoch_mat(c(0.8, 0.2, 0.3, 0.7), c("A", "B"))
  chain <- MarkovChain(a = c("A" = 1, "B" = 0), P = P)
  expect_equal(stat(chain), stat(P), tolerance = 1e-12)
})

test_that("stat() rejects malformed MarkovChain objects", {
  P <- make_stoch_mat(c(0.8, 0.2, 0.3, 0.7), c("A", "B"))
  chain <- MarkovChain(a = c("A" = 1, "B" = 0), P = P)
  missing_initial <- chain
  missing_initial$a <- NULL
  expect_error(stat(missing_initial), "exactly two elements")

  chain$a[1L] <- 2
  expect_error(stat(chain), "must be a valid StochVec")
})

test_that("the stationary distribution does not depend on the initial law", {
  P <- make_stoch_mat(c(0.8, 0.2, 0.3, 0.7), c("A", "B"))
  first <- MarkovChain(a = c("A" = 1, "B" = 0), P = P)
  second <- MarkovChain(a = c("A" = 0, "B" = 1), P = P)
  expect_equal(stat(first), stat(second), tolerance = 1e-12)
})

test_that("stat() returns one extremal distribution per closed class", {
  P <- make_stoch_mat(c(1, 0, 0, 0, 1, 0, 0.4, 0.6, 0), c("A", "B", "transient"))
  observed <- stat(P)
  expect_type(observed, "list")
  expect_length(observed, 2)
  expect_true(all(vapply(observed, inherits, logical(1), what = "StochVec")))

  for (pi in observed) {
    expect_stationary(pi, P)
    expect_equal(as.numeric(pi["transient"]), 0, tolerance = 1e-12)
  }

  supports <- vapply(observed,
                     function(pi) { names(pi)[which.max(pi)] },
                     character(1))
  expect_setequal(supports, c("A", "B"))

  pi_A <- observed[[which(supports == "A")]]
  pi_B <- observed[[which(supports == "B")]]

  expect_equal(as.numeric(pi_A), c(1, 0, 0), tolerance = 1e-12)
  expect_equal(as.numeric(pi_B), c(0, 1, 0), tolerance = 1e-12)
})

test_that("vcov_stat() returns a valid covariance matrix", {
  P <- make_stoch_mat(c(0.8, 0.2, 0.3, 0.7), c("A", "B"))
  chain <- MarkovChain(a = c("A" = 1, "B" = 0), P = P)
  observed <- vcov_stat(chain)
  expect_type(observed, "double")
  expect_identical(dim(observed), c(2L, 2L))
  expect_true(isSymmetric(observed, tol = 1e-10))
  expect_equal(rowSums(observed), c(0, 0), tolerance = 1e-10)
  expect_equal(colSums(observed), c(0, 0), tolerance = 1e-10)
  expect_true(all(
    eigen(observed, symmetric = TRUE, only.values = TRUE)$values >= -1e-10
  ))
})

test_that("vcov_stat() rejects chains with non-unique stationary distributions", {
  P <- make_stoch_mat(c(1, 0, 0, 1), c("A", "B"))
  chain <- MarkovChain(a = c("A" = 0.5, "B" = 0.5), P = P)
  expect_error(vcov_stat(chain))
})

test_that("vcov_stat() accepts a StochMat object as documented", {
  P <- make_stoch_mat(c(0.8, 0.2, 0.3, 0.7), c("A", "B"))
  chain <- MarkovChain(a = c("A" = 1, "B" = 0), P = P)
  expect_equal(vcov_stat(P), vcov_stat(chain), tolerance = 1e-12)
})

test_that("stat() accepts ordinary matrices with StochMat validation rules", {
  states <- c("B", "A")
  P <- matrix(c(.75, .25, .50, .50), 2L, byrow = TRUE,
              dimnames = list(states, states))
  expect_identical(stat(P), stat(StochMat(P)))
  expect_identical(stat(unname(P)), stat(StochMat(unname(P))))

  near <- P
  near[1, 1] <- near[1, 1] + 5e-13
  expect_identical(stat(near), stat(StochMat(near)))
  expect_warning(clipped <- stat(matrix(c(1, -1e-18, .5, .5), 2L, byrow = TRUE)),
                 "Tiny negative entries")
  expect_equal(as.numeric(clipped), c(1, 0))

  expect_error(stat(matrix(1, 1L, 2L)), "square matrix")
  expect_error(stat(matrix(NA_real_, 1L, 1L)), "finite and non-missing")
  expect_error(stat(matrix(.5, 1L, 1L)), "Row values must sum")
  colnames(P) <- rev(states)
  expect_error(stat(P), "Row and column names must be identical")
})

test_that("stat() finds closed classes and preserves rare weights for plain matrices", {
  states <- c("transient", "closed-b", "closed-a")
  P <- rbind(c(.5, .5, 0), c(0, 1, 0), c(0, 0, 1))
  dimnames(P) <- list(states, states)
  expect_identical(stat(P), stat(StochMat(P)))

  p <- 1e-200
  P <- rbind(c(1, p, 0), c(1, 0, p), c(0, p, 1))
  dimnames(P) <- list(states, states)
  expect_identical(stat(P), stat(StochMat(P)))
  expect_equal(as.numeric(stat(P)[2:3]) / p, c(1, 1), tolerance = 1e-12)
})
