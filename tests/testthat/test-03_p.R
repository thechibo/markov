test_that("covariance blocks retain rare transition probabilities", {
  rare <- 1e-18
  expected <- matrix(c(rare, -rare, -rare, rare), nrow = 2)

  expect_identical(lambda_block(c(1, rare)), expected)
  expect_identical(lambda_block(c(rare, 1)), expected)
  expect_equal(lambda_block(1), matrix(0, nrow = 1))
})

test_that("one-step covariance scales rare pairs before multiplying", {
  P <- StochMat(rbind(c(1, 1e-310, 1e-160, 1e-160),
                     c(1, 0, 1e-200, 1e-200),
                     c(1, 0, 0, 0),
                     c(1, 0, 0, 0)))
  # Every visit to state 2 follows a transition from state 1.
  expected <- -(1e-200 / sqrt(1e-310))^2
  sparse <- as.matrix(transition_covariance_sparse(P))
  expect_equal(vcov_p(P)[7L, 8L] / expected, 1, tolerance = 1e-12)
  expect_equal(sparse[7L, 8L] / expected, 1, tolerance = 1e-12)
})

test_that("covariance fallbacks preserve the row-wise delta method for subclasses", {
  P <- rbind(c(0.4, 0.4, 0.2), c(0.3, 0.7, 0), c(0.8, 0, 0.2))
  initial <- c(0.2, 0.3, 0.5)
  chain <- MarkovChain(initial, P)
  class(chain$P) <- c("extended_StochMat", class(chain$P))
  size <- nrow(P)
  I <- diag(size)
  system <- I - t(P)
  system[size, ] <- 1
  stationary <- solve(system, c(0, 0, 1))
  blocks <- lapply(seq_len(size), function(i) {
    (diag(P[i, ]) - tcrossprod(P[i, ])) / stationary[i]
  })
  gamma <- as.matrix(Matrix::bdiag(blocks))
  P2 <- P %*% P
  derivative <- kronecker(I, t(P2)) + kronecker(P, t(P)) + kronecker(P2, I)
  expected_power <- derivative %*% gamma %*% t(derivative)
  G <- solve(I - t(P) + tcrossprod(stationary, rep(1, size)))
  stationary_derivative <- kronecker(matrix(stationary, nrow = 1L), G)
  expected_stationary <- stationary_derivative %*% gamma %*% t(stationary_derivative)

  expect_equal(as.numeric(stat(chain)), stationary)
  expect_equal(vcov_p(chain), gamma)
  expect_equal(vcov_p(chain, 3L), expected_power)
  expect_equal(vcov_stat(chain), expected_stationary)
  expect_equal(ci_p(ci_fixture(chain, 100), 3L)$std.error, sqrt(diag(expected_power) / 100))
  expect_equal(ci_stat(ci_fixture(chain, 100))$std.error, sqrt(diag(expected_stationary) / 100))
  weights <- as.vector(t(tcrossprod(initial, c(1, 0, 0))))
  expect_equal(vcov_avail(chain, 3L, 1L),
               as.numeric(crossprod(weights, expected_power %*% weights)))

  for (f in list(vcov_p, vcov_stat, function(x) vcov_p(x, 3L))) {
    expect_error(f(P), "MarkovChain.*StochMat")
  }
})

test_that("covariance functions reject corrupted classed inputs", {
  chain <- MarkovChain(rep(1 / 3, 3), matrix(
    c(0.8, 0.1, 0.1, 0.2, 0.5, 0.3, 0.3, 0.3, 0.4), 3, byrow = TRUE
  ))
  covariance_functions <- list(
    vcov_p, function(x) vcov_p(x, 2), vcov_stat,
    function(x) vcov_pk_sl(x, 2)
  )
  for (row in list(c(0.8, 0.3, -0.1), c(0.8, 0.3, 0.1),
                   c(NA_real_, 0.1, 0.1), c(Inf, 0.1, 0.1))) {
    invalid <- chain
    invalid$P[1, ] <- row
    for (covariance in covariance_functions) {
      expect_error(covariance(invalid$P))
      expect_error(covariance(invalid), "valid StochMat")
    }
  }
  invalid <- chain
  invalid$a[1] <- -1
  for (covariance in covariance_functions) {
    expect_error(covariance(invalid), "valid StochVec")
  }
})

test_that("covariance functions use the cleaned transition matrix", {
  P <- StochMat(matrix(c(0, 0.4, 0.6, 0.2, 0.5, 0.3, 0.3, 0.3, 0.4),
                       3, byrow = TRUE))
  roundoff <- P
  roundoff[1, 1] <- -1e-17
  roundoff[2, ] <- roundoff[2, ] * (1 + 5e-13)
  cleaned <- validate_StochMat(roundoff)
  chain <- MarkovChain(rep(1 / 3, 3), P)
  chain$P <- roundoff
  for (covariance in list(vcov_p, function(x) vcov_p(x, 3), vcov_stat,
                          function(x) vcov_pk_sl(x, 3))) {
    expect_equal(covariance(roundoff), covariance(cleaned), tolerance = 1e-14)
    expect_equal(covariance(chain), covariance(cleaned), tolerance = 1e-14)
    expect_true(all(is.finite(covariance(roundoff))))
  }
})
