test_that("k-step covariance functions require a scalar positive integer", {
  chain <- MarkovChain(c(1, 0), matrix(c(0.8, 0.2, 0.3, 0.7),
                                      nrow = 2, byrow = TRUE))
  invalid_k <- list(2.5, 0, -1, NA_real_, NaN, Inf, TRUE, "2",
                    numeric(), c(1, 2), matrix(2), array(2, 1),
                    .Machine$integer.max + 1)
  for (x in list(chain, chain$P)) {
    for (k in invalid_k) {
      expect_error(vcov_p(x, k), "single positive integer")
      expect_error(vcov_pk_sl(x, k), "single positive integer")
    }
  }
})

test_that("the unified covariance agrees across input classes and horizons", {
  chain <- MarkovChain(c(1, 0), matrix(c(0.8, 0.2, 0.3, 0.7),
                                      nrow = 2, byrow = TRUE))
  for (k in c(1, 2, 4)) {
    expect_identical(vcov_p(chain, k), vcov_p(chain$P, k))
    expect_equal(vcov_pk_sl(chain$P, k), vcov_pk_sl(chain, k))
    expect_equal(vcov_pk_sl(chain$P, k), vcov_p(chain$P, k),
                 tolerance = 1e-12)
    expect_equal(vcov_p(chain$P, as.integer(k)), vcov_p(chain$P, k))
  }
  expect_identical(vcov_p(chain), vcov_p(chain, k = 1L))
  expect_identical(vcov_p(chain$P), vcov_p(chain$P, k = 1L))
  expect_error(vcov_pk_sl(unclass(chain$P), 2), "StochMat")
})

test_that("vcov_p() agrees with vcov_pk_sl() for k = 1", {
  a <- c(0.5, 0.5, 0)

  P <- matrix(
    c(
      0.3, 0.7, 0.0,
      0.6, 0.1, 0.3,
      0.5, 0.0, 0.5
    ),
    nrow = 3,
    byrow = TRUE
  )

  x <- MarkovChain(a = a, P = P)

  expect_equal(
    vcov_p(x, k = 1),
    vcov_pk_sl(x, k = 1),
    tolerance = 1e-10
  )
})


test_that("vcov_p() agrees with vcov_pk_sl() for several transition horizons", {
  a <- c(0.5, 0.5, 0)

  P <- matrix(
    c(
      0.3, 0.7, 0.0,
      0.6, 0.1, 0.3,
      0.5, 0.0, 0.5
    ),
    nrow = 3,
    byrow = TRUE
  )

  x <- MarkovChain(a = a, P = P)

  for (k in c(2L, 3L, 5L, 10L)) {
    expect_equal(
      vcov_p(x, k = k),
      vcov_pk_sl(x, k = k),
      tolerance = 1e-10,
      info = paste("Results differ for k =", k)
    )
  }
})


test_that("vcov_p() and vcov_pk_sl() return matrices of the same dimensions", {
  a <- c(0.5, 0.5, 0)

  P <- matrix(
    c(
      0.3, 0.7, 0.0,
      0.6, 0.1, 0.3,
      0.5, 0.0, 0.5
    ),
    nrow = 3,
    byrow = TRUE
  )

  x <- MarkovChain(a = a, P = P)

  result <- vcov_p(x, k = 4)
  reference <- vcov_pk_sl(x, k = 4)

  expect_true(is.matrix(result))
  expect_true(is.matrix(reference))

  expect_equal(dim(result), c(9L, 9L))
  expect_identical(dim(result), dim(reference))
  expect_equal(result, reference, tolerance = 1e-10)
})


test_that("vcov_p() agrees with vcov_pk_sl() for a two-state chain", {
  a <- c(1, 0)

  P <- matrix(
    c(
      0.8, 0.2,
      0.3, 0.7
    ),
    nrow = 2,
    byrow = TRUE
  )

  x <- MarkovChain(a = a, P = P)

  for (k in c(1L, 2L, 4L, 8L)) {
    expect_equal(
      vcov_p(x, k = k),
      vcov_pk_sl(x, k = k),
      tolerance = 1e-10,
      info = paste("Results differ for k =", k)
    )
  }
})

test_that("powered covariance retains rare transitions and deterministic rows", {
  p <- 1e-200
  rare <- StochMat(rbind(c(1, p), c(p, 1)))
  covariance <- vcov_p(rare, 2L)
  expect_equal(diag(covariance) / p, rep(8, 4), tolerance = 1e-12)
  expect_equal(covariance[1, 2] / p, -8, tolerance = 1e-12)

  cycle <- StochMat(rbind(c(0, 1), c(1, 0)))
  expect_identical(vcov_p(cycle, 4L), matrix(0, 4L, 4L))

  sparse <- StochMat(rbind(c(0.2, 0.8, 0), c(0, 0, 1), c(0.7, 0.3, 0)))
  expect_equal(vcov_p(sparse, 4L), vcov_pk_sl(sparse, 4L), tolerance = 1e-12)
})
test_that("uncertainty handles stationary probabilities below the floating-point range", {
  P <- StochMat(rbind(c(1, 1e-200, 0),
                     c(1, 0, 1e-200),
                     c(0.4, 0.6, 0)))
  expect_identical(as.numeric(stat(P))[3L], 0)
  expect_true(any(!is.finite(vcov_p(P, 2L))))
  expect_error(ci_p(ci_fixture(P, 100L), 2L), "finite nonnegative variances")
})
