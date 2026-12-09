test_that("probability constructors normalize even a one-ulp deficit", {
  below_one <- 1 - .Machine$double.eps / 2
  labels <- c("a", "b")
  P <- diag(c(below_one, 1))
  dimnames(P) <- list(labels, labels)
  expect_identical(as.numeric(StochVec(c(a = below_one, b = 0))), c(1, 0))
  expect_identical(as.numeric(rowSums(StochMat(P))), c(1, 1))

  a <- c(a = 1, b = 0)
  expect_equal(.Call(C_operational_curve, P, a, 1L, 1L, TRUE), 1, tolerance = 1e-15)
  expect_null(.Call(C_operational_curve, P, a, 1L, 1000000000L, TRUE))
  expect_identical(rel(P, 1000000000L, 1L, initial = a), 1)
})

test_that("sampling grid frequencies agree within roundoff", {
  series <- stats::ts(c(1, 2, 1), start = 2020, frequency = 4)
  first <- as.path(series)
  second <- first
  second$frequency <- first$frequency * (1 + .Machine$double.eps)
  expect_identical(dim(paths(first, second)), c(2L, 3L))

  one <- as.path(stats::ts(1, frequency = 4))
  different <- one
  different$frequency <- 4.01
  expect_error(paths(one, different), "same observation grid", fixed = TRUE)
})

test_that("a positive transition or a distinct numeric label is never rounded away", {
  epsilon <- .Machine$double.eps
  labels <- c("a", "b")
  counts <- matrix(c(1, 1, 1, 1), 2, dimnames = list(labels, labels))
  fixed <- matrix(c(1 - epsilon / 2, NA, NA, NA), 2, dimnames = dimnames(counts))
  P <- fit_fixed_probabilities(counts, fixed)$P
  expect_identical(unname(P["a", "b"]), epsilon / 2)

  x <- fit(rep(c(1, 1 + epsilon), 3L))
  expect_length(get_state_names(x), 2L)
  expect_identical(as.numeric(x$P), c(0, 1, 1, 0))
})
