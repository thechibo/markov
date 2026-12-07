test_that("parallel refits preserve the input distribution and callback arguments", {
  chain <- MarkovChain(c(0, 1), rbind(c(0, 1), c(1, 0)))
  statistic <- function(x, scale) {
    scale * c(as.numeric(x$a), x$P[1, 2])
  }
  expected <- c(0, 2, 2)
  expect_identical(fit_parallel(chain, statistic, k = 1L, m = 5L, scale = 2L),
                   expected)
  expect_identical(fit_parallel(chain, statistic, k = 2L, m = 5L, scale = 2L,
                                n_workers = 2L),
                   rep(expected, 2L))

  fixed <- MarkovChain(c(0, 1), diag(2))
  expect_error(fit_parallel(fixed, statistic, k = 1L, m = 5L, scale = 2L),
               "Trajectory 1 omitted")
})
