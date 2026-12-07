test_that("classes and absorption preserve state and class labels", {
  P <- StochMat(matrix(c(0.5, 0.2, 0, 0.3,
                         0, 0, 1, 0,
                         0, 1, 0, 0,
                         0, 0, 0, 1), 4, byrow = TRUE))
  x <- MarkovChain(c(1, 0, 0, 0), P)
  expect_equal(mc_classes(x), list("1", c("2", "3"), "4"))
  expect_equal(rec_classes(x), list(c("2", "3"), "4"))
  expect_equal(trans_classes(x), list("1"))
  expect_equal(rec_states(x), c("2", "3", "4"))
  expect_equal(trans_states(x), "1")
  expect_equal(abs_states(x), "4")
  expect_equal(abs_prob(x), matrix(c(0.4, 0, 0.6), 1,
    dimnames = list("1", c("2", "3", "4"))))
  expect_equal(abs_prob(P, by_class = TRUE), matrix(c(0.4, 0.6), 1,
    dimnames = list("1", c("2", "4"))))
  expect_equal(abs_mean(P), c("1" = 2))
  expect_equal(rec_mean(P), c("2" = 2, "3" = 2, "4" = 1))
  expect_equal(is_accessible(P, "1", c("3", "4")),
    matrix(TRUE, 1, 2, dimnames = list("1", c("3", "4"))))
  expect_false(is_accessible(P, "2", "1"))
  expect_true(is_accessible(P, "1", "1"))
  expect_error(is_accessible(P, NULL, "1"), "valid state names")
  expect_error(abs_prob(P, by_class = NA), "TRUE or FALSE")
})

test_that("absorption handles empty results and very small exit probabilities", {
  P <- StochMat(diag(2))
  expect_identical(dim(abs_prob(P, by_class = TRUE)), c(0L, 2L))
  expect_length(abs_mean(P), 0)
  expect_length(trans_states(P), 0)
  tiny <- StochMat(matrix(c(1, 1e-30, 0, 1), 2, byrow = TRUE))
  expect_equal(abs_mean(tiny), c("1" = 1e30))
  expect_equal(abs_prob(tiny)[1, 1], 1)
  expect_identical(rec_states(tiny), "2")
  expect_identical(abs_states(tiny), "2")
})

test_that("a positive exit separates an interleaved transient class from closed classes", {
  states <- c("z", "early", "a", "late", "hold", "sink")
  P <- matrix(0, 6L, 6L, dimnames = list(states, states))
  P[cbind(seq_along(states), c(3L, 4L, 1L, 2L, 5L, 6L))] <- 1
  P["late", "hold"] <- 1e-300
  P <- StochMat(P)
  x <- MarkovChain(setNames(rep(1 / 6, 6L), states), P)

  expect_identical(mc_classes(x), list(c("z", "a"), c("early", "late"), "hold", "sink"))
  expect_identical(rec_classes(x), list(c("z", "a"), "hold", "sink"))
  expect_identical(trans_classes(x), list(c("early", "late")))
  expect_identical(rec_states(x), c("z", "a", "hold", "sink"))
  expect_identical(trans_states(x), c("early", "late"))
  expect_identical(abs_states(x), c("hold", "sink"))
  expect_true(is_com_class(P, c("late", "early")))
  expect_false(is_rec_class(P, c("late", "early")))
  expect_false(is_irreducible(x))
  expect_error(stat_on_class(P, c("early", "late")), "recurrent class")

  stationary <- stat(x)
  expect_identical(lapply(stationary, as.numeric), list(
    c(.5, 0, .5, 0, 0, 0), c(0, 0, 0, 0, 1, 0), c(0, 0, 0, 0, 0, 1)
  ))
  expect_identical(stat_on_class(P, c("a", "z")), stationary[[1L]])
  expect_identical(stat_on_class(P, c("a", "z", "a")), stationary[[1L]])
})

test_that("mixing allows aperiodic chains without self-transitions", {
  P <- StochMat(rbind(c(0, 0.6, 0.4), c(0, 0, 1), c(1, 0, 0)))
  expect_identical(period(P), 1L)
  expect_identical(mix_time(StochMat(matrix(1))), 0L)
  expect_error(mix_time(P, eps = 1e-8, max_time = 1L), "threshold was not reached")
  expect_error(mix_time(P, max_time = .Machine$integer.max), "max_time.*less than")
  expect_error(is_irreducible(unclass(P)), "MarkovChain.*StochMat")
})

test_that("exit systems retain small leaks out of a nearly closed cycle", {
  leak <- 1e-22
  P <- StochMat(matrix(c(0, 1, leak, 0,
                         1, 0, 0, 3 * leak,
                         0, 0, 1, 0,
                         0, 0, 0, 1), 4, byrow = TRUE))
  expect_equal(as.numeric(abs_mean(P) * leak), c(0.5, 0.5))
  expect_equal(unname(abs_prob(P)), matrix(c(0.25, 0.25, 0.75, 0.75), 2))
  expect_equal(hit_prob(P, from = c("1", "2"), to = "3"),
    c("1" = 0.25, "2" = 0.25))
  expect_equal(hit_mean(P, to = c("3", "4"), from = "2") * leak,
    c("2" = 0.5))
  expect_equal(unname(visits_mean(P, from = c("1", "2"), to = c("1", "2"))) *
    leak, matrix(0.25, 2, 2))
})

test_that("period, reversibility, and mixing use different chain properties", {
  cycle <- StochMat(matrix(c(0, 1, 0, 0, 0, 1, 1, 0, 0), 3, byrow = TRUE))
  expect_identical(period(cycle), 3L)
  expect_false(is_reversible(cycle))
  expect_error(mix_time(cycle), "aperiodic")
  expect_error(period(StochMat(diag(2))), "irreducible")
  expect_error(is_reversible(StochMat(diag(2))), "irreducible")

  P <- StochMat(matrix(c(0.75, 0.25, 0.25, 0.75), 2, byrow = TRUE))
  expect_identical(period(P), 1L)
  expect_true(is_reversible(P))
  expect_equal(mix_time(P, eps = 0.2), 2)
  expect_error(mix_time(P, eps = 0.2, max_time = 1), "max_time")
  expect_identical(mix_time(StochMat(matrix(1))), 0L)
  expect_error(mix_time(P, eps = 1), "between zero and one")
})

test_that("the exit solver returns the fundamental matrix or applies it", {
  P <- StochMat(matrix(c(0.5, 0.25, 0.25, 0.5, 0, 0.5, 0, 0, 1),
                       3, byrow = TRUE))
  states <- c("2", "1")
  identity <- diag(2)
  dimnames(identity) <- list(states, states)
  inverse <- solve_exit(P, states)
  expect_equal((identity - P[states, states]) %*% inverse, identity)

  rhs <- cbind(first = c(1, 0), second = c(2, 1))
  expect_equal(solve_exit(P, states, rhs), inverse %*% rhs)
  expect_equal(solve_exit(P, states, rhs[, 2]),
               setNames(as.numeric(inverse %*% rhs[, 2]), states))
  expect_error(solve_exit(P, states, c(1, -1)), "finite nonnegative")
  expect_error(solve_exit(P, c("1", "3")), "must be able to exit")
})
test_that("mixing time finds the first threshold crossing and respects the limit", {
  P <- StochMat(matrix(c(0.875, 0.125, 0.125, 0.875), 2, byrow = TRUE))
  threshold <- 0.75^10 / 2
  expect_identical(mix_time(P, threshold), 10L)
  expect_identical(mix_time(P, threshold * (1 + 1e-12)), 10L)
  expect_identical(mix_time(P, threshold * (1 - 1e-12), max_time = 11L), 11L)
  expect_error(mix_time(P, threshold, max_time = 9L), "max_time")

  p <- 1e-5
  slow <- StochMat(matrix(c(1 - p, p, p, 1 - p), 2, byrow = TRUE))
  expected <- ceiling(log(0.5) / log1p(-2 * p))
  expect_identical(mix_time(slow, max_time = 50000L), as.integer(expected))
})
