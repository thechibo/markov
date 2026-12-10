test_that("stationary spell and cycle means have the two-state geometric formulas", {
  for (probabilities in list(c(0.2, 0.3), c(1e-18, 1e-22), c(1, 1))) {
    p <- probabilities[1L]
    q <- probabilities[2L]
    P <- rbind(c(1 - p, p), c(q, 1 - q))
    x <- MarkovChain(c(0, 1), P)
    expect_equal(mut(x, 1L) * p, 1, tolerance = 1e-12)
    expect_equal(mdt(x, 1L) * q, 1, tolerance = 1e-12)
    expect_equal(mtbf(x, 1L) / (1 / p + 1 / q), 1, tolerance = 1e-12)
  }
})

test_that("stationary spells start from the distribution of their entry states", {
  states <- letters[1:4]
  P <- rbind(c(.55, .35, .10, 0), c(.05, .35, .20, .40),
             c(.40, 0, .40, .20), c(0, .30, .30, .40))
  dimnames(P) <- list(states, states)
  up <- c(1L, 3L)
  down <- c(2L, 4L)
  # P is doubly stochastic. Column sums yield unnormalized entry weights.
  entry_up <- colSums(P[down, up])
  entry_down <- colSums(P[up, down])
  mean_up <- sum(entry_up * solve(diag(2) - P[up, up], c(1, 1))) / sum(entry_up)
  mean_down <- sum(entry_down * solve(diag(2) - P[down, down], c(1, 1))) / sum(entry_down)

  for (initial in list(c(1, 0, 0, 0), c(0, 0, 0, 1))) {
    x <- MarkovChain(setNames(initial, states), P)
    expect_equal(mut(x, c("c", "a", "c")), mean_up)
    expect_equal(mdt(x, up), mean_down)
    expect_equal(mtbf(x, up), mean_up + mean_down)
    expect_equal(mut(x, down), mean_down)
    expect_equal(mdt(x, down), mean_up)
  }
})

test_that("spell means require an irreducible chain and a proper operational set", {
  x <- MarkovChain(c(1, 0), rbind(c(.8, .2), c(.3, .7)))
  reducible <- MarkovChain(c(1, 0), diag(2))
  for (f in list(mut, mdt, mtbf)) {
    expect_error(f(x, integer()), "nonempty proper subset")
    expect_error(f(x, 1:2), "nonempty proper subset")
    expect_error(f(x, NA_integer_), "up")
    expect_error(f(x, 1.5), "indices")
    expect_error(f(x, "missing"), "unknown state names")
    expect_error(f(reducible, 1L), "irreducible")
  }
})
