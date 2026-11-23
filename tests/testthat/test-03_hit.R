test_that("hitting separates target sets, return events, and impossible hits", {
  P <- StochMat(matrix(c(0.5, 0.2, 0, 0.3,
                         0, 0, 1, 0,
                         0, 1, 0, 0,
                         0, 0, 0, 1), 4, byrow = TRUE))
  expect_equal(hit_prob(P, "1"), matrix(c(0.5, 0.4, 0.4, 0.6), 1,
    dimnames = list("1", as.character(1:4))))
  expect_equal(hit_prob(P, "1", c("2", "4")), c("1" = 1))
  expect_equal(hit_mean(P, "2"), c("1" = Inf, "2" = 0, "3" = 1, "4" = Inf))
  expect_equal(hit_mean(P, c("2", "4"), from = "1"), c("1" = 2))
  expect_equal(unname(diag(hit_mean(P))), rep(0, 4))
  expect_equal(hit_at(P, c(3, 1, 3, 2), c("2", "4"), "1"),
    matrix(c(0.125, 0.5, 0.125, 0.25), 1,
           dimnames = list("1", c("3", "1", "3", "2"))))
  expect_equal(as.numeric(hit_at(P, 2, "2", "2")), 1)
  expect_equal(as.numeric(hit_at(P, 2, as.character(1:4), "1")), 0)
  expect_equal(as.numeric(hit_at(P, 1000000, "4", "1")), 0)
  expect_error(hit_prob(P, to = c("2", "2")), "valid state names")
  expect_error(hit_at(P, 0, "2"), "positive")
  expect_error(hit_at(P, 1, NULL), "valid state names")
  expect_error(hit_mean(P, from = NA_character_), "valid state names")
})

test_that("visit counts and rewards obey finite and infinite horizon conventions", {
  P <- StochMat(matrix(c(0.5, 0.5, 0, 1), 2, byrow = TRUE))
  chain <- MarkovChain(c(0, 1), P)
  expect_equal(visits_mean(chain, from = "1"),
    matrix(c(1, Inf), 1, dimnames = list("1", c("1", "2"))))
  expect_equal(as.numeric(visits_mean(P, from = "2", to = "1")), 0)
  expect_equal(as.numeric(visits_mean(P, time = 3, from = "1")),
    c(0.875, 2.125))
  expect_equal(as.numeric(visits_mean(P, time = 0, to = "2")), c(0, 0))
  expect_equal(reward_mean(P, 3, c("2" = 1, "1" = 0)),
    c("1" = 2.125, "2" = 4))
  expect_equal(reward_mean(P, 0, c(3, -2)), c("1" = 3, "2" = -2))
  expect_equal(as.numeric(visits_mean(StochMat(matrix(1)), 1000000)), 1000000)
  expect_error(visits_mean(P, time = -Inf), "time")
  expect_error(reward_mean(P, 1, c(1, NA_real_)), "finite number")
})

test_that("competing hits enforce both boundaries and handle neither event", {
  P <- StochMat(matrix(c(0.5, 0.2, 0.1, 0.2, 0,
                         0,   0,   0,   1,   0,
                         0,   0,   1,   0,   0,
                         0,   0,   0,   1,   0,
                         0,   0,   0,   0,   1), 5, byrow = TRUE))
  expect_equal(hit_before(P, to = c("2", "3"), before = "4"),
               c("1" = 0.6, "2" = 1, "3" = 1, "4" = 0, "5" = 0))
  expect_equal(hit_before(P, to = "4", before = "2", from = "1"),
               c("1" = 0.4))
  expect_error(hit_before(P, "2", c("2", "3")), "disjoint")
})

