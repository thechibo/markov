test_that("occupancy forecasts respect starts, labels, and requested time order", {
  P <- StochMat(matrix(c(0.75, 0.25, 0.5, 0.5), 2, byrow = TRUE))
  chain <- MarkovChain(c(1, 0), P)
  times <- c(2, 0, 1, 2)
  expected <- rbind(c(0.6875, 0.3125), c(1, 0), c(0.75, 0.25),
                    c(0.6875, 0.3125))
  dimnames(expected) <- list(as.character(times), c("1", "2"))
  expect_equal(state_prob(chain, times), expected)
  expect_equal(state_prob(chain, times, type = "history"), expected)
  expect_equal(state_prob(P, times, initial = c("2" = 0, "1" = 1)), expected)
  expect_equal(state_prob(P, times, initial = "1"), expected)
  expect_equal(as.numeric(state_prob(P, 0)), c(0.5, 0.5))
  expect_equal(as.numeric(state_prob(P, 10^8, "2")), c(2/3, 1/3))
  expect_equal(as.numeric(state_prob(StochMat(matrix(1)), 0:1)), c(1, 1))
  expect_error(state_prob(P, NA_real_), "time")
  expect_error(state_prob(P, 1, "unknown"), "valid state names")
  expect_error(state_prob(P, 1, c("2" = 1, "3" = 0)), "valid state names")
})

test_that("higher-order forecasts aggregate histories at each requested horizon", {
  histories <- c("b-a", "a-b", "a-a", "b-b")
  P <- matrix(c(0, 0.8, 0.2, 0,
                0.6, 0, 0, 0.4,
                0, 0.3, 0.7, 0,
                0.3, 0, 0, 0.7), 4, byrow = TRUE,
              dimnames = list(histories, histories))
  chain <- MarkovChain(setNames(c(0.25, 0.75, 0, 0), histories), P, order = 2)
  times <- c(2, 0, 1, 2)
  expected <- rbind(c(0.76, 0.24), c(1, 0), c(0.4, 0.6), c(0.76, 0.24))
  dimnames(expected) <- list(as.character(times), c("b", "a"))
  expect_equal(state_prob(chain, times, initial = "a-b"), expected)
  expect_equal(state_prob(chain$P, times, initial = "a-b"), expected)
  expect_identical(colnames(expected), get_state_names(chain))

  expected_history <- rbind(c(0.12, 0.48, 0.12, 0.28), c(0, 1, 0, 0),
                            c(0.6, 0, 0, 0.4), c(0.12, 0.48, 0.12, 0.28))
  dimnames(expected_history) <- list(as.character(times), histories)
  expect_equal(state_prob(chain, times, "a-b", "history"), expected_history)
  expect_equal(state_prob(StochMat(P), times, "a-b"), expected_history)

  supplied <- c("b-b" = 0, "a-a" = 0, "b-a" = 0.25, "a-b" = 0.75)
  expect_equal(state_prob(chain, 0), rbind("0" = c(b = 0.75, a = 0.25)))
  expect_equal(state_prob(chain, times, initial = supplied), state_prob(chain, times))
  expect_equal(state_prob(chain, times, initial = c(0.25, 0.75, 0, 0)),
               state_prob(chain, times))
  expect_equal(state_prob(chain$P, 0, type = "history"),
               matrix(0.25, 1, 4, dimnames = list("0", histories)))
  expect_error(state_prob(chain, 1, "b"), "valid history name")
  expect_error(state_prob(chain, 1, c(b = 1, a = 0)), "one probability per history")
  expect_error(state_prob(chain, 1, setNames(rep(0.25, 4), c("b-a", "b", "a-a", "b-b"))),
               "match the state or history names")
  expect_error(state_prob(chain, 1, type = "invalid"), "arg")
})

test_that("higher-order forecasts retain states with no history ending in them", {
  histories <- c("c-a-a", "a-a-b", "a-b-b", "b-b-b")
  P <- diag(4)[c(2L, 3L, 4L, 4L), ]
  dimnames(P) <- list(histories, histories)
  chain <- MarkovChain(setNames(c(1, 0, 0, 0), histories), P, order = 3)
  times <- c(100000000, 0, 1)
  expected <- rbind(c(0, 0, 1), c(0, 1, 0), c(0, 0, 1))
  dimnames(expected) <- list(as.character(times), c("c", "a", "b"))
  expect_equal(state_prob(chain, times), expected)
})

test_that("predict forecasts from the last observations of each path", {
  histories <- c("a-a", "a-b", "b-a", "b-b")
  P <- matrix(c(0.7, 0.3, 0, 0,
                0, 0, 0.6, 0.4,
                0.2, 0.8, 0, 0,
                0, 0, 0.3, 0.7), 4, byrow = TRUE,
              dimnames = list(histories, histories))
  model <- MarkovChain(setNames(c(1, 0, 0, 0), histories), P, order = 2L)
  times <- c(2, 0, 1, 2)
  expected <- cbind(a = c(0.24, 0, 0.60, 0.24),
                    b = c(0.76, 1, 0.40, 0.76))
  rownames(expected) <- as.character(times)
  expect_equal(stats::predict(model, c("b", "a", "a", "b"), times), expected)

  paths <- list(first = factor(c("b", "a")), second = c("a", "b"),
                third = c(NA, "a", "b"))
  forecasts <- stats::predict(model, paths)
  expect_identical(names(forecasts), names(paths))
  expect_equal(forecasts$first, rbind("1" = c(a = 0.2, b = 0.8)))
  expect_equal(forecasts$second, rbind("1" = c(a = 0.6, b = 0.4)))
  expect_identical(forecasts$third, forecasts$second)
})

test_that("predict accepts one observation and matches precise numeric labels", {
  a <- 1
  b <- 1 + .Machine$double.eps
  model <- fit(c(a, b, a, a, b, b, a))
  states <- get_state_names(model)
  forecast <- stats::predict(model, b, time = 0:1)
  expected <- rbind("0" = c(0, 1), "1" = c(2/3, 1/3))
  colnames(expected) <- states
  expect_equal(forecast, expected)
  expect_length(stats::predict(model, list(b)), 1L)
})

test_that("predict rejects invalid inputs and reports unavailable histories", {
  model <- fit(rep(c("a", "b"), 4), order = 2L)
  expect_error(stats::predict(model, list()), "nonempty list")
  expect_error(stats::predict(model, matrix(c("a", "b"), nrow = 1L)), "path vector")
  expect_error(stats::predict(model, list(c("a", "b"), "a")), "Path 2.*at least 2")
  expect_error(stats::predict(model, c("a", NA)), "nonmissing")
  expect_error(stats::predict(model, c("a", "")), "nonempty observations")
  expect_error(stats::predict(model, c("a", "unknown")), "Unknown state.*unknown")
  expect_error(stats::predict(model, c("a", "a")), "History .*a-a.*absent")
  expect_error(stats::predict(model, c("a", "b"), time = -1), "time")
})
