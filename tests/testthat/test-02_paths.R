test_that("a matrix and named paths produce the same aligned collection", {
  x <- rbind(first = c(t1 = "a", t2 = "b", t3 = "a"),
             second = c(t1 = "b", t2 = "a", t3 = "b"))
  panel <- paths(x, step = 0:2)
  expect_s3_class(panel, "MarkovPaths")
  expect_true(is.matrix(panel))
  expect_identical(dim(panel), c(2L, 3L))
  expect_equal(length(panel), 6L)
  expect_output(print(panel), "0.*1.*2")
  expect_identical(as.matrix(panel), x)
  expect_identical(panel[["first"]], path(x["first", ], step = 0:2))
  expect_identical(as.list(panel), list(first = path(x[1, ], step = 0:2),
                                        second = path(x[2, ], step = 0:2)))
  expect_identical(paths(as.list(panel)), panel)
  expect_identical(paths(x)$step, 1:3)
  expect_identical(dim(panel[1, 2:3]), c(1L, 2L))
  expect_identical(panel[, 2:3]$step, 1:2)
  expect_identical(as.matrix(panel[, c(1, 3)]), x[, c(1, 3)])
  expect_error(trans_counts(panel[, c(1, 3)]), "steps must be consecutive", fixed = TRUE)
  expect_error(paths(panel, path("a", "b", "a", step = 1:3)),
               "same observation grid", fixed = TRUE)
  expect_error(paths(panel, path("a", "b", step = 0:1)),
               "same observation grid", fixed = TRUE)
  expect_identical(rbind(panel[1, ], second = panel[[2]]), panel)
  expect_identical(chain_parameters(fit(panel)), chain_parameters(fit(x)))
  expect_identical(trans_counts(panel), trans_counts(x))
  expect_equal(logLik(fit(panel), paths = panel, by_path = TRUE),
               logLik(fit(x), paths = x, by_path = TRUE))
  expect_identical(predict(fit(panel), panel), predict(fit(x), as.list(panel)))
  expect_error(paths(), "at least one path", fixed = TRUE)
  expect_error(paths(matrix(character(), nrow = 0, ncol = 2)),
               "nonempty atomic matrix", fixed = TRUE)
})

test_that("aligned collections preserve factor states and validate row binding", {
  first <- path(ordered(c("b", "a", "b"), levels = c("b", "a")))
  second <- path(ordered(c("a", "b", "a"), levels = c("b", "a")))
  panel <- paths(first, second)
  expect_identical(panel[[1L]], first)
  expect_identical(as.matrix(panel), rbind(c("b", "a", "b"), c("a", "b", "a")))
  expect_identical(get_state_names(fit(panel)), c("b", "a"))
  expect_error(rbind(panel, path("a", "b", "a", step = 2:4)),
               "same observation grid", fixed = TRUE)
  expect_error(paths(panel, path(1, 2, 1)), "same state type", fixed = TRUE)
})

test_that("univariate series preserve their times and frequency", {
  series <- stats::ts(c(1L, 1L, 2L, 2L, 1L), start = c(2020, 2), frequency = 4)
  p <- path(series)
  expect_identical(p$step, 1:5)
  expect_identical(p$time, as.vector(stats::time(series)))
  expect_identical(p$frequency, 4)
  expect_identical(stats::as.ts(p), series)
  expect_identical(stats::as.ts(p[2:4]), stats::window(series, start = p$time[2],
                                                      end = p$time[4]))
  expect_identical(chain_parameters(fit(series)),
                   chain_parameters(fit(as.vector(series))))
  expect_identical(predict(fit(series), series), predict(fit(series), p))
  expect_identical(trans_counts(list(series, series)), trans_counts(paths(series, series)))
  timed <- transition_paths(series, NULL, 2L)$times[[1]]
  expect_identical(timed$time, p$time[-1L])
  expect_identical(timed$frequency, p$frequency)
  expect_identical(paths(p[2:4], stats::as.ts(p[2:4]))$time, p$time[2:4])
  expect_error(paths(p, stats::ts(as.vector(series), start = 2021, frequency = 4)),
               "same observation grid", fixed = TRUE)
  expect_error(stats::as.ts(p[c(1, 3)]), "steps must be consecutive", fixed = TRUE)
  expect_error(path(series, step = 1:5), "already supplies its index", fixed = TRUE)
  expect_error(fit(stats::ts(cbind(series, series))), "univariate ts", fixed = TRUE)
  p$time[3L] <- p$time[3L] + 0.1
  expect_error(fit(p), "must match the observation steps and frequency", fixed = TRUE)
})

test_that("time-specific tests use the shared time labels", {
  x <- as.matrix(expand.grid(first = c(1L, 2L), second = c(1L, 2L),
                             third = c(1L, 2L)))
  x <- x[rep(seq_len(nrow(x)), each = 10L), ]
  series <- lapply(seq_len(nrow(x)), function(i) stats::ts(x[i, ], start = 2020,
                                                         frequency = 4))
  panel <- paths(series)
  result <- test_const(panel)
  expect_identical(dimnames(result$observed)$time, c("2020.25", "2020.5"))
  expect_equal(result$statistic, test_const(x)$statistic)
  expect_equal(test_const(series)$observed, result$observed)
  expect_equal(test_homog(list(panel, panel))$statistic, c("X-squared" = 0))
})


test_that("saved list-backed paths can be converted and fitted", {
  first <- structure(list(states = c("a", "b", "a"), step = 0:2),
                     class = "markov_path")
  panel <- structure(list(rows = list(first), step = 0:2),
                     class = "markov_paths")
  indexed <- as.path(first)
  expect_s3_class(indexed, "MarkovPath")
  expect_identical(indexed$step, 0:2)
  expect_identical(paths(panel)[[1L]], indexed)
  expect_identical(chain_parameters(fit(panel)), chain_parameters(fit(indexed)))
})
