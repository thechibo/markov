#' @srrstats {G5.6} Simulated paths from a known chain recover its transition
#'   matrix and stationary distribution.
#' @srrstats {G5.6a} Recovery uses an explicit absolute error margin of 0.02.
#' @srrstats {G5.6b} The recovery test uses three fixed random seeds.
#' @srrstats {G5.9} The recovery test checks sensitivity to simulation seeds.
#' @srrstats {G5.9b} The fitted probabilities stay within the same margin
#'   around the generating probabilities for all three seeds.
test_that("fitting recovers a known two-state chain across seeds", {
  P <- rbind(a = c(a = 0.8, b = 0.2), b = c(a = 0.3, b = 0.7))
  model <- MarkovChain(c(a = 0.6, b = 0.4), P)
  for (seed in c(104L, 205L, 306L)) {
    set.seed(seed)
    estimated <- fit(sim(20001L, model), states = c("a", "b"))
    expect_lt(max(abs(estimated$P - P)), 0.02)
    expect_lt(max(abs(stat(estimated) - c(0.6, 0.4))), 0.02)
  }
})

#' @srrstats {G5.8} Fit tests exercise invalid lengths, unsupported data
#'   shapes, missing observations and degenerate state sequences.
#' @srrstats {G5.8a} Fit tests reject paths with no observations.
#' @srrstats {G5.8b} Fit tests reject unsupported trajectory containers.
#' @srrstats {G5.8c} Fit tests include missing observations and one-state
#'   chains with identical observations.
#' @srrstats {G5.8d} Higher-order fit tests reject paths too short for the
#'   requested order.
test_that("fit() rejects invalid observation sequences", {
  expect_error(
    fit(1),
    "length >= 2"
  )
  expect_error(
    suppressMessages(fit(c("a", NA_character_))),
    "two observed states in the same path"
  )
  for (x in list(array(1:4, 4), matrix(list("a", "b"), 1))) {
    expect_error(fit(x), "must be an atomic vector")
  }
  expect_error(fit(list("a", "b")), "within-path transition")
  for (x in list(c("a", ""), factor(c("", "a")))) {
    expect_error(fit(x), "State labels in `x` must be .*non-empty")
  }
})

test_that("counts and fits pool unequal paths on a declared state space", {
  paths <- list(c("b", "a", "a"), factor(c("a", "b")), "c")
  states <- c("c", "a", "b", "d")
  expected <- matrix(0L, 4, 4, dimnames = list(states, states))
  expected["a", c("a", "b")] <- 1L
  expected["b", "a"] <- 1L
  expect_identical(trans_counts(paths, states), expected)
  expect_warning(chain <- fit(paths, states = states), "absorbing states: c, d")
  expect_equal(as.numeric(chain$a), c(1/3, 1/3, 1/3, 0))
  expect_equal(as.numeric(chain$P["a", ]), c(0, 0.5, 0.5, 0))
  expect_equal(as.numeric(chain$P["d", ]), c(0, 0, 0, 1))
  expect_equal(sum(trans_counts(list("a", "b"))), 0)
  expect_error(trans_counts(paths, states[-1L]), "every observed state")
  expect_error(trans_counts(list(c("a", "b"), character())), "nonempty")
  expect_error(trans_counts(list(c(1, 2), "1")), "same state type")
  expect_error(suppressWarnings(fit(paths, "stationary", states)), "unique")
})

test_that("list counts preserve numeric identity and shared ordered levels", {
  states <- c(1, 1 + 1e-15, 2)
  counts <- trans_counts(list(states[c(1, 2, 1)], states[c(2, 1)]),
                         states = rev(states))
  expect_equal(as.numeric(rownames(counts)), rev(states), tolerance = 0)
  expect_equal(counts[3, 2], 1)
  expect_equal(counts[2, 3], 2)
  ordered_paths <- list(ordered(c("b", "a"), c("a", "b")),
                        ordered(c("a", "b", "b"), c("a", "b")))
  expect_identical(rownames(trans_counts(ordered_paths)), c("a", "b"))
})

test_that("higher-order fits pool departures and initial histories separately", {
  paths <- list(c("a", "b", "a", "b", "b", "a"), c("b", "a", "b", "a"),
                c("b", "b"), c("b", "b"))
  histories <- c("a-b", "b-a", "b-b")
  expected <- matrix(c(0L, 2L, 1L,
                       2L, 0L, 0L,
                       0L, 1L, 0L), 3, byrow = TRUE,
                     dimnames = list(histories, histories))
  expect_identical(trans_counts(paths, order = 2L), expected)
  expect_identical(trans_counts(paths, states = c("c", "b", "a"), order = 2L),
                   expected)
  x <- fit(paths, order = 2L)
  expect_true(is.MarkovChain(x))
  expect_identical(attr(x, "order"), 2L)
  expect_equal(as.numeric(x$a), c(0.25, 0.25, 0.5))
  expect_equal(as.numeric(x$P), as.numeric(expected / rowSums(expected)))
  expect_equal(as.numeric(fit(paths, init = "uniform", order = 2L)$a),
               rep(1 / 3, 3))
  expect_equal(as.numeric(fit(paths, init = "stationary", order = 2L)$a),
               c(3 / 7, 3 / 7, 1 / 7))
})

test_that("higher-order counting handles short paths and terminal histories", {
  counts <- trans_counts(c("a", "b", "c"), order = 2L)
  expect_identical(as.numeric(counts), c(0, 0, 1, 0))
  expect_error(fit(c("a", "b", "c"), order = 2L),
               "No observed departures from histories: .*b-c")
  expect_equal(sum(trans_counts(c("a", "b"), order = 2L)), 0)
  expect_error(fit(c("a", "b"), order = 2L), "At least one within-path transition")
  expect_error(fit(list(c("a", "b", "a"), "a"), order = 2L),
               "at least 2 observations.*Too short: 2")
  expect_error(trans_counts(c("a-b", "b"), order = 2L),
               "Original state labels cannot contain '-'")
  expect_error(fit(c("a", "b", "a"), states = c("a", "b", "c-d"), order = 2L),
               "Original state labels cannot contain '-'")
  expect_error(trans_counts(c("a", "b"), order = 0L), "positive integer")
  expect_identical(trans_counts(c("a-b", "b"), order = 1L),
                   trans_counts(c("a-b", "b")))
})

test_that("higher-order fitted chains simulate and refit at the same order", {
  path <- c("a", "b", "c", "a", "b", "c")
  x <- fit(path, order = 3L)
  actual <- sim(length(path), x, n = 3)
  expect_identical(path_state_matrix(actual), matrix(rep(path, each = 3), 3))
  refitted <- fit(actual, order = 3L)
  expect_identical(refitted$P, x$P)
  expect_identical(refitted$a, x$a)
  parallel_fit <- fit_parallel(x, identity, k = 1L, m = 6, n_workers = 1L)
  expect_s3_class(parallel_fit, "FittedMarkovChain")
  expect_identical(chain_parameters(parallel_fit), chain_parameters(x))
  expect_identical(as.character(parallel_fit$data), path)
  expect_equal(nobs(parallel_fit), 3L)
  expect_error(fit_parallel(x, identity, k = 1L, m = 3), ">= 4")
})

test_that("fit pools paths without between-path transitions", {
  x <- rbind(c("b", "a", "a"), c("a", "b", "b"), c("a", "a", "b"))
  fitted <- fit(x)
  expect_equal(as.numeric(fitted$a), c(1 / 3, 2 / 3))
  expect_equal(rownames(fitted$P), c("b", "a"))
  expect_equal(unname(unclass(fitted$P)), matrix(0.5, 2, 2))
  expect_equal(as.numeric(fit(x, "uniform")$a), c(0.5, 0.5))
  expect_equal(as.numeric(fit(x, "stationary")$a), c(0.5, 0.5))
  expect_equal(chain_parameters(fit(matrix(x[1, ], nrow = 1))),
               chain_parameters(fit(x[1, ])))
  expect_equal(fit(matrix(1, 3, 4))$a, StochVec(c("1" = 1)))
  expect_warning(terminal <- fit(rbind(c(10, 20), c(10, 20))), "absorbing")
  expect_equal(as.numeric(terminal$a), c(1, 0))
  expect_equal(unname(unclass(terminal$P)), matrix(c(0, 1, 0, 1), 2, byrow = TRUE))
  close <- c(1, 1 + 1e-15)
  expect_equal(nrow(fit(rbind(close, rev(close)))$P), 2L)
})

test_that("trajectory matrices are validated without coercion", {
  x <- matrix(c("a", "b", "b", "a"), 2)
  expect_identical(validate_trajectories(x), x)
  f <- factor(c("a", "b"))
  expect_identical(validate_trajectories(f), f)
  for (bad in list(matrix(numeric(), 0, 3), matrix(1, 3, 1), matrix(1, 2, 0))) {
    expect_error(fit(bad), "at least one row and two columns")
  }
  expect_error(trans_counts(matrix(c(1, NA, 2, 1), 2)), "NA values")
  expect_error(fit(matrix(list(1, 2, 1, 2), 2)), "atomic vector")
  expect_error(fit(array(1, c(2, 2, 2))), "atomic vector")
})

test_that("fit() requires exactly one valid init value", {
  invalid <- list(
    "invalid", "r", NULL, NA_character_, c("realized", "uniform"),
    c("realized", "uniform", "stationary")
  )
  for (init in invalid) {
    expect_error(fit(c("a", "b"), init = init), "`init` must be one of")
  }
})

test_that("fit() accepts and aligns supplied initial probabilities", {
  x <- list(c("a", "b", "a", "b"), c("b", "a", "b"))
  baseline <- fit(x)
  for (initial in list(c(0.25, 0.75), c(b = 0.75, a = 0.25),
                       StochVec(c(a = 0.25, b = 0.75)))) {
    model <- fit(x, init = initial)
    expect_equal(model$a, StochVec(c(a = 0.25, b = 0.75)))
    expect_identical(model$P, baseline$P)
  }

  history_fit <- fit(x, order = 2L, init = c("b-a" = 0.8, "a-b" = 0.2))
  expect_equal(history_fit$a, fit(x, order = 2L, init = c(0.2, 0.8))$a)
  expect_equal(as.numeric(history_fit$a), c(0.2, 0.8))

  for (initial in list(1, matrix(c(0.25, 0.75)), c(0.2, 0.2),
                       c(1.5, -0.5), c(NA_real_, 1), c(Inf, 0),
                       c(a = 0.25, z = 0.75), c(a = 0.25, a = 0.75))) {
    expect_error(fit(x, init = initial))
  }
})

test_that("fit() estimates numeric transitions and sorts states", {
  x <- c(2, 1, 2, 2, 1)
  expected_P <- matrix(c(0, 1, 2/3, 1/3), nrow = 2, byrow = TRUE,
                       dimnames = list(c("1", "2"), c("1", "2")))
  expected_a <- c("1" = 0, "2" = 1)
  expected <- MarkovChain(a = expected_a, P = expected_P)
  observed <- fit(x)
  expect_equal(chain_parameters(observed), chain_parameters(expected), tolerance = 1e-12)
})


test_that("fit() distinguishes numeric states with colliding printed labels", {
  for (states in list(c(1, 1 + 1e-15), c(1e10, 1e10 + 1e-5))) {
    x <- states[c(2, 1, 2, 1)]
    for (init in c("realized", "uniform", "stationary")) {
      observed <- fit(x, init = init)
      expect_equal(as.numeric(rownames(observed$P)), states, tolerance = 0)
      expect_identical(anyDuplicated(rownames(observed$P)), 0L)
      expect_identical(names(observed$a), rownames(observed$P))
      expect_equal(unname(unclass(observed$P)), matrix(c(0, 1, 1, 0), 2))
      expected_a <- if (init == "realized") c(0, 1) else c(0.5, 0.5)
      expect_equal(as.numeric(observed$a), expected_a)
    }
    expect_warning(terminal <- fit(states[c(1, 1, 2)]), "absorbing states")
    expect_equal(unname(unclass(terminal$P)),
                 matrix(c(0.5, 0.5, 0, 1), 2, byrow = TRUE))
  }
})

test_that("fit() preserves first-appearance order for character states", {
  x <- c("b", "a", "b", "a")
  expected_P <- matrix(c(0, 1, 1, 0), nrow = 2, byrow = TRUE,
                       dimnames = list(c("b", "a"), c("b", "a")))
  expected_a <- c("b" = 0.5, "a" = 0.5)
  expected <- MarkovChain(a = expected_a, P = expected_P)
  observed <- fit(x, init = "uniform")
  expect_equal(chain_parameters(observed), chain_parameters(expected), tolerance = 1e-12)
})

test_that("fit() preserves first-appearance order for unordered factors", {
  x <- factor(c("b", "a", "b", "a"), levels = c("a", "b"))
  expected_P <- matrix(c(0, 1, 1, 0), nrow = 2, byrow = TRUE,
                       dimnames = list(c("b", "a"), c("b", "a")))
  expected_a <- c("b" = 1, "a" = 0)
  expected <- MarkovChain(a = expected_a, P = expected_P)
  observed <- fit(x)
  expect_equal(chain_parameters(observed), chain_parameters(expected), tolerance = 1e-12)
})

test_that("fit() sorts ordered-factor states", {
  x <- ordered(c("medium", "low", "high", "medium"),
               levels = c("low", "medium", "high"))
  expected_P <- matrix(
    c(0, 0, 1, 1, 0, 0, 0, 1, 0), nrow = 3, byrow = TRUE,
    dimnames = list(c("low", "medium", "high"), c("low", "medium", "high")))
  expected_a <- c("low" = 0, "medium" = 1, "high"   = 0)
  expected <- MarkovChain(a = expected_a, P = expected_P)
  observed <- fit(x)
  expect_equal(observed$a, expected$a, tolerance = 1e-12)
  expect_equal(observed$P, expected$P, tolerance = 1e-12)
  expect_output(print(observed), "States (3): high > medium > low", fixed = TRUE)
})

test_that("fit() treats states with no outgoing observations as absorbing", {
  x <- c("a", "a", "b")
  expected_P <- matrix(c(0.5, 0.5, 0, 1), nrow = 2, byrow = TRUE,
                       dimnames = list(c("a", "b"), c("a", "b")))
  expected_a <- c("a" = 1, "b" = 0)
  expected <- MarkovChain(a = expected_a, P = expected_P)

  expect_warning(observed <- fit(x), "absorbing states: b")
  expect_equal(chain_parameters(observed), chain_parameters(expected), tolerance = 1e-12)
})

test_that("fit() makes terminal-only numeric states absorbing by position", {
  for (terminal in c(20, 0, -5, 0.5)) {
    labels <- as.character(c(10, terminal))
    expected_P <- matrix(c(0.5, 0.5, 0, 1), nrow = 2, byrow = TRUE,
                         dimnames = list(labels, labels))
    expected_a <- setNames(c(1, 0), labels)
    state_order <- order(c(10, terminal))
    expected <- MarkovChain(
      a = expected_a[state_order],
      P = expected_P[state_order, state_order]
    )

    expect_warning(
      observed <- fit(c(10, 10, terminal)),
      paste("absorbing states:", terminal),
      fixed = TRUE
    )
    expect_equal(chain_parameters(observed), chain_parameters(expected), tolerance = 1e-12,
                 info = paste("Terminal state:", terminal))
  }
})

test_that("fit() estimates correctly the stationary distribution", {
  # The empirical transition matrix is:
  #       a   b
  #   a   0   1
  #   b 2/3 1/3
  # Its stationary distribution is (0.4, 0.6).
  x <- c("a", "b", "a", "b", "b", "a")
  expected_P <- matrix(c(0, 1, 2/3, 1/3), nrow = 2, byrow = TRUE,
                       dimnames = list(c("a", "b"), c("a", "b")))
  expected_a <- c("a" = 0.4, "b" = 0.6)
  expected <- MarkovChain(a = expected_a, P = expected_P)
  observed <- fit(x, init = "stationary")
  expect_equal(chain_parameters(observed), chain_parameters(expected), tolerance = 1e-12)
})

test_that("all initialization choices agree for a one-state chain", {
  x <- rep("a", 4)
  expected <- MarkovChain(
    a = c("a" = 1),
    P = matrix(1, nrow = 1, ncol = 1, dimnames = list("a", "a")))
  expect_equal(chain_parameters(fit(x, init = "realized")), chain_parameters(expected))
  expect_equal(chain_parameters(fit(x, init = "uniform")), chain_parameters(expected))
  expect_equal(chain_parameters(fit(x, init = "stationary")), chain_parameters(expected))
})
test_that("fitting rejects invalid alphabets", {
  expect_error(fit(c("a", "b"), states = c("a", "a", "b")), "distinct, non-missing")
  expect_error(fit(c("a", "b"), states = c("", "a", "b")), "distinct, nonempty labels")
})

test_that("trajectory entry points distinguish undefined numeric states from labels", {
  for (bad in c(NaN, Inf, -Inf)) {
    x <- c(1, bad, 2)
    message <- "`x` cannot contain NaN, Inf, or -Inf as state values."
    expect_error(fit(x), message, fixed = TRUE)
    expect_error(trans_counts(matrix(x, nrow = 1L)), message, fixed = TRUE)
    expect_error(fit(list(c(1, 2), x)), message, fixed = TRUE)
    expect_error(fit(c(1, 2, 1), states = c(1, 2, bad)),
                 "`states` cannot contain NaN, Inf, or -Inf as state values.",
                 fixed = TRUE)
    expect_error(test_prob(x, ij = c(1, 2), p0 = 0.5), message, fixed = TRUE)
  }
  x <- c("Inf", "NaN", "-Inf", "Inf")
  expect_identical(get_state_names(fit(x)), unique(x))
  expect_error(trans_counts(c(1, NA_real_, 2)), "`x` contains NA values.", fixed = TRUE)
  observed <- c(1, 1, 2, 2, 1)
  expect_error(predict(fit(observed), c(1, Inf)),
               "`newdata` cannot contain NaN, Inf, or -Inf as state values.",
               fixed = TRUE)
  expect_error(test_prob(observed, ij = c(1, -Inf), p0 = 0.5),
               "`ij` cannot contain NaN, Inf, or -Inf as state values.",
               fixed = TRUE)
  expect_error(sojourn_summary(observed, state = NaN),
               "`state` cannot contain NaN, Inf, or -Inf as state values.",
               fixed = TRUE)
  expect_warning(fit(c(1, 2)),
                 "absorbing states: 2", fixed = TRUE)
})
