test_that("test_prob returns a standard htest with correct transition counts", {
  x <- rep(c("a", "a", "b", "a", "b", "b"), 20)
  result <- test_prob(x, c("a", "b"), 0.5)
  expect_s3_class(result, "htest")
  expect_equal(result$observed, c(to_j = 40, other = 20))
  expect_equal(result$expected, c(to_j = 30, other = 30))
  expect_equal(result$estimate, c("p[a, b]" = 2 / 3))
  expect_equal(result$null.value, c("p[a, b]" = 0.5))
  expect_equal(result$statistic, c("X-squared" = 20 / 3))
  expect_equal(result$parameter, c(df = 1))
  expect_equal(result$p.value, pchisq(20 / 3, 1, lower.tail = FALSE))
  expect_identical(result$alternative, "two.sided")
  expect_identical(result$data.name, "x")
  expect_output(print(result), "Anderson-Goodman")
  reference <- prop.test(40, 60, p = 0.5, correct = FALSE)
  expect_equal(result$statistic, reference$statistic)
  expect_equal(result$p.value, reference$p.value)
})

test_that("test_prob aggregates all other destinations and excludes final origins", {
  x <- rep(c("a", "b", "a", "c", "a", "a"), 20)
  result <- test_prob(x, c("a", "b"), 0.3)
  expect_equal(result$observed, c(to_j = 20, other = 59))
  reference <- chisq.test(c(20, 59), p = c(0.3, 0.7))
  expect_equal(result$statistic, reference$statistic)
  self <- test_prob(x, c("a", "a"), 0.5)
  expect_equal(self$observed, c(to_j = 39, other = 40))
  expect_error(test_prob(c("a", "a", "b"), c("b", "a"), 0.5),
               "no observed departures")
})

test_that("test_prob matches state values and supports factors and numeric states", {
  x <- rep(c(10, 10, 20, 10, 20, 20), 20)
  result <- test_prob(x, c(10, 20), 0.5)
  expect_equal(unname(result$estimate), 2 / 3)
  expect_error(test_prob(x, c(1, 2), 0.5), "states observed")
  expect_equal(test_prob(factor(x), factor(c(10, 20)), 0.5)$statistic,
               result$statistic)
  close <- c(1, 1 + 1e-15)
  y <- rep(close[c(1, 1, 2, 1, 2, 2)], 20)
  expect_equal(test_prob(y, close, 0.5)$statistic, result$statistic)
  expect_equal(test_prob(rep("a", 21), c("a", "a"), 0.5)$statistic,
               c("X-squared" = 20))
})

test_that("test_prob validates trajectories, pairs and null probabilities", {
  x <- rep(c("a", "b"), 20)
  for (bad in list(NULL, 1)) {
    expect_error(test_prob(bad, c("a", "b"), 0.5), "length >= 2")
  }
  for (bad in list(list("a", "b"), array(x, c(2, 2, 10)))) {
    expect_error(test_prob(bad, c("a", "b"), 0.5), "atomic vector")
  }
  expect_error(test_prob(c("a", NA), c("a", "b"), 0.5), "NA values")
  for (bad in list(NULL, "a", c("a", "b", "a"), c("a", NA),
                   list("a", "b"), matrix(c("a", "b")))) {
    expect_error(test_prob(x, bad, 0.5), "exactly two")
  }
  expect_error(test_prob(x, c("a", "c"), 0.5), "states observed")
  for (bad in list(NULL, NA_real_, NaN, Inf, -0.1, 1.1, "0.5", TRUE,
                   c(0.2, 0.3), matrix(0.5), 0.5 + 0i)) {
    expect_error(test_prob(x, c("a", "b"), bad), "probability")
  }
  contradiction <- test_prob(x, c("a", "b"), 0)
  expect_equal(contradiction$statistic, c("X-squared" = Inf))
  expect_equal(contradiction$parameter, c(df = 0))
  expect_equal(contradiction$p.value, 0)
  expect_equal(test_prob(x, c("a", "b"), 1)$p.value, 1)
  expect_equal(test_prob(x, c("a", "a"), 1)$p.value, 0)
  expect_warning(result <- test_prob(c("a", "b", "a"), c("a", "b"), 0.5),
                 "expected counts below 5")
  expect_true(is.finite(result$p.value))
})

test_that("test_prob pools only within-path transitions", {
  paths <- rbind(c("a", "a", "b"), c("b", "a", "b"))
  x <- paths[rep(1:2, each = 20), ]
  result <- test_prob(x, c("a", "b"), 0.5)
  expect_equal(result$observed, c(to_j = 40, other = 20))
  expect_equal(result$statistic, prop.test(40, 60, p = 0.5, correct = FALSE)$statistic)
  y <- rep(c("a", "a", "b", "a", "b", "b"), 20)
  expect_equal(test_prob(matrix(y, 1), c("a", "b"), 0.5)$statistic,
               test_prob(y, c("a", "b"), 0.5)$statistic)
  expect_error(test_prob(matrix("a", 2, 1), c("a", "a"), 0.5), "two columns")
})

test_that("test_prob jointly tests partial rows and pools unspecified destinations", {
  states <- letters[1:4]
  paths <- list(rep(c("a", "a", "b", "a"), 20), rep(c("a", "c", "b", "d"), 15))
  p0 <- matrix(NA_real_, 4, 4, dimnames = list(states, states))
  p0["a", c("b", "c")] <- c(0.3, 0.2)
  p0["b", "a"] <- 0.5
  result <- test_prob(paths, p0 = p0[, rev(states)])
  a <- stats::chisq.test(c(20, 15, 39), p = c(0.3, 0.2, 0.5))
  b <- stats::chisq.test(c(20, 15), p = c(0.5, 0.5))
  expect_s3_class(result, "htest")
  expect_equal(result$observed, list(a = c(b = 20, c = 15, other = 39),
                                    b = c(a = 20, other = 15)))
  expect_equal(result$expected$a, c(b = 22.2, c = 14.8, other = 37))
  expect_equal(result$statistic, a$statistic + b$statistic)
  expect_equal(result$parameter, c(df = 3))
  expected_p <- pchisq(a$statistic + b$statistic, df = 3, lower.tail = FALSE)
  expect_equal(result$p.value, unname(expected_p))

  single <- p0
  single[,] <- NA
  single["a", "b"] <- 0.3
  expect_equal(test_prob(paths[[1]], p0 = single)$statistic,
               test_prob(paths[[1]], c("a", "b"), 0.3)$statistic)
})

test_that("test_prob tests a full matrix against separate row multinomials", {
  states <- c("a", "b", "c")
  paths <- as.matrix(expand.grid(from = states, to = states))
  counts <- matrix(c(26, 18, 19, 19, 23, 17, 15, 19, 24), 3,
                   dimnames = list(states, states))
  p0 <- matrix(c(0.4, 0.3, 0.3, 0.3, 0.4, 0.3, 0.3, 0.3, 0.4), 3,
               dimnames = list(states, states))
  result <- test_prob(paths[rep(seq_len(nrow(paths)), counts), ], p0 = p0)
  reference <- lapply(states, function(i) stats::chisq.test(counts[i, ], p = p0[i, ]))
  expect_equal(result$statistic, Reduce(`+`, lapply(reference, `[[`, "statistic")))
  expect_equal(result$parameter, c(df = 6))
  expect_equal(do.call(rbind, result$observed), counts)
  expect_equal(do.call(rbind, result$expected), rowSums(counts) * p0)
})

test_that("test_prob handles zero probabilities and unsampled rows", {
  states <- c("other", "b", "c")
  p0 <- matrix(NA_real_, 3, 3, dimnames = list(states, states))
  p0["other", c("other", "b")] <- c(0.5, 0.5)
  p0["c", ] <- c(0.25, 0.25, 0.5)
  x <- rep(c("other", "other", "b"), 20)
  result <- test_prob(x, p0 = p0)
  expect_equal(result$expected$other, c(other = 20, b = 20, other.1 = 0))
  expect_equal(result$expected$c, c(other = 0, b = 0, c = 0))
  expect_equal(result$parameter, c(df = 1))
  expect_equal(result$p.value, 1)
  expect_equal(test_prob(c(x, "other", "c"), p0 = p0)$p.value, 0)
  empty <- p0
  empty[] <- NA
  expect_error(test_prob(x, p0 = empty), "specify at least one")
  p0["other", ] <- NA
  expect_error(test_prob(x, p0 = p0), "No tested state has observed departures")
})

test_that("test_prob validates matrix names and row probability constraints", {
  x <- rep(c("a", "b"), 20)
  states <- c("a", "b")
  p0 <- matrix(0.5, 2, 2, dimnames = list(states, states))
  expect_error(test_prob(x, p0 = unname(p0)), "matching, unique state names")
  expect_error(test_prob(c(x, "c"), p0 = p0), "every observed state")
  expect_error(test_prob(x, p0 = p0 * 0.8), "must sum to one")
  p0[1, 1] <- NaN
  expect_error(test_prob(x, p0 = p0), "probabilities in")
  p0[1, 1] <- 1.1
  expect_error(test_prob(x, p0 = p0), "probabilities in")
  three <- matrix(NA_real_, 3, 3, dimnames = list(letters[1:3], letters[1:3]))
  three[1, 1:2] <- c(0.6, 0.5)
  expect_error(test_prob(x, p0 = three), "must sum to at most one")
})

test_that("test_const agrees with independent contingency-table calculations", {
  paths <- as.matrix(expand.grid(c("a", "b"), c("a", "b"), c("a", "b")))
  x <- paths[rep(1:8, times = c(12, 24, 36, 48, 60, 72, 84, 96)), ]
  result <- test_const(x)
  references <- lapply(c("a", "b"), function(state) {
    counts <- rbind(table(factor(x[x[, 1] == state, 2], levels = c("a", "b"))),
                    table(factor(x[x[, 2] == state, 3], levels = c("a", "b"))))
    chisq.test(counts, correct = FALSE)
  })
  expected_stat <- sum(vapply(references, function(z) unname(z$statistic), numeric(1)))
  expect_s3_class(result, "htest")
  expect_equal(unname(result$statistic), expected_stat)
  expect_equal(result$parameter, c(df = 2))
  expect_equal(result$p.value, pchisq(expected_stat, 2, lower.tail = FALSE))
  expect_equal(sum(result$observed), nrow(x) * 2)
  expect_equal(unname(rowSums(result$estimate)), c(1, 1))
  expect_equal(unname(result$estimate), unname(unclass(fit(x)$P)))
  expect_equal(result$expected[1, , ], t(unname(references[[1]]$expected)),
               ignore_attr = TRUE)
  expect_identical(result$data.name, "x")
  expect_output(print(result), "Anderson-Goodman")
  expect_equal(test_const(x[nrow(x):1, ])$statistic, result$statistic)
  balanced <- paths[rep(1:8, each = 20), ]
  expect_equal(test_const(balanced)$statistic, c("X-squared" = 0))
  expect_equal(test_const(balanced)$p.value, 1)
  # Four states and three transition times exercise non-binary dimensions.
  four <- as.matrix(expand.grid(1:4, 1:4, 1:4, 1:4))
  expect_equal(test_const(four)$parameter, c(df = 24))
  expect_equal(test_const(four)$statistic, c("X-squared" = 0))
})

test_that("test_const handles invalid inputs and inadequate counts explicitly", {
  for (bad in list(c("a", "b", "a"), matrix(1:3, 1), matrix(1:4, 2))) {
    expect_error(test_const(bad), "at least two paths and three observation times")
  }
  expect_error(test_const(matrix(1, 4, 3)), "two observed states")
  expect_error(test_const(rbind(c(1, 2, 1), c(1, 2, 1))), "positive origin counts")
  expect_error(test_const(rbind(c(1, 2, 1), c(2, 1, 2))), "positive pooled counts")
  expect_error(test_const(matrix(c(NA, rep(1, 5)), 2)), "NA values")
  expect_error(test_const(list(1, 2)), "atomic vector")
  paths <- as.matrix(expand.grid(1:2, 1:2, 1:2))
  expect_warning(result <- test_const(paths), "expected counts below 5")
  expect_equal(result$p.value, 1)
})

test_that("test_const jointly tests selected entries using a pooled complement", {
  states <- letters[1:4]
  paths <- as.matrix(expand.grid(states, states, states))
  x <- paths[rep(seq_len(nrow(paths)), seq_len(nrow(paths)) + 15L), ]
  pairs <- rbind(c("b", "d"), c("a", "c"), c("a", "b"))
  observed <- function(from, destinations) {
    counts <- vapply(seq_len(ncol(x) - 1L), function(time) {
      arrivals <- x[x[, time] == from, time + 1L]
      keep <- vapply(destinations, function(to) sum(arrivals == to), integer(1))
      c(keep, other = length(arrivals) - sum(keep))
    }, integer(length(destinations) + 1L))
    dimnames(counts) <- list(to = c(destinations, "other"), time = c("1", "2"))
    counts
  }
  result <- test_const(x, ij = pairs)
  a <- observed("a", c("b", "c"))
  b <- observed("b", "d")
  a_test <- stats::chisq.test(a, correct = FALSE)
  b_test <- stats::chisq.test(b, correct = FALSE)
  expect_equal(result$observed, list(a = a, b = b))
  expect_equal(result$expected$a, a_test$expected)
  expect_equal(result$estimate$b, rowSums(b) / sum(b))
  expect_equal(result$statistic, a_test$statistic + b_test$statistic)
  expect_equal(result$parameter, c(df = 3))
  expect_equal(test_const(x, c("b", "d"))$statistic, b_test$statistic)

  full_pairs <- as.matrix(expand.grid(states, states))
  full <- test_const(x)
  all_entries <- test_const(x, full_pairs)
  expect_equal(all_entries$parameter, full$parameter)
  expect_equal(all_entries$statistic, full$statistic)
  expect_equal(all_entries$p.value, full$p.value)
})

test_that("test_const only requires support for the tested categories", {
  x <- rbind(matrix("a", 20, 3), matrix(rep(c("a", "a", "b"), each = 20), 20))
  result <- test_const(x, c("a", "b"))
  expect_equal(unname(result$observed$a), matrix(c(0, 40, 20, 20), 2))
  expect_equal(result$parameter, c(df = 1))
  expect_error(test_const(x), "positive origin counts")
  expect_error(test_const(x, c("b", "a")), "positive origin counts")
  expect_error(test_const(x, c("a", "unknown")), "states observed")
  expect_error(test_const(x, c("a", NA)), "non-missing pairs")
  expect_error(test_const(x, matrix(c("a", "b"), 2)), "two-column matrix")
  expect_error(test_const(x, rbind(c("a", "b"), c("a", "b"))), "distinct transition pairs")
  empty_category <- rbind(matrix("a", 20, 3), matrix(rep(c("b", "b", "a"), each = 20), 20))
  expect_error(test_const(empty_category, c("a", "b")), "positive pooled counts")
})

test_that("test_order uses the Section 3.3 likelihood ratio and Pearson statistics", {
  paths <- rbind(c("a", "a", "a"), c("b", "a", "b"),
                 c("a", "b", "a"), c("b", "b", "b"))
  paths <- paths[rep(seq_len(nrow(paths)), each = 20L), ]
  lr <- test_order(paths)
  pearson <- test_order(paths, method = "pearson")
  expect_s3_class(lr, "htest")
  expect_equal(lr$statistic, c("G-squared" = 160 * log(2)))
  expect_equal(pearson$statistic, c("X-squared" = 80))
  expect_equal(lr$parameter, c(df = 2))
  expect_equal(log(lr$p.value), -80 * log(2))
  expect_equal(log(pearson$p.value), -40)
  expect_equal(lr$null.value, c(order = 1L))
  expect_equal(lr$order, 2L)
  expect_equal(lr$nobs, 80L)
})

test_that("test_order supports independence and nonadjacent orders", {
  x <- rep(c("b", "a"), 51L)
  independent <- test_order(x, order = 0)
  expect_equal(independent$parameter, c(df = 1))
  expect_equal(independent$nobs, 101L)
  selected <- select_order(x, max_order = 1)
  expect_equal(unname(independent$statistic), 2 * diff(selected$scores$logLik))

  histories <- as.matrix(expand.grid(rep(list(c("a", "b")), 3L)))
  paths <- lapply(seq_len(nrow(histories)), function(i) {
    c(histories[i, ], histories[i, 1L], if (i %% 2L) "a")
  })
  paths <- c(rep(paths, 20L), list("a", c("b", "b")))
  lr <- test_order(paths, order = 1L, alternative = 3L)
  scores <- select_order(paths, max_order = 3L)
  expect_equal(lr$nobs, 240L)
  expect_equal(lr$parameter, c(df = 6))
  expect_equal(unname(lr$statistic), 2 * diff(scores$scores$logLik[c(2L, 4L)]))
})

test_that("test_order handles null fits and reports sparse support", {
  all_paths <- as.matrix(expand.grid(rep(list(c("a", "b")), 3L)))
  balanced <- all_paths[rep(seq_len(nrow(all_paths)), each = 5L), ]
  expect_equal(test_order(balanced)$p.value, 1)
  expect_equal(test_order(balanced, method = "pearson")$p.value, 1)
  expect_warning(test_order(all_paths), "expected counts below 5")
  expect_error(test_order(rep(c("a", "b"), 10)), "positive departures")
  missing_outcome <- balanced[balanced[, 2L] == "b" | balanced[, 3L] == "a", ]
  expect_error(test_order(missing_outcome), "each null history")
  expect_error(test_order(balanced, states = c("a", "b", "c")), "positive departures")
  expect_error(test_order(c("a", "b")), "No outcomes")
  expect_error(test_order(rep("a", 4L)), "At least two states")
  expect_error(test_order(balanced, order = -1), "nonnegative integer")
  expect_error(test_order(balanced, alternative = 1), "greater than")
})
test_that("test_homog agrees with Pearson and likelihood-ratio contingency tests", {
  states <- c("a", "b", "c")
  pairs <- as.matrix(expand.grid(states, states))
  counts <- list(control = matrix(c(20, 10, 20, 10, 20, 30, 30, 20, 10), 3),
                 drug = matrix(c(15, 25, 30, 20, 15, 5, 10, 20, 10), 3),
                 placebo = matrix(c(22, 24, 25, 19, 8, 11, 15, 16, 27), 3))
  groups <- lapply(counts, function(n) pairs[rep(seq_len(nrow(pairs)), n), ])
  pearson <- test_homog(groups)
  lr <- test_homog(groups, method = "lr")
  tables <- lapply(seq_along(states), function(i) vapply(counts, function(n) n[i, ], numeric(3)))
  refs <- lapply(tables, stats::chisq.test, correct = FALSE)
  expected_lr <- sum(vapply(seq_along(tables), function(i) {
    n <- tables[[i]]
    2 * sum(n * log(n / refs[[i]]$expected))
  }, numeric(1)))
  expect_s3_class(pearson, "htest")
  expect_equal(pearson$parameter, c(df = 12))
  expect_equal(pearson$statistic, Reduce(`+`, lapply(refs, `[[`, "statistic")))
  expect_equal(lr$statistic, c("G-squared" = expected_lr))
  expect_equal(lr$p.value, pchisq(expected_lr, 12, lower.tail = FALSE))
  expect_equal(unname(pearson$expected$a), unname(refs[[1]]$expected))
  expect_identical(colnames(pearson$observed$a), names(counts))
  expect_equal(test_homog(groups, ij = pairs)$statistic, pearson$statistic)
})

test_that("test_homog conditions on departure histories and respects path boundaries", {
  paths <- as.matrix(expand.grid(rep(list(c("a", "b")), 3)))
  a <- paths[rep(1:8, c(20, 10, 15, 35, 25, 35, 30, 10)), ]
  b <- paths[rep(1:8, c(25, 30, 20, 10, 35, 10, 25, 30)), ]
  nested <- lapply(seq_len(nrow(b)), function(i) b[i, ])
  groups <- list(a, c(nested, list("a", c("b", "a"))))
  result <- test_homog(groups, order = 2)
  expect_equal(result$parameter, c(df = 4))
  expect_equal(sum(vapply(result$observed, sum, numeric(1))), nrow(a) + nrow(b))
  target <- test_homog(groups, order = 2, ij = c("a-b", "b"))
  # For history a-b, Equation (3.26) uses the pooled row probability.
  n <- c(45, 45)
  successes <- c(30, 25)
  pooled <- sum(successes) / sum(n)
  coefficient <- 1 / sum(1 / n)
  statistic <- coefficient * diff(successes / n)^2 / (pooled * (1 - pooled))
  expect_equal(target$statistic, c("X-squared" = statistic))
  expect_equal(target$parameter, c(df = 1))
  expect_equal(target$observed[["a-b"]]["b", ], setNames(successes, c("1", "2")))
})

test_that("test_homog checks support and handles zero observed cells", {
  path <- rep(c("a", "b"), 22)
  expect_error(test_homog(list(path)), "at least two groups")
  expect_error(test_homog(list(path, list())), "at least one path")
  expect_error(test_homog(list(path, list("a"))), "contribute at least one transition")
  expect_error(test_homog(list(path, path), order = 2), "every possible history")
  expect_error(test_homog(list(path, path)), "positive pooled counts")
  expect_error(test_homog(list(path, path), ij = c("b", "c")), "states observed")
  expect_error(test_homog(list(path, rep("b", 10)), ij = c("a", "b")),
               "positive departure counts")
  groups <- list(matrix(rep(c("a", "a"), each = 20), 20),
                 matrix(rep(c("a", "b"), each = 20), 20))
  expect_equal(test_homog(groups, ij = c("a", "b"), method = "lr")$statistic,
               c("G-squared" = 80 * log(2)))
  expect_warning(test_homog(lapply(groups, function(x) x[1:2, ]), ij = c("a", "b")),
                 "expected counts below 5")
})

test_that("test_homog accepts one trajectory per group and numeric state values", {
  states <- c(1, 1 + 1e-15)
  path <- rep(states[c(1, 1, 2, 2)], 30)
  groups <- list(path, path[-1L])
  result <- test_homog(groups, ij = states)
  counts <- unname(result$observed[[1L]])
  expect_equal(counts, matrix(c(30, 30, 30, 29), 2))
  expect_equal(result$statistic, stats::chisq.test(counts, correct = FALSE)$statistic)
  expect_equal(test_homog(list(path, path))$p.value, 1)
})
test_that("test_sojourn pools visits without crossing path boundaries", {
  paths <- list(c("a", "a", "b", "a", "b"),
                c("b", "a", "a", "a", "b", "a", "a"), "a")
  set.seed(42)
  result <- test_sojourn(paths, "a", R = 19)
  expect_s3_class(result, "htest")
  expect_identical(result$state, "a")
  expect_equal(result$nobs, 4)
  expect_equal(result$n_exits, 3)
  expect_equal(result$estimate, c("exit probability" = 3 / 7))
  expected <- 2 * max(abs(c(3 / 4, 3 / 8, 0) - (4 / 7)^(1:3)))
  expect_equal(result$statistic, c(D = expected))
  expect_true(result$p.value %in% (1:20 / 20))
})

test_that("test_sojourn matches an independent full-path bootstrap calculation", {
  paths <- list(c(1, 1, 2, 1, 2), c(2, 1, 1, 1, 2, 1, 1))
  model <- fit(paths)
  discrepancy <- function(paths) {
    runs <- lapply(paths, function(path) {
      runs <- rle(path)
      exits <- seq_along(runs$lengths) < length(runs$lengths)
      data.frame(time = (runs$lengths - !exits)[runs$values == "1"],
                 exit = exits[runs$values == "1"])
    })
    runs <- do.call(rbind, runs)
    if (!any(runs$exit)) return(0)
    prob <- sum(runs$exit) / sum(runs$time)
    ages <- seq_len(max(runs$time))
    hazard <- vapply(ages, function(age) {
      sum(runs$time == age & runs$exit) / sum(runs$time >= age)
    }, numeric(1))
    sqrt(sum(runs$time > 0)) *
      max(abs(cumprod(1 - hazard) - pgeom(ages - 1, prob, lower.tail = FALSE)))
  }
  set.seed(79)
  expected <- replicate(49, discrepancy(sim(c(5L, 7L), model, initial = c("1", "2"))))
  observed <- discrepancy(lapply(paths, as.character))
  set.seed(79)
  result <- test_sojourn(paths, 1, R = 49)
  expect_equal(unname(result$statistic), observed)
  expect_equal(result$p.value, (1 + sum(expected >= observed)) / 50)
})

test_that("test_sojourn handles vectors, matrix rows and a certain exit", {
  path <- c("a", "b", "a", "b")
  expect_equal(test_sojourn(path, "a", R = 3)$p.value, 1)
  paths <- rbind(path, rev(path))
  result <- test_sojourn(paths, "a", R = 3)
  expect_equal(result$estimate, c("exit probability" = 1))
  expect_equal(result$statistic, c(D = 0))
  expect_equal(result$p.value, 1)
  expect_equal(result$nobs, 3)
})

test_that("test_sojourn detects a fixed duration longer than one step", {
  path <- rep(c(rep("a", 4), "b"), 40)
  set.seed(105)
  result <- test_sojourn(path, "a", R = 39)
  expect_equal(result$estimate, c("exit probability" = 1 / 4))
  expect_equal(result$statistic, c(D = sqrt(40) * (1 - (3 / 4)^3)))
  expect_lte(result$p.value, 0.05)
})

test_that("test_sojourn checks its inputs and sparse state observations", {
  path <- c("a", "a", "b", "a", "b")
  expect_error(test_sojourn(path, c("a", "b")), "single observed state")
  expect_error(test_sojourn(path, NA), "single observed state")
  expect_error(test_sojourn(path, "c"), "observed in")
  expect_error(test_sojourn(c(1, 2, 1, 2), 1 + .Machine$double.eps),
               "observed in")
  expect_error(test_sojourn(path, "a", R = 1.5), "positive integer")
  expect_error(test_sojourn(c(path, NA), "a"), "NA")
  expect_error(test_sojourn(path, "b"), "two observed exits")
  expect_error(test_sojourn(rep("a", 5), "a"), "two observed exits")
  paths <- list(c("a", "a", "b"), c("a", "b"))
  expect_warning(result <- test_sojourn(paths, "a", R = 5),
                 "treating them as absorbing states")
  expect_equal(result$estimate, c("exit probability" = 2 / 3))
})

test_that("sojourn_summary gives run locations, destinations and survivor curves", {
  paths <- list(c("a", "a", "b", "a", "c"),
                c("b", "a", "a", "a", "b", "a", "a"), "a")
  result <- sojourn_summary(paths, "a")
  expect_identical(result$state, "a")
  expect_equal(result$exit_prob, 3 / 7)
  expect_equal(result$runs, data.frame(
    path = c(1L, 1L, 2L, 2L, 3L),
    start = c(1L, 4L, 2L, 6L, 1L),
    end = c(2L, 4L, 4L, 7L, 1L),
    duration = c(2L, 1L, 3L, 2L, 1L),
    exit_observed = c(TRUE, TRUE, TRUE, FALSE, FALSE),
    destination = c("b", "c", "b", NA, NA)
  ))
  expect_equal(result$curve, data.frame(
    age = 1:3,
    at_risk = c(4L, 2L, 1L),
    exits = c(1L, 1L, 1L),
    empirical_survivor = c(3 / 4, 3 / 8, 0),
    fitted_survivor = (4 / 7)^(1:3)
  ))
})

test_that("sojourn_summary provides the observed inputs to test_sojourn", {
  paths <- rbind(c("a", "b", "a"), c("a", "a", "b"))
  summary <- sojourn_summary(paths, "a")
  set.seed(42)
  tested <- test_sojourn(paths, "a", R = 5)
  expect_equal(unname(tested$estimate), summary$exit_prob)
  expect_equal(tested$nobs, summary$curve$at_risk[1L])
  expect_equal(tested$n_exits, sum(summary$curve$exits))
  with(summary$curve, {
    gap <- max(abs(empirical_survivor - fitted_survivor))
    expect_equal(unname(tested$statistic), sqrt(at_risk[1L]) * gap)
  })
})

test_that("sojourn_summary handles unobserved, censored, and certain exits", {
  result <- sojourn_summary(list("a", c("b", "a")), "a")
  expect_identical(result$exit_prob, NA_real_)
  expect_equal(nrow(result$curve), 0L)
  expect_equal(result$runs$duration, c(1L, 1L))
  expect_identical(result$runs$exit_observed, c(FALSE, FALSE))

  censored <- sojourn_summary(c("a", "a", "a"), "a")
  expect_equal(censored$exit_prob, 0)
  expect_equal(censored$curve$at_risk, c(1L, 1L))
  expect_equal(censored$curve$empirical_survivor, c(1, 1))
  expect_equal(censored$curve$fitted_survivor, c(1, 1))

  single_exit <- sojourn_summary(factor(c("a", "b")), "a")
  expect_equal(single_exit$exit_prob, 1)
  expect_equal(single_exit$curve$empirical_survivor, 0)
  expect_equal(single_exit$curve$fitted_survivor, 0)
})

test_that("sojourn_summary validates paths and selects numeric states exactly", {
  next_value <- 1 + .Machine$double.eps
  paths <- c(1, 1, next_value, 2)
  result <- sojourn_summary(paths, next_value)
  expect_identical(result$state, sprintf("%.17g", next_value))
  expect_equal(result$runs$start, 3L)
  expect_identical(result$runs$destination, "2")
  expect_error(sojourn_summary(c(1, 2), next_value), "observed in")
  expect_error(sojourn_summary(paths, c(1, 2)), "single observed state")
  expect_error(sojourn_summary(paths, NA), "single observed state")
  expect_error(sojourn_summary(c(paths, NA), 1), "NA")
})
test_that("homogeneity and order tests check minimum state and history support", {
  expect_error(test_homog(list(rep("a", 3L), rep("a", 3L))), "At least two states")
  expect_error(test_order(c("a", "b", "a"), order = 1L, alternative = 2L),
               "positive departures for every alternative history")
})
