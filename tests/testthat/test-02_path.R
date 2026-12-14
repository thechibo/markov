test_that("paths accept a vector or individual states and preserve labels", {
  expect_identical(path("a", "b", "a"), path(c("a", "b", "a")))
  numeric_path <- path(1L, 2, 1)
  expect_s3_class(numeric_path, "MarkovPath")
  expect_true(is.factor(numeric_path))
  expect_identical(numeric_path$states, c(1, 2, 1))
  x <- ordered(c("b", "a", "b"), levels = c("b", "a"))
  expect_identical(path(x[1], x[2], x[3])$states, x)
  expect_identical(chain_parameters(fit(path(x))), chain_parameters(fit(x)))
  expect_identical(path(path(x, step = -1:1))$step, -1:1)
  expect_identical(length(path("a")), 1L)
  expect_identical(path("a")$step, 1L)
  expect_error(path(), "Supply an unnamed state", fixed = TRUE)
  expect_error(path(c("a", "b"), "c"), "individual scalar states", fixed = TRUE)
  expect_error(path(factor("a"), factor("b")), "same levels", fixed = TRUE)
  expect_error(path(Inf, "a"), "cannot contain NaN, Inf, or -Inf", fixed = TRUE)
  expect_error(path(c("a", NA)), "nonmissing and nonempty", fixed = TRUE)
})

test_that("as.path assigns implicit steps and preserves explicit indices", {
  x <- c("a", "a", "b", "b", "a")
  expect_identical(as.path(x), path(x))
  indexed <- as.path(x, step = 0:4)
  expect_identical(as.path(indexed), indexed)
  expect_identical(as.path(indexed, step = 10:14)$step, 10:14)
  recorded <- stats::ts(c(1L, 1L, 2L, 2L, 1L), start = 2020, frequency = 4)
  expect_identical(as.path(recorded), path(recorded))
  expect_identical(stats::as.ts(as.path(recorded)), recorded)
  expect_error(as.path(recorded, step = 1:5), "already supplies its index", fixed = TRUE)
  incomplete <- as.path(c(NA_character_, "b"))
  expect_identical(incomplete$states, c(NA_character_, "b"))
  expect_error(trans_counts(incomplete), "contains NA", fixed = TRUE)
  expect_identical(predict(fit(x), incomplete), predict(fit(x), "b"))
})

test_that("trajectory consumers dispatch to a registered as.path method", {
  registerS3method("as.path", "markov_test_record", function(x, ...) {
    as.path(x$values, step = x$steps)
  }, envir = asNamespace("markov"))
  x <- structure(list(values = c("a", "a", "b", "b", "a"), steps = 0:4),
                 class = "markov_test_record")
  y <- as.path(x)
  model <- fit(x)
  expect_identical(path(x), y)
  expect_identical(chain_parameters(model), chain_parameters(fit(y)))
  expect_identical(trans_counts(list(x, y)), trans_counts(list(y, y)))
  expect_identical(logLik(model, paths = x, by_path = TRUE),
                   logLik(model, paths = y, by_path = TRUE))
  expect_identical(predict(model, x), predict(model, y))
  expect_identical(paths(record = x)[["record"]], y)
  x$steps[5L] <- 5L
  expect_error(plot_fit(model, x), "steps must be consecutive", fixed = TRUE)
  expect_error(boot_mc(x, R = 2L), "steps must be consecutive", fixed = TRUE)
})

test_that("subsets preserve steps and analyses detect gaps", {
  x <- path("a", "a", "b", "b", "a", step = 10:14)
  expect_identical(x[], x)
  expect_identical(x[2:4]$step, 11:13)
  expect_identical(x[-2]$step, c(10L, 12:14))
  expect_error(x[c(2, 1)], "strictly increasing", fixed = TRUE)
  expect_error(path("a", "b", step = c(1, 1)), "strictly increasing", fixed = TRUE)
  for (step in list(c(0, NA), c(0, 1.5), c(0, Inf), 1L, TRUE, c(0, 2^53))) {
    expect_error(path("a", "b", step = step), "one finite whole number per state",
                 fixed = TRUE)
  }
  expect_identical(trans_counts(path("a", "b", step = c(2147483647, 2147483648))),
                   trans_counts(c("a", "b")))
  model <- fit(x)
  gap <- x[-2]
  msg <- "Path steps must be consecutive for one-step analysis."
  expect_error(trans_counts(list(x, gap)), msg, fixed = TRUE)
  expect_error(logLik(model, paths = gap), msg, fixed = TRUE)
  expect_error(predict(model, gap), msg, fixed = TRUE)
  expect_error(boot_mc(gap, R = 2L), msg, fixed = TRUE)
  expect_error(test_prob(gap, ij = c("a", "b"), p0 = 0.5), msg, fixed = TRUE)
  expect_error(sojourn_summary(gap, state = "a"), msg, fixed = TRUE)
  expect_error(plot_fit(model, gap), msg, fixed = TRUE)
  x$step <- rev(x$step)
  expect_error(fit(x), "strictly increasing", fixed = TRUE)
})

test_that("independent paths retain boundaries and history end steps", {
  first <- path("a", "b", "a", step = 4:6)
  second <- path("b", "a", step = 4:5)
  paths <- list(first = first, second = second)
  reference <- list(first = first$states, second = second$states)
  counts <- trans_counts(paths)
  expect_equal(sum(counts), 3)
  expect_equal(counts["a", "b"], 1L)
  expect_equal(counts["b", "a"], 2L)
  expect_identical(chain_parameters(fit(paths)), chain_parameters(fit(reference)))
  expect_identical(trans_counts(list(first, second$states)), counts)
  expect_identical(transition_paths(paths, NULL, 2L)$steps, list(5:6, 5L))
  model <- fit(paths)
  expect_equal(logLik(model, paths = paths, by_path = TRUE),
               logLik(model, paths = reference, by_path = TRUE))
  expect_equal(logLik(model, paths = first, by_path = TRUE),
               logLik(model, paths = first$states, by_path = TRUE))
  expect_identical(predict(model, paths), predict(model, reference))
})

test_that("time-specific tests label indexed destinations and require alignment", {
  x <- as.matrix(expand.grid(first = c("a", "b"), second = c("a", "b"),
                             third = c("a", "b")))
  x <- x[rep(seq_len(nrow(x)), each = 10L), ]
  paths <- lapply(seq_len(nrow(x)), function(i) path(x[i, ], step = 8:10))
  result <- test_const(paths)
  expected <- test_const(x)
  expect_identical(dimnames(result$observed)$time, c("9", "10"))
  expect_equal(unname(result$observed), unname(expected$observed))
  expect_equal(result$statistic, expected$statistic)
  expect_equal(test_homog(list(paths, paths))$statistic, c("X-squared" = 0))
  paths[[1L]] <- path(paths[[1L]], step = 9:11)
  expect_error(test_const(paths), "must share the same observation steps", fixed = TRUE)
})
