test_that("likelihood conditions on starts and pools paths without joining them", {
  states <- c("b", "a")
  P <- matrix(c(0.7, 0.3, 0.2, 0.8), 2, byrow = TRUE,
              dimnames = list(states, states))
  x <- MarkovChain(c(b = 0, a = 1), P)
  paths <- list(c("b", "b", "a"), c("a", "b"), "b")
  expected <- 0.7 * 0.3 * 0.2
  expect_equal(as.numeric(stats::logLik(x, paths, start = 3)), log(0.3))
  score <- stats::logLik(x, paths = paths)
  expect_s3_class(score, "logLik")
  expect_equal(as.numeric(score), log(expected))
  expect_equal(attr(score, "df"), 2)
  expect_equal(attr(score, "nobs"), 3)
  expect_equal(stats::AIC(x, paths = paths), -2 * log(expected) + 4)
  expect_equal(stats::AIC(x, paths = paths, k = 1), -2 * log(expected) + 2)
  expect_equal(stats::BIC(x, paths = paths), -2 * log(expected) + 2 * log(3))
})

test_that("higher-order criteria compare the same scored observations", {
  path <- c("a", "b", "a", "b", "b", "a", "b", "a")
  low <- fit(path[-1])
  high <- fit(path, order = 2L)
  score <- 2 * log(2/3) + log(1/3)
  low_score <- 3 * log(3/4) + log(1/4)
  high_loglik <- stats::logLik(high, paths = path)
  expect_equal(as.numeric(high_loglik), score)
  expect_equal(as.numeric(stats::logLik(high, rbind(path, path))), 2 * score)
  expect_equal(attr(high_loglik, "df"), 4)
  expect_equal(attr(high_loglik, "nobs"), 6)
  expect_equal(as.numeric(stats::logLik(high, path, start = 4)),
               log(2/3) + log(1/3))
  expect_equal(stats::AIC(low, high, paths = path),
               data.frame(df = c(2, 4), AIC = -2 * c(low_score, score) + c(4, 8)))
  expect_equal(stats::BIC(low, high, paths = path),
               data.frame(df = c(2, 4), BIC = -2 * c(low_score, score) +
                            c(2, 4) * log(6)))
  expect_error(stats::BIC(low, high, paths = path, start = 2),
               "greater than the chain order")
})

test_that("likelihood handles empty windows and zero or missing history transitions", {
  x <- fit(c("a", "b", "a", "b"), order = 2L)
  expect_equal(as.numeric(stats::logLik(x, c("a", "b"))), 0)
  expect_equal(as.numeric(stats::logLik(x, c("a", "b", "a", "a"))), -Inf)
  expect_error(stats::logLik(x, c("a", "a", "b")), "starting history.*absent")
  expect_error(stats::logLik(x, c("a", "b", "c")), "every observed state")
  expect_error(stats::logLik(x, c("a", "b"), start = 1.5), "start.*positive integer")
  expect_error(stats::AIC(x, paths = c("a", "b")), "at least one scored")
  expect_equal(stats::BIC(x), stats::BIC(x, paths = x$data))

  states <- c("a-a", "a-b", "b-a", "b-b")
  P <- matrix(c(0.5, 0.5, 0, 0,
                0, 0, 1, 0,
                0.5, 0.5, 0, 0,
                0, 0, 1, 0), 4, byrow = TRUE,
              dimnames = list(states, states))
  full <- MarkovChain(setNames(rep(0.25, 4), states), P, order = 2L)
  expect_identical(as.numeric(stats::logLik(full, c("a", "b", "b", "a"))), -Inf)
})

test_that("the likelihood stays finite in log scale and stats methods stay separate", {
  x <- MarkovChain(c(1, 0), matrix(0.5, 2, 2))
  path <- rep("1", 2001)
  expect_equal(as.numeric(stats::logLik(x, path)), 2000 * log(0.5))
  expect_equal(stats::AIC(stats::lm(mpg ~ wt, data = mtcars)),
               stats::AIC(stats::logLik(stats::lm(mpg ~ wt, data = mtcars))))
})

test_that("order selection agrees with explicit fits and selects second order", {
  path <- rep(c("a", "a", "b", "b"), 20)
  selected <- select_order(path, max_order = 2L)
  models <- list(fit(path[-1L]), fit(path, order = 2L))
  expect_identical(selected$order, 2L)
  expect_identical(selected$criterion, "BIC")
  expect_equal(selected$start, 3L)
  expect_equal(selected$nobs, 78L)
  expect_equal(selected$scores$AIC[-1L],
               stats::AIC(models[[1L]], models[[2L]], paths = path)$AIC)
  expect_equal(selected$scores$BIC[-1L],
               stats::BIC(models[[1L]], models[[2L]], paths = path)$BIC)
  other <- select_order(path, max_order = 2L, criterion = "AIC")
  expect_identical(other$order, 2L)
  expect_identical(other$criterion, "AIC")
})

test_that("order selection minimizes the requested criterion", {
  paths <- rbind(c("a", "a"), c("a", "a"), c("a", "b"), c("b", "b"))
  expect_identical(select_order(paths, max_order = 1)$order, 1L)
  expect_identical(select_order(paths, max_order = 1, criterion = "AIC")$order, 0L)
})

test_that("order selection uses common outcomes from unequal independent paths", {
  paths <- list(c("a", "a", "b", "a"), c("b", "b", "b"), "c")
  selected <- select_order(paths, max_order = 2)
  expected <- c(log(1/3) + 2 * log(2/3), 2 * log(0.5), 0)
  expect_equal(selected$nobs, 3L)
  expect_equal(selected$scores$logLik, expected)
  expect_equal(selected$scores$df, c(2, 6, 18))

  shifted <- select_order(paths, max_order = 1, start = 4, states = letters[1:4])
  expect_equal(shifted$nobs, 1L)
  expect_equal(shifted$scores$df, c(3, 12))
  expect_equal(shifted$scores$logLik, c(0, 0))
  expect_identical(shifted$order, 0L)
})

test_that("integer pair grouping preserves first appearance and exact IDs", {
  hi <- .Machine$integer.max
  x <- c(hi, hi - 1L, hi, hi, NA_integer_, hi - 1L, NA_integer_)
  y <- c(hi, hi, hi - 1L, hi, 1L, hi, 1L)
  key <- paste(x, y, sep = ":")
  expect_identical(group_pairs(x, y), match(key, unique(key)))
})

test_that("order selection handles zero-order, ties, and invalid windows", {
  paths <- rbind(c(0, 1, 1), c(1, 0, 0))
  independent <- select_order(paths, max_order = 0)
  expect_identical(independent$order, 0L)
  expect_equal(independent$nobs, 6L)
  expect_equal(independent$scores$logLik, 6 * log(0.5))
  expect_equal(independent$scores$df, 1)
  expect_identical(select_order(rep("a", 6), max_order = 3)$order, 0L)
  expect_error(select_order(paths, max_order = 1.5), "nonnegative integer")
  expect_error(select_order(paths, max_order = NA_real_), "nonnegative integer")
  expect_error(select_order(paths, max_order = 3), "at least one scored outcome")
  expect_error(select_order(paths, max_order = 2, start = 2), "greater than")
  expect_error(select_order(paths, max_order = 2, criterion = "DIC"), "BIC.*AIC")
  expect_error(select_order(c("a-b", "a", "a"), max_order = 2),
               "cannot contain '-'")
  expect_error(select_order(rep(c("a", "b"), 520), max_order = 1024),
               "number of free parameters")
})
test_that("pathwise log-likelihood preserves path order and names", {
  states <- c("a", "b")
  P <- matrix(c(0.75, 0.25, 0.5, 0.5), 2, byrow = TRUE,
              dimnames = list(states, states))
  x <- MarkovChain(c(a = 0, b = 1), P)
  paths <- list(short = "a", first = c("a", "a", "b"), next_path = c("b", "b"),
                last = c("b", "a", "b", "a"))
  result <- stats::logLik(x, paths, by_path = TRUE)
  expect_equal(result, c(short = 0, first = log(0.75 * 0.25), next_path = log(0.5),
                         last = log(0.5 * 0.25 * 0.5)))
  expect_null(attr(result, "df"))
  expect_equal(sum(result), as.numeric(stats::logLik(x, paths)))
  expect_equal(stats::logLik(x, paths, start = 3, by_path = TRUE),
               c(short = 0, first = log(0.25), next_path = 0, last = log(0.25 * 0.5)))
  expect_equal(stats::logLik(x, paths, start = 9, by_path = TRUE),
               c(short = 0, first = 0, next_path = 0, last = 0))
  panel <- rbind(first = paths$first, last = head(paths$last, -1))
  expect_equal(stats::logLik(x, panel, by_path = TRUE),
               c(first = log(0.75 * 0.25), last = log(0.5 * 0.25)))
  expect_error(stats::logLik(x, paths, by_path = NA), "`by_path` must be TRUE or FALSE")
})

test_that("pathwise log-likelihood isolates impossible transitions in higher orders", {
  x <- fit(c("a", "b", "a", "b"), order = 2L)
  paths <- list(impossible = c("a", "b", "a", "a", "b"), prefix = c("a", "b"),
                possible = c("b", "a", "b", "a"))
  expect_equal(stats::logLik(x, paths, by_path = TRUE),
               c(impossible = -Inf, prefix = 0, possible = 0))
  expect_equal(as.numeric(stats::logLik(x, paths)), -Inf)
  expect_equal(stats::logLik(x, c("a", "b"), by_path = TRUE), 0)
  expect_error(stats::logLik(x, paths, start = 5, by_path = TRUE),
               "starting history.*absent")

  y <- MarkovChain(c(1, 0), diag(2))
  expect_equal(stats::logLik(y, list(c("1", "1", "2", "2"), c("2", "2")),
                             by_path = TRUE), c(-Inf, 0))
})
test_that("likelihood retains contributions from nearly certain transitions", {
  p <- 1e-18
  q <- 1e-23
  P <- rbind(a = c(a = 1 - p, b = p), b = c(a = 1 - q, b = q))
  mc <- MarkovChain(c(a = 1, b = 0), P)
  paths <- list(stays = rep("a", 4), moves = c("b", "a"))
  expected <- c(stays = 3 * log1p(-p), moves = log1p(-q))
  actual <- logLik(mc, paths, by_path = TRUE)
  expect_equal(actual / expected, c(stays = 1, moves = 1), tolerance = 1e-14)
  expect_equal(as.numeric(logLik(mc, paths)) / sum(expected), 1, tolerance = 1e-14)
  expect_equal(as.numeric(logLik(mc, c("a", "b"))), log(p))
})

test_that("likelihood and information criteria require compatible path scoring", {
  mc <- MarkovChain(c(a = 1, b = 0), rbind(a = c(a = 0.5, b = 0.5),
                                          b = c(a = 0.2, b = 0.8)))
  different <- MarkovChain(c(1, 0), diag(2))
  expect_error(logLik(mc), "observed trajectories")
  expect_error(AIC(mc), "observed trajectories")
  expect_error(AIC(mc, k = Inf, paths = c("a", "b")), "finite number")
  expect_error(AIC(mc, different, paths = c("a", "b")), "same original states")
})

test_that("information criteria reject an unrepresentably large parameter count", {
  order <- 1100L
  states <- c(paste(rep("a", order), collapse = "-"),
              paste(rep("b", order), collapse = "-"))
  P <- diag(2L)
  dimnames(P) <- list(states, states)
  model <- MarkovChain(setNames(c(1, 0), states), P, order = order)
  expect_error(AIC(model, paths = rep("a", order + 1L)), "parameters is too large")
})

test_that("pair grouping preserves first-appearance order in both implementations", {
  origins <- c(3L, 3L, 2L, 3L, 2L)
  destinations <- c(1L, 2L, 1L, 1L, 1L)
  expected <- c(1L, 2L, 3L, 1L, 3L)
  expect_identical(group_pairs(origins, destinations), expected)
  expect_identical(group_pairs(as.numeric(origins), destinations), expected)
})
