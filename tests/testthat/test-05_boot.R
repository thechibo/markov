test_that("boot_mc fits a chain with a single state", {
  paths <- list(rep("only", 4), rep("only", 5))
  for (method in c("parametric", "multinomial", "ordinary")) {
    result <- boot_mc(paths, R = 5L, sim = method)
    expect_equal(result$summary$estimate, 1)
    expect_equal(result$summary$lower, 1)
    expect_equal(result$summary$upper, 1)
  }
  custom <- boot_mc(paths, function(mc) mc$P["only", "only"], R = 5L)
  expect_equal(custom$summary$estimate, 1)
})

test_that("boot_mc runs each resampling design with all three interval methods", {
  x <- rep(c("a", "a", "b", "a", "b", "b"), 25)
  paths <- list(x, x[-1L], x[-(1:2)])
  types <- c("percentile", "basic", "normal")
  set.seed(676)
  for (initial in list("realized", "uniform", c(b = 0.75, a = 0.25), "stationary")) {
    result <- boot_mc(paths, R = 12, initial = initial, type = types)
    expect_s3_class(result$boot, "boot")
    expect_equal(result$boot$sim, "parametric")
    expect_equal(result$summary$type, rep(types, 4))
    expect_named(result$summary, c("from", "to", "type", "estimate",
                                   "boot_mean", "std.error", "lower", "upper"))
    expect_true(all(is.finite(result$boot$t)))
    expect_equal(unname(result$boot$t0), as.vector(t(fit(paths)$P)))
  }
  for (method in c("ordinary", "multinomial")) {
    result <- boot_mc(paths, R = 12, sim = method, type = types)
    expect_equal(result$summary$type, rep(types, 4))
    expect_named(result$summary, c("from", "to", "type", "estimate",
                                   "boot_mean", "std.error", "lower", "upper"))
    expect_true(all(is.finite(result$boot$t)))
    expect_equal(unname(result$boot$t0), as.vector(t(fit(paths)$P)))
  }
})

test_that("boot_mc interval bounds follow their definitions", {
  x <- rep(c("a", "a", "b", "a", "b", "b"), 25)
  set.seed(70)
  result <- boot_mc(x, R = 100, sim = "multinomial", level = 0.9,
                    type = c("percentile", "basic", "normal"))
  draws <- result$boot$t[, "a -> b"]
  original <- result$boot$t0[["a -> b"]]
  q <- stats::quantile(draws, c(0.05, 0.95), names = FALSE)
  rows <- subset(result$summary, from == "a" & to == "b")
  expect_equal(rows$lower, c(q[1], 2 * original - q[2], mean(draws) - qnorm(0.95) * sd(draws)))
  expect_equal(rows$upper, c(q[2], 2 * original - q[1], mean(draws) + qnorm(0.95) * sd(draws)))
  expect_equal(rows$std.error, rep(sd(draws), 3))
  expect_equal(rows$boot_mean, rep(mean(draws), 3))
  expect_s3_class(boot::boot.ci(result$boot, type = "perc", index = 2), "bootci")
})

test_that("parametric resampling respects realized and supplied history starts", {
  paths <- list(c("a", "b", "a", "b", "a", "b"), c("b", "a", "b", "a", "b"))
  starts <- function(mc) c(ab = mc$a[["a-b"]], ba = mc$a[["b-a"]])
  observed <- boot_mc(paths, starts, R = 10, order = 2)
  supplied <- boot_mc(paths, starts, R = 10, order = 2,
                      initial = c("b-a" = 1, "a-b" = 0))
  expect_equal(unname(observed$boot$t), matrix(0.5, 10, 2))
  expect_equal(unname(supplied$boot$t), cbind(rep(0, 10), rep(1, 10)))
  set.seed(515)
  uniform <- boot_mc(paths, starts, R = 25, order = 2, initial = "uniform")
  set.seed(515)
  stationary <- boot_mc(paths, starts, R = 25, order = 2, initial = "stationary")
  expect_identical(uniform$boot$t, stationary$boot$t)
  expect_true(length(unique(uniform$boot$t[, "ab"])) > 1)
})

test_that("ordinary resampling pools intact unequal-length paths", {
  paths <- list(c("a", "a", "b", "b", "a"), c("b", "a", "b", "a", "b", "b"))
  statistic <- function(mc) c(a_start = mc$a[["a"]], ab = mc$P["a", "b"])
  set.seed(996)
  result <- boot_mc(paths, statistic, R = 12, sim = "ordinary")
  weights <- boot::boot.array(result$boot)
  expected <- t(apply(weights, 1, function(w) {
    # The second path has two a-to-b transitions. The first has one and one self-loop.
    c(w[1] / sum(w), (w[1] + 2 * w[2]) / (2 * sum(w)))
  }))
  expect_equal(unname(result$boot$t), expected)
  expect_equal(colnames(result$boot$t), c("a_start", "ab"))
})

test_that("multinomial draws match fixed row totals and keep the original starts", {
  paths <- list(c("a", "a", "b", "b", "b", "a"), c("a", "b", "a", "b"))
  counts <- trans_counts(paths)
  set.seed(883)
  result <- boot_mc(paths, R = 10, sim = "multinomial")
  set.seed(883)
  expected <- t(replicate(10, unlist(lapply(seq_len(nrow(counts)), function(i) {
    n <- sum(counts[i, ])
    rmultinom(1, n, counts[i, ])[, 1L] / n
  }))))
  expect_equal(unname(result$boot$t), unname(expected))
  starts <- boot_mc(paths, function(mc) mc$a[["a"]], R = 5, sim = "multinomial")
  expect_equal(unname(starts$boot$t), matrix(1, 5, 1))
})

test_that("parametric draws match an independent simulate and refit loop", {
  x <- rep(c("a", "a", "b", "a", "b", "b"), 20)
  paths <- list(x, x[-(1:3)])
  fitted <- fit(paths)
  starts <- vapply(paths, `[[`, character(1), 1L)
  set.seed(129)
  result <- boot_mc(paths, R = 10)
  set.seed(129)
  expected <- t(replicate(10, {
    simulated <- sim(lengths(paths), fitted, initial = starts)
    as.vector(t(fit(simulated, states = c("a", "b"))$P))
  }))
  expect_equal(unname(result$boot$t), expected)
})

test_that("boot_mc aligns named custom statistics and reports undefined components", {
  x <- rep(c("a", "a", "b", "a", "b", "b"), 20)
  paths <- list(x, c("b", x))
  statistic <- function(mc) {
    value <- c(a = mc$a[["a"]], b = mc$a[["b"]], missing = NA_real_)
    if (mc$a[["a"]] == 0) rev(value) else value
  }
  set.seed(123)
  expect_warning(result <- boot_mc(paths, statistic, R = 20, sim = "ordinary"),
                 "20 of 20.*unestimable")
  expect_equal(unname(result$boot$t[, "a"]), boot::boot.array(result$boot)[, 1L] / 2)
  expect_equal(unname(colSums(is.finite(result$boot$t))), c(20, 20, 0))
  expect_true(is.na(result$summary$lower[3L]))
})

test_that("boot_mc reports missing rows and validates the sampling design", {
  paths <- list(rep("a", 4), rep("b", 6))
  set.seed(12)
  expect_warning(result <- boot_mc(paths, R = 40, sim = "ordinary"), "unestimable component")
  expect_true(all(colSums(is.finite(result$boot$t)) < 40L))
  expect_equal(result$summary$lower, c(1, 0, 0, 1))
  set.seed(12)
  expect_warning(custom <- boot_mc(paths, function(mc) mc$P["a", "a"], R = 40,
                                  sim = "ordinary"), "unestimable component")
  expect_lt(sum(is.finite(custom$boot$t)), min(colSums(is.finite(result$boot$t))))
  expect_warning(partial <- boot_mc(c("a", "a", "b"), R = 5, sim = "multinomial"),
                 "5 of 5.*unestimable")
  expect_equal(unname(colSums(is.finite(partial$boot$t))), c(5, 5, 0, 0))
  expect_true(all(is.na(partial$summary$lower[3:4])))
  expect_error(boot_mc(c("a", "b"), R = 2), "observed departure")
  expect_error(boot_mc(paths, R = 2, initial = "stationary"), "unique stationary")
  expect_error(boot_mc(paths, R = 2, sim = "ordinary", initial = "uniform"), "applies only")
  expect_error(boot_mc(paths[[1]], R = 2, sim = "ordinary"), "at least two independent paths")
  expect_error(boot_mc(paths, R = 1), "integer of at least two")
  expect_error(boot_mc(paths, R = 2, level = 1), "between zero and one")
  expect_error(boot_mc(paths, statistic = function(mc) matrix(1), R = 2), "numeric vector")
})

test_that("constrained parametric bootstrap matches independent simulation and refitting", {
  path <- rep(c("a", "a", "b", "b", "a", "b"), 20)
  paths <- list(path, path[-1L])
  constraints <- rbind(a = c(a = NA, b = "p"), b = c(a = "p", b = NA))
  model <- fit(paths, constraints = constraints)
  starts <- vapply(paths, `[[`, character(1), 1L)
  set.seed(331)
  boot <- boot_mc(paths, R = 8, constraints = constraints)
  set.seed(331)
  expected <- t(replicate(8, {
    generated <- sim(lengths(paths), model, initial = starts)
    as.vector(t(fit(generated, constraints = constraints)$P))
  }))
  expect_equal(unname(boot$boot$t0), as.vector(t(model$P)))
  expect_equal(unname(boot$boot$t), expected)
  expect_equal(boot$boot$t[, "a -> b"], boot$boot$t[, "b -> a"])
})

test_that("constrained multinomial and ordinary draws use the same cross-row restriction", {
  paths <- list(c("a", "a", "b", "b", "a"), c("b", "a", "b", "a", "b", "b"))
  constraints <- rbind(a = c(a = "1 - p", b = "p"), b = c(a = "p", b = "1-p"))
  counts <- trans_counts(paths)
  p <- (counts["a", "b"] + counts["b", "a"]) / sum(counts)
  set.seed(912)
  multinomial <- boot_mc(paths, R = 9, sim = "multinomial", constraints = constraints)
  set.seed(912)
  expected <- replicate(9, {
    ab <- stats::rmultinom(1, sum(counts["a", ]), c(1 - p, p))[2L, 1L]
    ba <- stats::rmultinom(1, sum(counts["b", ]), c(p, 1 - p))[1L, 1L]
    (ab + ba) / sum(counts)
  })
  expect_equal(unname(multinomial$boot$t[, "a -> b"]), expected)

  statistic <- function(mc) c(ab = mc$P["a", "b"], start = mc$a[["a"]])
  set.seed(228)
  ordinary <- boot_mc(paths, statistic, R = 9, sim = "ordinary", constraints = constraints)
  weights <- boot::boot.array(ordinary$boot)
  expected <- (2 * weights[, 1L] + 4 * weights[, 2L]) / as.numeric(weights %*% c(4, 5))
  expect_equal(unname(ordinary$boot$t[, "ab"]), expected)
  expect_equal(unname(ordinary$boot$t[, "start"]), weights[, 1L] / 2)
})

test_that("constrained bootstrap handles histories absent from original and resampled paths", {
  paths <- list(c("a", "a", "b", "a", "b"), c("a", "b", "a", "b"))
  constraints <- rbind("a-a" = c(a = "0", b = "1"),
                       "a-b" = c(a = "1", b = "0"),
                       "b-a" = c(a = "0", b = "1"),
                       "b-b" = c(a = "1", b = "0"))
  result <- boot_mc(paths, function(mc) mc$a["b-b"], R = 3, order = 2,
                    initial = c("b-b" = 1, "b-a" = 0, "a-b" = 0, "a-a" = 0),
                    constraints = constraints)
  expect_equal(unname(result$boot$t0), 0)
  expect_equal(unname(result$boot$t[, 1L]), rep(1, 3))
  probabilities <- boot_mc(paths, R = 3, order = 2, constraints = constraints)
  expect_equal(unname(probabilities$boot$t[, "b-b -> b-a"]), rep(1, 3))
  expect_equal(unname(probabilities$boot$t[, "b-b -> b-b"]), rep(0, 3))
})

test_that("constrained bootstrap records unidentified replicates and propagates statistic errors", {
  paths <- list(rep("a", 4), rep("b", 6))
  free <- rbind(a = c(a = NA, b = NA), b = c(a = NA, b = NA))
  set.seed(12)
  expect_warning(boot <- boot_mc(paths, R = 20, sim = "ordinary", constraints = free),
                 "unestimable component")
  one_path <- rowSums(boot::boot.array(boot$boot) > 0) == 1L
  expect_identical(rowSums(is.na(boot$boot$t)) == 4L, unname(one_path))

  linked <- rbind(a = c(a = NA, b = "p"), b = c(a = "p", b = NA))
  result <- boot_mc(paths, R = 20, sim = "ordinary", constraints = linked)
  expect_true(all(is.finite(result$boot$t)))
  expect_error(boot_mc(paths, function(mc) stop("callback failed"), R = 2,
                       constraints = linked), "callback failed")
})
test_that("bootstrap validates worker counts and requires observed transitions", {
  expect_error(boot_mc(c("a", "b", "a"), R = 2L, ncpus = 0L), "single positive integer")
  expect_error(boot_mc(list("a", "b"), R = 2L), "observed transition")
  expect_error(boot_mc(rep(c("a", "b"), 3), R = 2L,
                       statistic = function(x) c(a = 0, a = 1)),
               "unique, nonempty names")
})

test_that("bootstrap rejects functionals whose components vary between refits", {
  paths <- list(rep(c("a", "b"), 5L), rep(c("a", "a", "b", "b"), 3L))
  set.seed(14)
  expect_error(
    boot_mc(paths, R = 20L, sim = "ordinary", statistic = function(x) which(x$P["a", ] > 0)),
    "same components for every fit"
  )
})
