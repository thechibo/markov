test_that("fixed cells retain their values and free cells split the remaining mass", {
  states <- c("a", "b", "c")
  constraints <- rbind(a = c(a = NA, b = "0.2", c = NA),
                       b = c(a = "0", b = "1", c = "0"),
                       c = c(a = "1", b = "0", c = "0"))
  paths <- list(c("a", "a", "a", "a", "c"), c("a", "b"))
  model <- fit(paths, states = states, constraints = constraints[3:1, 3:1])
  expect_equal(as.numeric(model$P[1, ]), c(0.6, 0.2, 0.2))
  expect_equal(as.numeric(model$P[2, ]), c(0, 1, 0))
  expect_equal(as.numeric(model$P[3, ]), c(1, 0, 0))
  expect_equal(attr(logLik(model, paths), "df"), 1)
  expect_error(vcov_p(model), "require an unrestricted fit")
})

test_that("affine constraints pool counts across rows and accept spaced expressions", {
  paths <- c(rep(list(c("a", "b")), 8), rep(list(c("a", "a")), 2),
             rep(list(c("b", "a")), 3), rep(list(c("b", "b")), 7))
  for (complement in c("1-p", "1 -p", "1- p", "1 - p", "1\t-\tp",
                       "1 - (p)", "1\u00a0\u2212\u00a0p")) {
    constraints <- rbind(a = c(a = complement, b = "p"),
                         b = c(a = "p", b = "1-p"))
    model <- fit(paths, constraints = constraints)
    expect_equal(as.numeric(model$P), c(0.45, 0.55, 0.55, 0.45), tolerance = 1e-8)
  }
  score <- logLik(model, paths)
  expect_equal(as.numeric(score), 11 * log(0.55) + 9 * log(0.45))
  expect_equal(attr(score, "df"), 1)
  expect_equal(AIC(model, paths = paths), -2 * as.numeric(score) + 2)
  expect_equal(BIC(model, paths = paths), -2 * as.numeric(score) + log(20))
  expect_equal(savail(model, up = "a"), 0.5)
})

test_that("ratios and anchors compose with fixed values and row sums", {
  paths <- c(rep(list(c("a", "a")), 6), list(c("a", "b")),
             rep(list(c("a", "c")), 3), list(c("b", "a")),
             rep(list(c("b", "b")), 9), list(c("c", "b"), c("c", "c")))
  for (ratio in c("3p", "3 p", "3*p", "3 * p", "p * 3", "6p / 2", "3\u00d7p")) {
    constraints <- rbind(a = c(a = "1 - 4p", b = "p", c = ratio),
                         b = c(a = "p", b = NA, c = "0"),
                         c = c(a = ".20", b = NA, c = NA))
    model <- fit(paths, constraints = constraints)
    expect_equal(as.numeric(model$P), c(0.6, 0.1, 0.2, 0.1, 0.9, 0.4, 0.3, 0, 0.4),
                 tolerance = 1e-8)
  }
  expect_equal(attr(logLik(model, paths), "df"), 2)
  constraints["a", "b"] <- " p = 2e-1 "
  anchored <- fit(paths, constraints = constraints)
  expect_equal(as.numeric(anchored$P[1, ]), c(0.2, 0.2, 0.6))
  expect_equal(unname(anchored$P["b", "a"]), 0.2)
  expect_equal(attr(logLik(anchored, paths), "df"), 1)
  constraints["a", "b"] <- "p=1 / 5"
  expect_equal(fit(paths, constraints = constraints)$P, anchored$P)
})

test_that("a relation can identify a row without observations", {
  constraints <- rbind(a = c(a = NA, b = "p"), b = c(a = "p", b = NA))
  paths <- list(c("a", "b"), c("a", "a"), c("a", "a"))
  expect_equal(as.numeric(fit(paths, constraints = constraints)$P),
               c(2 / 3, 1 / 3, 1 / 3, 2 / 3), tolerance = 1e-8)
  constraints["b", "a"] <- NA_character_
  expect_error(fit(paths, constraints = constraints), "no unique maximizer")
  constraints["b", "a"] <- "q"
  expect_error(fit(paths, constraints = constraints), "no unique maximizer")
})

test_that("a fully specified chain can have paths without transitions", {
  constraints <- rbind(a = c(a = "1", b = "0"), b = c(a = "0", b = "1"))
  model <- fit(list("a"), constraints = constraints)
  expect_equal(as.numeric(model$P), c(1, 0, 0, 1))
  expect_equal(as.numeric(model$a), c(1, 0))
  expect_equal(attr(logLik(model, list("a")), "df"), 0)
  constraints[] <- NA_character_
  expect_error(fit(list("a"), constraints = constraints), "no unique maximizer")
  path <- c("a", "b", "b", "a")
  expect_equal(fit(path, constraints = constraints), fit(path))
})

test_that("redundant symbols and affine complements give the correct model dimension", {
  constraints <- rbind(a = c(a = "1 - (p + q)", b = "p+q"),
                       b = c(a = "p + q", b = "1-p-q"))
  paths <- list(c("a", "b", "b", "a"), c("a", "a", "a"))
  fitted <- fit(paths, constraints = constraints)
  expect_equal(as.numeric(fitted$P), c(0.6, 0.4, 0.4, 0.6), tolerance = 1e-9)
  expect_equal(attr(logLik(fitted, paths), "df"), 1)
  constraints["a", "b"] <- "p + q = .25"
  expect_equal(unname(fit(paths, constraints = constraints)$P["b", "a"]), 0.25)
})

test_that("history rows specify next-state constraints at higher orders", {
  paths <- list(c("a", "a", "b"), c("a", "b", "a"), c("b", "a", "b"))
  constraints <- rbind("a-a" = c(a = "1 - p", b = "p"),
                       "a-b" = c(a = "1", b = "0"),
                       "b-a" = c(a = "1-p", b = "p"))
  model <- fit(paths, order = 2L, constraints = constraints)
  expect_identical(rownames(model$P), rownames(constraints))
  expect_equal(as.numeric(model$P["a-a", ]), c(0, 1, 0))
  expect_equal(as.numeric(model$P["b-a", ]), c(0, 1, 0))
  expect_equal(as.numeric(model$a), rep(1 / 3, 3))
  expect_equal(attr(logLik(model, paths), "df"), 1)

  reordered <- constraints[c("b-a", "a-a", "a-b"), , drop = FALSE]
  extra_path <- c(paths, paths[1L])
  model <- fit(extra_path, order = 2L, constraints = reordered)
  expect_equal(as.numeric(model$a), c(0.25, 0.5, 0.25))
  expect_identical(names(model$a), rownames(reordered))

  constraints["a-b", "b"] <- "0.1"
  expect_error(fit(paths, order = 2L, constraints = constraints), "missing from")
  constraints["a-b", ] <- c("p", NA)
  paths[[3L]] <- c("b", "a", "a")
  expect_error(fit(paths, order = 2L, constraints = constraints), "force an observed transition")
})

test_that("invalid, infeasible and data-incompatible specifications fail", {
  path <- c("a", "a", "b", "b", "a")
  empty <- matrix(NA_character_, 2, 2, dimnames = list(c("a", "b"), c("a", "b")))
  for (text in c("", " ", "p = ", "= 0.2", "p = q", "p = .2 = .3", "p*q",
                 "p / q", "p / 0", "p^2", "p; 1", "sqrt(p)", "Inf", "NaN",
                 "1e999", "0.2 0.4", "1.1", "-0.1")) {
    constraints <- empty
    constraints["a", "b"] <- text
    expect_error(fit(path, constraints = constraints), "Invalid constraint.*'a'.*'b'")
  }
  expect_error(fit(path, constraints = unname(empty)), "row and column names")
  expect_error(fit(path, constraints = matrix(0, 2, 2)), "character matrix")
  expect_error(fit(path, constraints = rbind(a = c(a = NA, b = NA_character_))),
               "rows.*match")
  constraints <- empty
  constraints["a", "b"] <- "0"
  expect_error(fit(path, constraints = constraints), "fixed at zero")
  constraints["a", ] <- c("1", "0.5")
  expect_error(fit(path, constraints = constraints), "incompatible with the row sum")
  constraints["a", ] <- c("p = 0.4", "p = 0.6")
  expect_error(fit(path, constraints = constraints), "infeasible")
  constraints["a", ] <- c("p", "-p")
  expect_error(fit(path, constraints = constraints), "infeasible")
  constraints["a", ] <- c("1 + p", "-p")
  constraints["b", ] <- c("p", "0.5")
  expect_error(fit(path, constraints = constraints), "infeasible")
})
test_that("anchors can specify the entire model without transition counts", {
  constraints <- rbind(
    a = c(a = "p = 0.75", b = "1 - p = 0.25"),
    b = c(a = "0.5 = 0.5000", b = "0.5")
  )
  paths <- list("a", "b")
  model <- fit(paths, constraints = constraints)
  expected <- rbind(a = c(a = 0.75, b = 0.25), b = c(a = 0.5, b = 0.5))
  expect_equal(unclass(model$P)[, ], expected)
  expect_equal(attr(logLik(model, paths), "df"), 0)
})

test_that("a feasible face with forced zeroes can leave other rows free", {
  constraints <- rbind(a = c(a = "1 - p", b = "-p"), b = c(a = NA, b = NA))
  paths <- list(c("a", "a"), c("b", "b", "b", "a"))
  model <- fit(paths, constraints = constraints)
  expect_equal(as.numeric(model$P["a", ]), c(1, 0))
  expect_equal(as.numeric(model$P["b", ]), c(1 / 3, 2 / 3), tolerance = 1e-9)
  expect_equal(attr(logLik(model, paths), "df"), 1)
  expect_error(fit(c(paths, list(c("a", "b"))), constraints = constraints),
               "force an observed transition")
})

test_that("linked fitting validates the feasible range and history labels", {
  paths <- c("a", "b", "a")
  infeasible <- rbind(a = c(a = "p", b = NA), b = c(a = "2 + p", b = NA))
  expect_error(fit(paths, constraints = infeasible), "relations are infeasible")
  tiny <- rbind(a = c(a = "1e-300 * p", b = NA), b = c(a = "1e300 * p", b = NA))
  expect_error(fit(paths, constraints = tiny), "supported numerical range")
  histories <- rbind("a-b" = c(a = NA, b = NA), "b-b" = c(a = NA, b = NA))
  expect_error(fit(c("a", "a", "b"), order = 2L, constraints = histories),
               "include every observed history")
})

test_that("invalid constraint strings identify the corresponding incompatibility", {
  constraints <- rbind(a = c(a = NA, b = "p"), b = c(a = "p", b = NA))
  paths <- c("a", "b", "a")
  for (case in list(c("1e308 * 1e10", "coefficients must be finite"),
                    c("p -", "expression is malformed"),
                    c("1 = 0.5", "fixed probabilities disagree"),
                    c("2", "between 0 and 1"))) {
    invalid <- constraints
    invalid["a", "a"] <- case[1L]
    expect_error(fit(paths, constraints = invalid), case[2L])
  }
  expect_error(fit(paths, states = c("a", "b", "c"), constraints = constraints),
               'columns of `constraints` must match')
  expect_error(fit(paths, order = 2L, constraints = constraints), "history")

  fixed <- rbind(a = c(a = "1", b = NA), b = c(a = "1", b = "0"))
  expect_error(fit(paths, constraints = fixed), "force an observed transition")
  expect_error(fit(list("a", "b"), constraints = constraints),
               class = "markov_unidentified_fit")
})
