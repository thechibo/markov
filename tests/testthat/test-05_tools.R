# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# set_state_names()                ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

test_that("set_state_names() assigns sequential names to an unnamed StochVec", {
  x <- StochVec(c(0.4, 0.6))
  result <- set_state_names(x)
  expect_identical(names(result), c("1", "2"))
  expect_equal(as.numeric(result), c(0.4, 0.6))
  expect_identical(class(result), class(x))
})

test_that("set_state_names() preserves existing StochVec names", {
  x <- StochVec(c(low = 0.4, high = 0.6))
  result <- set_state_names(x)
  expect_identical(names(result), c("low", "high"))
  expect_equal(as.numeric(result), c(0.4, 0.6))
  expect_identical(class(result), class(x))
})

test_that("set_state_names.StochVec ignores additional arguments", {
  x <- StochVec(c(0.25, 0.75))
  result <- set_state_names(x, unused_argument = TRUE)
  expect_identical(names(result), c("1", "2"))
})

test_that("set_state_names() assigns sequential names to an unnamed StochMat", {
  x <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE))
  result <- set_state_names(x)
  expect_identical(rownames(result), c("1", "2"))
  expect_identical(colnames(result), c("1", "2"))
  expect_equal(unname(result), unname(x))
  expect_identical(class(result), class(x))
})

test_that("set_state_names() preserves identical StochMat dimnames", {
  state_names <- c("low", "high")
  x <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE,
                       dimnames = list(state_names, state_names)))
  result <- set_state_names(x)
  expect_identical(rownames(result), state_names)
  expect_identical(colnames(result), state_names)
  expect_equal(unname(result), unname(x))
})

test_that("set_state_names.StochMat ignores additional arguments", {
  x <- StochMat(diag(2))
  result <- set_state_names(x, unused_argument = TRUE)
  expect_identical(rownames(result), c("1", "2"))
  expect_identical(colnames(result), c("1", "2"))
})

test_that("set_state_names() rejects unsupported objects", {
  expect_error(set_state_names(c(0.4, 0.6)),
    "^`x` must be a `StochVec` or `StochMat` object\\.$")
  expect_error(set_state_names(matrix(1, nrow = 1)),
    "^`x` must be a `StochVec` or `StochMat` object\\.$")
  expect_error(set_state_names(list()),
    "^`x` must be a `StochVec` or `StochMat` object\\.$")
})

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# get_state_names()                ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

test_that("get_state_names() returns StochVec names", {
  x <- StochVec(c(low = 0.4, high = 0.6))
  expect_identical(get_state_names(x), c("low", "high"))
})

test_that("get_state_names() returns sequential names for an unnamed StochVec", {
  x <- StochVec(c(0.4, 0.6))
  expect_identical(get_state_names(x), c("1", "2"))
})

test_that("get_state_names.StochVec ignores additional arguments", {
  x <- StochVec(c(low = 0.4, high = 0.6))
  expect_identical(get_state_names(x, unused_argument = TRUE), c("low", "high"))
})

test_that("get_state_names() returns StochMat row names", {
  x <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE,
                       dimnames = list(c("low", "high"), c("low", "high"))))
  expect_identical(get_state_names(x), c("low", "high"))
})

test_that("get_state_names() returns sequential names for an unnamed StochMat", {
  x <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE))
  expect_identical(get_state_names(x), c("1", "2"))
})

test_that("get_state_names() returns state names for a MarkovChain", {
  a <- StochVec(c("low" = 0.3, "high" = 0.7))
  P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE,
                       dimnames = list(c("low", "high"), c("low", "high"))))
  x <- MarkovChain(a, P)
  expect_identical(get_state_names(x), c("low", "high"))
})

test_that("get_state_names.MarkovChain ignores additional arguments", {
  a <- StochVec(c("low" = 0.3, "high" = 0.7))
  P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE,
                       dimnames = list(c("low", "high"), c("low", "high"))))
  x <- MarkovChain(a, P)
  expect_identical(get_state_names(x, unused_argument = TRUE), c("low", "high"))
})

test_that("get_state_names() rejects unsupported objects", {
  expected_message <- paste0(
    "^`x` must be a `StochVec`, a `StochMat`, ",
    "or a `MarkovChain` object\\.$"
  )
  expect_error(get_state_names(c(low = 0.4, high = 0.6)), expected_message)
  expect_error(get_state_names(matrix(1, nrow = 1)), expected_message)
  expect_error(get_state_names(list()), expected_message)
})

test_that("higher-order labels are decoded while matrix methods use histories", {
  histories <- c("b-b", "b-a", "a-b", "a-a")
  P <- matrix(c(0.6, 0.4, 0, 0,
                0, 0, 0.3, 0.7,
                0.8, 0.2, 0, 0,
                0, 0, 0.1, 0.9), 4, byrow = TRUE,
              dimnames = list(histories, histories))
  x <- MarkovChain(setNames(c(0, 0, 1, 0), histories), P, order = 2L)
  for (object in list(x, x$a, x$P, stat(x), stat(x$P))) {
    expect_identical(get_state_names(object), c("b", "a"))
    expect_identical(get_histories(object), histories)
  }
  expect_identical(nstates(x), 4L)
  expect_identical(dim(vcov_p(x)), c(16L, 16L))

  up <- c("a-b", "b-a")
  expect_equal(avail(x, 1, up), 0.2)
  expect_equal(rel(x, 1, up), 0.2)
  expect_equal(mttf(x, up), 60 / 47)
  expect_equal(avail(x, 1, match(up, histories)), 0.2)
})

test_that("first-order labels stay literal in both accessors", {
  label <- "a-b"
  x <- MarkovChain(setNames(1, label), matrix(1, dimnames = list(label, label)))
  for (object in list(x, x$a, x$P)) {
    expect_identical(get_state_names(object), label)
    expect_identical(get_histories(object), label)
  }
  expect_error(get_histories(list()), "StochVec")
})

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# nstates()                        ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

test_that("nstates() returns the length of a StochVec", {
  a <- StochVec(c(low = 0.4, high = 0.6))
  expect_identical(nstates(a), 2L)
})

test_that("nstates() returns the number of rows in a StochMat", {
  P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE))
  expect_identical(nstates(P), 2L)
})

test_that("nstates() returns the number of rows in a MarkovChain", {
  a <- StochVec(c(0.4, 0.6))
  P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE))
  x <- MarkovChain(a, P)
  expect_identical(nstates(x), 2L)
})

test_that("nstates() rejects unsupported objects", {
  expect_error(nstates(c(0.4, 0.6)),
    "`x` must be a `StochVec`, a `StochMat`, or a `MarkovChain` object.")
  expect_error(nstates(matrix(1, nrow = 1)),
    "`x` must be a `StochVec`, a `StochMat`, or a `MarkovChain` object.")
})

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Classes                          ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

make_closed_classes_matrix <- function() {
  states <- c("a", "b", "c")
  StochMat(matrix(
    c(0.8, 0.2, 0,
      0.3, 0.7, 0,
      0.0, 0.0, 1),
    nrow = 3,
    byrow = TRUE,
    dimnames = list(states, states)))
}

make_transient_class_matrix <- function() {
  states <- c("a", "b", "c")
  StochMat(matrix(
      c(0.5, 0.4, 0.1,
        0.4, 0.5, 0.1,
        0.0, 0.0, 1.0),
      nrow = 3,
      byrow = TRUE,
      dimnames = list(states, states)))
}

test_that("mc_classes() returns communicating classes using state names", {
  P <- make_closed_classes_matrix()
  expect_identical(mc_classes(P), list(c("a", "b"), "c"))
})

test_that("mc_classes() dispatches on MarkovChain objects", {
  P <- make_closed_classes_matrix()
  a <- StochVec(c(a = 1, b = 0, c = 0))
  x <- MarkovChain(a = a, P = P)
  expect_identical(mc_classes(x), mc_classes(P))
})

test_that("graph methods validate transition matrices and Markov chains", {
  P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE))
  chain <- MarkovChain(c(0.6, 0.4), P)
  chain$a <- NULL
  P[1L, 1L] <- 0.5

  for (graph_method in list(mc_classes, is_irreducible)) {
    expect_error(graph_method(chain), "exactly two elements")
    expect_error(graph_method(P), "Row values must sum to 1")
  }
})

test_that("Ppower validates matrix and exponent inputs", {
  P <- diag(2)
  expect_identical(Ppower(P, numeric()), list())
  expect_error(Ppower(matrix(1:6, 2L), 2L), "square numeric matrix")
  expect_error(Ppower(matrix(Inf, 1L), 1), "contains a nonfinite entry")
  for (k in list(NULL, TRUE, "1", NA_real_, NaN, Inf, 1i, matrix(1))) {
    expect_error(Ppower(P, k), "numeric vector of finite exponents")
    expect_error(Ppower(Pdecomp(P), k), "numeric vector of finite exponents")
  }
})

test_that("the compiled power operator returns one labeled matrix", {
  P <- matrix(c(0, 1, 1, 0), 2L, dimnames = list(letters[1:2], letters[1:2]))
  expect_identical(P %^% 1L, P)
  expect_identical(P %^% (2^40 + 1), P)
  expect_identical(P %^% 0L, P %*% P)
  expect_equal((P + 1i) %^% 3L, (P + 1i) %*% (P + 1i) %*% (P + 1i))
  for (k in list(-1L, 0.5, NA_integer_, Inf, c(1L, 2L))) {
    expect_error(P %^% k, "single nonnegative integer exponent")
  }
  expect_error(matrix(Inf, 1L) %^% 1L, "contains a nonfinite entry")
})

test_that("Ppower agrees with successive multiplication for integer powers", {
  labels <- list(c("a", "b"), c("a", "b"))
  matrices <- list(
    StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE, dimnames = labels)),
    matrix(c(2L, 0L, 1L, 2L), 2, dimnames = labels),
    matrix(c(1, 0, 0.5i, 1), 2, dimnames = labels),
    matrix(0.5, 1, dimnames = list("a", "a"))
  )
  for (P in matrices) {
    identity <- diag(nrow(P))
    dimnames(identity) <- dimnames(P)
    reference <- list(identity)
    for (j in seq_len(11L)) {
      reference[[j + 1L]] <- reference[[j]] %*% P
    }
    expect_equal(Ppower(P, 0:11), reference, tolerance = 1e-12)
    expect_identical(Ppower(P, 0L), list(identity))
    expect_equal(Ppower(P, 1L), list(reference[[2L]]))
    k <- c(last = 11L, first = 0L, middle = 4L, again = 11L, early = 1L)
    result <- Ppower(P, k)
    expect_equal(result, reference[k + 1L], tolerance = 1e-12)
    expect_identical(lapply(result, dimnames), rep(list(dimnames(P)), length(k)))
  }
  expect_identical(Ppower(diag(2), c(0, 2^60)), list(diag(2), diag(2)))
})

test_that("Ppower handles large scalar powers and consecutive powers starting above zero", {
  flip <- matrix(c(0L, 1L, 1L, 0L), 2L,
                 dimnames = list(c("a", "b"), c("A", "B")))
  identity <- diag(2)
  dimnames(identity) <- dimnames(flip)
  flipped <- flip
  storage.mode(flipped) <- "double"
  expect_identical(Ppower(flip, 2^60), list(identity))
  expect_identical(Ppower(flip, 2^40 + 1), list(flipped))
  expect_identical(Ppower(flip, 3:5), list(flipped, identity, flipped))
})

test_that("Ppower preserves rare transitions in nearly degenerate chains", {
  p <- 1e-18
  slow <- matrix(c(1 - p, p, p, 1 - p), 2, byrow = TRUE)
  alternating <- matrix(c(p, 1 - p, 1 - p, p), 2, byrow = TRUE)
  for (P in list(slow, alternating)) {
    powers <- Ppower(P, c(4L, 0L, 8L))
    expect_equal(powers[[1L]][1, 2] / p, 4, tolerance = 1e-12)
    expect_equal(powers[[3L]][1, 2] / p, 8, tolerance = 1e-12)
  }
})

test_that("Ppower supports precomputed and fractional eigendecompositions", {
  values <- c(0.25, 0.64)
  P <- diag(values)
  decomposition <- Pdecomp(P)
  k <- c(3, 0.5, -1, 0, 0.5)
  reference <- lapply(k, function(exponent) diag(values ^ exponent))
  expect_equal(Ppower(P, k), reference)
  expect_equal(Ppower(decomposition, k), reference)
  expect_identical(Ppower(decomposition, numeric()), list())
  expect_equal(Ppower(Pdecomp(matrix(0.25, 1)), 0.5), list(matrix(0.5, 1)))
})

test_that("is_com_class() identifies communicating classes", {
  P <- make_closed_classes_matrix()
  expect_true(is_com_class(P, c("a", "b")))
  expect_true(is_com_class(P, "c"))
  expect_false(is_com_class(P, c("a", "c")))
  expect_false(is_com_class(P, "a"))
})

test_that("is_com_class() accepts integer values for default state names", {
  P <- StochMat(matrix(
      c(0.5, 0.5, 0,
        0.5, 0.5, 0,
        0.0, 0.0, 1),
      nrow = 3,
      byrow = TRUE))
  expect_true(is_com_class(P, c(1L, 2L)))
  expect_true(is_com_class(P, 3L))
  expect_false(is_com_class(P, c(1L, 3L)))
})

test_that("is_com_class() validates its inputs", {
  P <- make_closed_classes_matrix()
  expect_error(is_com_class(diag(3), "a"),
               "`P` must be a `StochMat` object", fixed = TRUE)
  expect_error(is_com_class(P, character()),
               "`c` must be a non-empty vector", fixed = TRUE)
  expect_error(is_com_class(P, NA_character_),
    "`c` must not contain missing values|`c` contains NAs")
  expect_error(is_com_class(P, "unknown"),
    "All values in `c` must be valid state names", fixed = TRUE)
})

test_that("is_rec_class() distinguishes recurrent and transient classes", {
  P <- make_transient_class_matrix()
  expect_false(is_rec_class(P, c("a", "b")))
  expect_true(is_rec_class(P, "c"))
})

test_that("is_rec_class() requires a complete communicating class", {
  P <- make_transient_class_matrix()
  expect_error(is_rec_class(P, "a"),
               "`c` must identify a communicating class", fixed = TRUE)
  expect_error(is_rec_class(P, c("a", "c")),
               "`c` must identify a communicating class", fixed = TRUE)
})

test_that("class helpers use the state names assigned during validation", {
  P <- new_StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE))
  states <- c("1", "2")

  expect_true(is_com_class(P, states))
  expect_true(is_rec_class(P, states))
  expect_equal(stat_on_class(P, states), stat(StochMat(P)))
})

test_that("stat_on_class() computes and embeds a stationary distribution", {
  P <- make_closed_classes_matrix()
  result <- stat_on_class(P, c("a", "b"))
  expect_s3_class(result, "StochVec")
  expect_identical(names(result), c("a", "b", "c"))
  expect_equal(as.numeric(result), c(0.6, 0.4, 0), tolerance = 1e-8)
  expect_equal(sum(result), 1, tolerance = 1e-8)
})

test_that("stat_on_class() handles an absorbing state", {
  P <- make_closed_classes_matrix()
  result <- stat_on_class(P, "c")
  expect_s3_class(result, "StochVec")
  expect_identical(names(result), c("a", "b", "c"))
  expect_equal(as.numeric(result), c(0, 0, 1))
})

test_that("stat_on_class() rejects a transient communicating class", {
  P <- make_transient_class_matrix()
  expect_error(stat_on_class(P, c("a", "b")),
               "`c` must identify a recurrent class", fixed = TRUE)
})

test_that("stationary distribution is invariant on its class", {
  P <- make_closed_classes_matrix()
  result <- stat_on_class(P, c("a", "b"))
  expect_equal(as.numeric(result %*% P), as.numeric(result), tolerance = 1e-8)
})
test_that("positive integers must form a nonempty vector within R's integer range", {
  expect_true(is_positive_integer(c(1, .Machine$integer.max)))
  expect_identical(as_positive_integer(c(1, 2)), 1:2)
  for (invalid in list(numeric(), matrix(1L), 1.5, 1 + 1i, 0L,
                       NA_integer_, Inf, .Machine$integer.max + 1)) {
    expect_false(is_positive_integer(invalid))
    expect_error(as_positive_integer(invalid), "positive integer vector")
  }
})

test_that("matrix power fallback preserves names and agrees with direct products", {
  P <- rbind(a = c(a = 0.8, b = 0.2), b = c(a = 0.3, b = 0.7))
  complex <- P + 0.1i
  expect_equal(complex %^% 3L, complex %*% complex %*% complex)
  expect_error(complex %^% -1L, "nonnegative integer")
  expect_error(P %^% c(1L, 2L), "nonnegative integer")
  expect_equal(Ppower(matrix(1e200), 2:3), list(matrix(Inf), matrix(Inf)))
  exact <- rbind(a = c(a = 2L, b = 0L), b = c(a = 0L, b = 1L))
  mixed <- Ppower(exact, c(1L, -1L))
  expect_type(mixed[[1L]], "double")
  expect_equal(mixed[[2L]], solve(exact))

  original <- options(matprod = "internal")
  on.exit(options(original))
  expect_identical(Ppower(P, numeric()), list())
  expect_equal(Ppower(P, 3L)[[1L]], P %*% P %*% P)
  expect_error(Ppower(matrix("a"), 1L), "finite numeric entries")
})
