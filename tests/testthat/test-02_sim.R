test_that("sim() returns the requested number of observations", {
  chain <- MarkovChain(a = c("A" = 1, "B" = 0),
                       P = matrix(
                         c(0, 1, 1, 0),
                         nrow = 2,
                         byrow = TRUE,
                         dimnames = list(c("A", "B"), c("A", "B"))
                       ))
  observed <- sim(6, chain)
  expect_length(observed, 6)
})

test_that("sim() follows deterministic transitions exactly", {
  chain <- MarkovChain(a = c("A" = 1, "B" = 0),
                       P = matrix(
                         c(0, 1, 1, 0),
                         nrow = 2,
                         byrow = TRUE,
                         dimnames = list(c("A", "B"), c("A", "B"))
                       ))
  observed <- sim(6, chain)
  expected <- ordered(c("A", "B", "A", "B", "A", "B"), levels = c("A", "B"))
  expect_identical(observed$states, expected)
})

test_that("sim() draws the first state from the initial distribution", {
  chain <- MarkovChain(a = c("A" = 0, "B" = 1),
                       P = matrix(
                         c(1, 0, 0, 1),
                         nrow = 2,
                         byrow = TRUE,
                         dimnames = list(c("A", "B"), c("A", "B"))
                       ))
  observed <- sim(5, chain)
  expected <- ordered(rep("B", 5), levels = c("A", "B"))
  expect_identical(observed$states, expected)
})

test_that("sim() returns an ordered factor with all state levels", {
  chain <- MarkovChain(
    a = c("unvisited" = 0, "visited" = 1),
    P = matrix(
      c(1, 0, 0, 1),
      nrow = 2,
      byrow = TRUE,
      dimnames = list(c("unvisited", "visited"), c("unvisited", "visited"))
    )
  )
  observed <- sim(4, chain)
  expect_s3_class(observed, "MarkovPath")
  expect_s3_class(observed, "factor")
  expect_identical(observed$step, 1:4)
  expect_identical(observed[2:3]$step, 2:3)
  expect_true(is.ordered(observed))
  expect_identical(levels(observed), c("unvisited", "visited"))
  expect_identical(as.character(observed), rep("visited", 4))
})

test_that("sim() preserves the Markov chain state ordering", {
  chain <- MarkovChain(a = c("z" = 1, "a" = 0),
                       P = matrix(
                         c(0, 1, 1, 0),
                         nrow = 2,
                         byrow = TRUE,
                         dimnames = list(c("z", "a"), c("z", "a"))
                       ))
  observed <- sim(4, chain)
  expected <- ordered(c("z", "a", "z", "a"), levels = c("z", "a"))
  expect_identical(observed$states, expected)
})

test_that("sim() handles a one-state chain", {
  chain <- MarkovChain(a = c("only" = 1),
                       P = matrix(
                         1,
                         nrow = 1,
                         ncol = 1,
                         dimnames = list("only", "only")
                       ))
  observed <- sim(5, chain)
  expected <- ordered(rep("only", 5), levels = "only")
  expect_identical(observed$states, expected)
})

test_that("sim() handles a trajectory of length one", {
  chain <- MarkovChain(a = c("A" = 1, "B" = 0),
                       P = matrix(
                         c(0, 1, 1, 0),
                         nrow = 2,
                         byrow = TRUE,
                         dimnames = list(c("A", "B"), c("A", "B"))
                       ))
  observed <- sim(1, chain)
  expected <- ordered("A", levels = c("A", "B"))
  expect_identical(observed$states, expected)
})

test_that("sim() is reproducible when the random seed is fixed", {
  chain <- MarkovChain(
    a = c("A" = 0.4, "B" = 0.6),
    P = matrix(
      c(0.7, 0.3, 0.2, 0.8),
      nrow = 2,
      byrow = TRUE,
      dimnames = list(c("A", "B"), c("A", "B"))
    )
  )
  set.seed(123)
  first_path <- sim(20, chain)
  set.seed(123)
  second_path <- sim(20, chain)
  expect_identical(first_path, second_path)
})

test_that("first-order simulation preserves weighted draws and the RNG state", {
  states <- c("first", "second", "third")
  P <- rbind(c(.5, .25, .25), c(.875, 0, .125), c(.5, .5, 0))
  dimnames(P) <- list(states, states)
  a <- setNames(c(.25, .25, .5), states)
  x <- MarkovChain(a, P)
  sizes <- c(41L, 19L, 1L)

  set.seed(193)
  expected <- lapply(sizes, function(size) {
    indices <- integer(size)
    indices[1L] <- sample.int(3L, 1L, prob = a)
    for (i in seq_len(size - 1L)) {
      indices[i + 1L] <- sample.int(3L, 1L, prob = P[indices[i], ])
    }
    states[indices]
  })
  final_seed <- .Random.seed
  set.seed(193)
  expect_identical(lapply(sim(sizes, x, initial = rev(a)), as.character), expected)
  expect_identical(.Random.seed, final_seed)

  set.seed(193)
  initial_seed <- .Random.seed
  expect_identical(sim(1L, x, initial = states[2L])$states,
                   ordered(states[2L], levels = states))
  expect_identical(.Random.seed, initial_seed)
})

test_that("sim() produces only valid states", {
  chain <- MarkovChain(
    a = c("A" = 0.4, "B" = 0.6),
    P = matrix(
      c(0.7, 0.3, 0.2, 0.8),
      nrow = 2,
      byrow = TRUE,
      dimnames = list(c("A", "B"), c("A", "B"))
    )
  )
  set.seed(321)
  observed <- sim(100, chain)
  expect_false(anyNA(observed))
  expect_true(all(as.character(observed) %in% c("A", "B")))
})

test_that("sim() uses corrected probabilities for tolerated negative roundoff", {
  chain <- MarkovChain(c(1, 0), matrix(c(0, 1, 1, 0), 2, byrow = TRUE))
  chain$P[1, ] <- c(-1e-17, 1)
  observed <- sim(4, chain)
  expect_identical(observed$states, ordered(c("1", "2", "1", "2"),
                                     levels = c("1", "2")))
  expect_identical(as.numeric(chain$P[1, ]), c(-1e-17, 1))
})

test_that("sim() rejects objects that are not Markov chains", {
  expect_error(sim(5, list(a = 1, P = matrix(1))))
  expect_error(sim(5, NULL))
})

test_that("sim() requires m to be a positive integer", {
  chain <- MarkovChain(a = c("A" = 1, "B" = 0),
                       P = matrix(
                         c(0, 1, 1, 0),
                         nrow = 2,
                         byrow = TRUE,
                         dimnames = list(c("A", "B"), c("A", "B"))
                       ))
  invalid_m <- list(
    0, -1, 1.5, NA_real_, Inf, "5", TRUE, numeric(), c(2, NA), matrix(2)
  )
  for (value in invalid_m) {
    expect_error(sim(value, chain),
                 "`m` must contain positive integers",
                 info = paste("`m` should be rejected:",
                              paste(value, collapse = ", ")))
  }
})

test_that("sim() returns independent paths in rows in seeded draw order", {
  states <- c("z", "a")
  P <- matrix(c(0.7, 0.3, 0.2, 0.8), 2, byrow = TRUE,
              dimnames = list(states, states))
  chain <- MarkovChain(c(z = 0.4, a = 0.6), P)

  set.seed(123)
  paths <- sim(m = 7, x = chain, n = 4)
  set.seed(123)
  expect_identical(path_state_matrix(paths), t(replicate(4, as.character(sim(7, chain)))))
  expect_s3_class(paths, "MarkovPaths")
  expect_true(is.matrix(paths))
  expect_identical(dim(paths), c(4L, 7L))
  expect_identical(paths$step, 1:7)
  expect_identical(paths[, 2:4]$step, 2:4)

  set.seed(123)
  path <- sim(7, chain, n = 1)
  expect_identical(path, paths[[1L]])
})

test_that("sim() returns paths that fit() can pool without crossing boundaries", {
  P <- matrix(c(0, 1, 1, 0), 2, byrow = TRUE,
              dimnames = list(c("A", "B"), c("A", "B")))
  chain <- MarkovChain(c(A = 1, B = 0), P)
  paths <- sim(3, chain, n = 5)

  expect_identical(path_state_matrix(paths), matrix(rep(c("A", "B", "A"), each = 5), 5, 3))
  expect_identical(fit(paths)$P, chain$P)
  expect_identical(fit(paths)$a, chain$a)
  expect_identical(path_state_matrix(sim(1, chain, n = 5)), matrix("A", nrow = 5, ncol = 1))

  single_state <- MarkovChain(c(only = 1), matrix(1, dimnames = list("only", "only")))
  expect_identical(path_state_matrix(sim(4, single_state, n = 3)), matrix("only", 3, 4))
})

test_that("sim() requires n to be a single positive integer", {
  chain <- MarkovChain(c(1, 0), matrix(c(0, 1, 1, 0), 2, byrow = TRUE))
  invalid <- list(0, -1, 1.5, NA_real_, NaN, Inf, "5", TRUE, NULL,
                  numeric(), c(2, 3), matrix(2), .Machine$integer.max + 1)
  for (n in invalid) {
    expect_error(sim(5, chain, n = n), "`n` must be a single positive integer")
  }
})

test_that("sim() emits original states using the full starting history", {
  histories <- c("a-b", "b-a", "b-b")
  P <- diag(3)[c(2, 1, 3), ]
  dimnames(P) <- list(histories, histories)
  x <- MarkovChain(setNames(c(1, 0, 0), histories), P, order = 2L)
  expect_identical(sim(5, x)$states, ordered(c("a", "b", "a", "b", "a"),
                                     levels = c("a", "b")))
  expect_identical(sim(2, x)$states, ordered(c("a", "b"), levels = c("a", "b")))
  expect_identical(path_state_matrix(sim(4, x, n = 2, initial = "b-b")), matrix("b", 2, 4))
  expect_error(sim(1, x), "at least the chain order")
  expect_error(sim(5, x, initial = "b"), "state or history name")
  expect_error(sim(5, x, initial = NA_character_), "state or history name")
})

test_that("higher-order paths use the same seeded draws in batch or alone", {
  histories <- c("a-b-c", "b-c-a", "c-a-b")
  P <- diag(3)[c(2, 3, 1), ]
  dimnames(P) <- list(histories, histories)
  x <- MarkovChain(setNames(c(0.25, 0.25, 0.5), histories), P, order = 3L)
  expect_identical(as.character(sim(5, x, initial = "c-a-b")),
                   c("c", "a", "b", "c", "a"))
  set.seed(123)
  paths <- sim(7, x, n = 4)
  set.seed(123)
  expect_identical(path_state_matrix(paths), t(replicate(4, as.character(sim(7, x)))))
  expect_s3_class(paths, "MarkovPaths")
  expect_true(is.matrix(paths))
  expect_identical(dim(paths), c(4L, 7L))
  expect_identical(paths$step, 1:7)
  expect_identical(paths[, 2:4]$step, 2:4)
})

test_that("first-order simulation reads literal state labels", {
  x <- MarkovChain(c("a-b" = 1), matrix(1, dimnames = list("a-b", "a-b")))
  expect_identical(sim(2, x, initial = "a-b")$states,
                   ordered(c("a-b", "a-b"), levels = "a-b"))
})

test_that("weighted higher-order simulation preserves draws and RNG state", {
  histories <- c("a-a", "a-b", "b-a", "b-b")
  P <- rbind(c(.25, .75, 0, 0), c(0, 0, .5, .5),
             c(.75, .25, 0, 0), c(0, 0, .25, .75))
  dimnames(P) <- list(histories, histories)
  x <- MarkovChain(setNames(c(.25, .25, 0, .5), histories), P, order = 2L)
  components <- strsplit(histories, "-", fixed = TRUE)
  sizes <- c(2L, 41L, 19L)

  set.seed(193)
  expected <- lapply(sizes, function(size) {
    state <- sample.int(4L, 1L, prob = x$a)
    path <- c(components[[state]], character(size - 2L))
    for (step in seq_len(size - 2L)) {
      state <- sample.int(4L, 1L, prob = P[state, ])
      path[step + 2L] <- components[[state]][2L]
    }
    path
  })
  final_seed <- .Random.seed
  set.seed(193)
  expect_identical(lapply(sim(sizes, x), as.character), expected)
  expect_identical(.Random.seed, final_seed)

  set.seed(193)
  initial_seed <- .Random.seed
  expect_identical(sim(2L, x, initial = "b-a")$states, ordered(c("b", "a"), c("a", "b")))
  expect_identical(.Random.seed, initial_seed)
})

test_that("sim pairs unequal lengths with starting histories in path order", {
  histories <- c("a-b", "b-a", "b-b")
  P <- diag(3)[c(2, 1, 3), ]
  dimnames(P) <- list(histories, histories)
  x <- MarkovChain(setNames(c(1, 0, 0), histories), P, order = 2L)
  paths <- sim(c(5, 2, 4), x, initial = c("a-b", "b-a", "b-b"))
  expect_true(all(vapply(paths, inherits, logical(1), "MarkovPath")))
  expect_identical(lapply(paths, function(row) row$step), list(1:5, 1:2, 1:4))
  expect_identical(lapply(paths, as.character), list(c("a", "b", "a", "b", "a"), c("b", "a"),
                               rep("b", 4)))
  expect_equal(stats::logLik(x, paths, by_path = TRUE), rep(0, 3))
  expect_identical(path_state_matrix(sim(c(2, 2), x, initial = c("a-b", "b-a"))),
                   rbind(c("a", "b"), c("b", "a")))
  expect_identical(path_state_matrix(sim(3, x, initial = c("a-b", "b-b"))),
                   rbind(c("a", "b", "a"), rep("b", 3)))
  expect_identical(lapply(sim(c(2, 3), x, n = 2, initial = "b-b"), as.character),
                   list(rep("b", 2), rep("b", 3)))
  expect_error(sim(c(2, 3), x, n = 1), "`m` must have length")
  expect_error(sim(c(2, 3), x, initial = rep("b-b", 3)), "`m` must have length")
  expect_error(sim(2, x, n = 3, initial = c("a-b", "b-b")), "`initial` must have length")
  expect_error(sim(c(2, 1), x), "at least the chain order")
  expect_error(sim(2, x, initial = c("a-b", NA_character_)), "state or history names")
})

test_that("matched simulation preserves the seeded sequence of draws", {
  x <- MarkovChain(c(0.4, 0.6), matrix(c(0.7, 0.3, 0.2, 0.8), 2, byrow = TRUE))
  sizes <- c(1L, 8L, 6L)
  starts <- c("2", "1", "2")
  set.seed(123)
  fixed <- sim(sizes, x, initial = starts)
  set.seed(123)
  expect_identical(fixed, Map(function(m, start) sim(m, x, initial = start),
                              sizes, starts))
  set.seed(888)
  drawn <- sim(sizes, x)
  set.seed(888)
  expect_identical(drawn, lapply(sizes, function(m) sim(m, x)))
})

test_that("sim draws initial states from a supplied distribution", {
  states <- c("b", "a", "c")
  P <- diag(3)
  dimnames(P) <- list(states, states)
  x <- MarkovChain(c(b = 1, a = 0, c = 0), P)
  initial <- c(c = 0.25, a = 0.75, b = 0)
  set.seed(208)
  actual <- sim(1, x, n = 20, initial = initial)
  set.seed(208)
  expected <- replicate(20, states[sample.int(3, 1, prob = c(0, 0.75, 0.25))])
  expect_identical(path_state_matrix(actual), matrix(expected, ncol = 1L))

  expect_identical(sim(2, x, initial = c(0, 1, 0))$states, ordered(c("a", "a"), states))
  expect_identical(lapply(sim(c(1, 2), x, initial = c(0, 1, 0)), as.character), list("a", c("a", "a")))
  expect_identical(sim(1, x, initial = c(c = 0, a = 1 + 5e-13, b = 0))$states,
                   ordered("a", states))
  expect_identical(sim(1, x)$states, ordered("b", states))
})

test_that("sim uses history probabilities for higher-order chains", {
  histories <- c("a-b", "b-a")
  P <- matrix(c(0, 1, 1, 0), 2, dimnames = list(histories, histories))
  x <- MarkovChain(c("a-b" = 1, "b-a" = 0), P, order = 2L)
  expect_identical(sim(3, x, initial = c("b-a" = 1, "a-b" = 0))$states,
                   ordered(c("b", "a", "b"), c("a", "b")))
  set.seed(619)
  stationary <- sim(2, x, n = 12, initial = stat(x))
  set.seed(619)
  expect_identical(stationary, sim(2, x, n = 12, initial = c(0.5, 0.5)))
  expect_error(sim(3, x, initial = c(a = 0.5, b = 0.5)), "must match.*history names")
})

test_that("sim rejects malformed initial probability vectors before drawing", {
  x <- MarkovChain(c(1, 0), diag(2))
  for (value in list(numeric(), 1, matrix(c(1, 0), 1), c(1 + 0i, 0 + 0i))) {
    expect_error(sim(1, x, initial = value), "one probability per state or history")
  }
  for (value in list(c("1" = 0.5, "1" = 0.5), c("1" = 0.5, "3" = 0.5),
                     setNames(c(0.5, 0.5), c("1", NA)))) {
    expect_error(sim(1, x, initial = value), "Names of `initial` must match")
  }
  set.seed(123)
  before <- .Random.seed
  expect_error(sim(1, x, initial = c(0.5, 0.4)), "sum to 1")
  expect_error(sim(1, x, initial = c(1.1, -0.1)), "nonnegative")
  expect_error(sim(1, x, initial = c(NA, Inf)), "finite and non-missing")
  expect_identical(.Random.seed, before)
})
test_that("native and subclass simulations agree in values and RNG state", {
  P <- rbind(c(0.4, 0.4, 0.2), c(0.3, 0.7, 0), c(0.8, 0, 0.2))
  chain <- MarkovChain(c(0.2, 0.3, 0.5), P)
  subclass <- chain
  class(subclass$P) <- c("extended_StochMat", class(subclass$P))

  set.seed(42)
  expected <- sim(c(1L, 9L, 3L), chain)
  after <- .Random.seed
  set.seed(42)
  expect_identical(sim(c(1L, 9L, 3L), subclass), expected)
  expect_identical(.Random.seed, after)

  set.seed(14)
  expected <- sim(12L, chain, initial = "3")
  after <- .Random.seed
  set.seed(14)
  expect_identical(sim(12L, subclass, initial = "3"), expected)
  expect_identical(.Random.seed, after)
})

test_that("ordered simulations compare states in either ranking direction", {
  states <- c("good", "bad")
  P <- matrix(c(0, 1, 1, 0), 2L, dimnames = list(states, states))
  a <- c(good = 1, bad = 0)
  descending <- MarkovChain(a, P, ordered = TRUE)
  ascending <- MarkovChain(a, P, ordered = TRUE, direction = "ascending")
  single <- sim(3L, descending, initial = "good")
  reverse <- sim(3L, ascending, initial = "good")
  expect_identical(as.character(single), as.character(reverse))
  expect_true(single[1L] > single[2L])
  expect_true(reverse[1L] < reverse[2L])
  expect_identical(levels(single), c("bad", "good"))
  panel <- sim(3L, descending, n = 2L, initial = "good")
  expect_identical(panel[[2L]], single)
  expect_identical(sim(c(3L, 4L), descending, initial = "good")[[1L]], single)
  expect_output(print(fit(panel)), "States (2): good > bad", fixed = TRUE)
  expect_output(print(fit(panel, direction = "ascending")),
                "States (2): bad < good", fixed = TRUE)

  histories <- c("good-bad", "bad-good")
  dimnames(P) <- list(histories, histories)
  higher <- MarkovChain(setNames(c(1, 0), histories), P, order = 2L, ordered = TRUE)
  higher_paths <- sim(3L, higher, n = 2L, initial = "good-bad")
  expect_true(higher_paths[[1L]][1L] > higher_paths[[1L]][2L])
})
