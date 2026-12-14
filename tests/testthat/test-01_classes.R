make_test_matrix <- function() {
  matrix(c(0.7, 0.3,
           0.2, 0.8), nrow = 2, byrow = TRUE,
         dimnames = list(c("A", "B"), c("A", "B")))
}

make_test_chain <- function(a = c("A" = 0.6, "B" = 0.4)) {
  MarkovChain(a = a, P = make_test_matrix())
}


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# StochVec                         ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

test_that("StochVec() constructs a named stochastic vector", {
  observed <- StochVec(c("A" = 0.25, "B" = 0.75))
  expect_s3_class(observed, "StochVec")
  expect_true(is.numeric(observed))
  expect_equal(as.numeric(observed), c(0.25, 0.75))
  expect_identical(names(observed), c("A", "B"))
  expect_true(is.StochVec(observed))
})

test_that("StochVec() accepts zero probabilities", {
  observed <- StochVec(c("A" = 1, "B" = 0))
  expect_s3_class(observed, "StochVec")
  expect_equal(as.numeric(observed), c(1, 0))
})

test_that("StochVec() rejects missing and negative values", {
  expect_error(StochVec(c(NA_real_, 1)), "All values must be finite and non-missing")
  expect_error(StochVec(c(-0.1, 1.1)), "All values must be nonnegative.")
})

test_that("StochVec() rejects vectors that do not sum to one", {
  expect_error(StochVec(c(0.2, 0.7)), "sum to 1")
  expect_error(StochVec(c(0.5, 0.6)), "sum to 1")
})

test_that("StochVec() preserves an existing valid object", {
  x <- StochVec(c("A" = 0.4, "B" = 0.6))
  expect_equal(StochVec(x), x)
  expect_true(is.StochVec(x))
  expect_false(is.StochVec(as.numeric(x)))
})

test_that("validation skips division only for normalized double probabilities", {
  a <- new_StochVec(c(A = 0.25, B = 0.75))
  P <- new_StochMat(make_test_matrix())
  expect_identical(validate_StochVec(a), a)
  expect_identical(validate_StochMat(P), P)

  near <- 1 + 5e-13
  a_near <- new_StochVec(c(A = 0.25, B = near - 0.25))
  P_near <- P
  P_near[1, 1] <- P_near[1, 1] + 5e-13
  expect_identical(validate_StochVec(a_near), a_near / sum(a_near))
  expect_identical(validate_StochMat(P_near), P_near / rowSums(P_near))

  expect_type(StochVec(c(A = 1L, B = 0L)), "double")
  expect_type(StochMat(matrix(1L, 1L, 1L)), "double")

  names(a) <- c("A", "A")
  colnames(P) <- c("B", "A")
  expect_error(validate_StochVec(a), "State names must be unique")
  expect_error(validate_StochMat(P), "Row and column names must be identical")
})

test_that("print.StochVec() prints a summary and returns invisibly", {
  x <- StochVec(c("A" = 0.4, "B" = 0.6))
  output <- capture.output(returned <- print(x))
  expect_match(paste(output, collapse = "\n"), "Stochastic Vector")
  expect_match(paste(output, collapse = "\n"), "length: 2")
  expect_identical(returned, x)
})

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# StochMat                         ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

test_that("StochMat() constructs a stochastic matrix", {
  observed <- StochMat(make_test_matrix())
  expect_s3_class(observed, "StochMat")
  expect_true(is.matrix(observed))
  expect_true(is.numeric(observed))
  expect_identical(dim(observed), c(2L, 2L))
  expect_equal(as.numeric(rowSums(observed)), c(1, 1), tolerance = 1e-12)
  expect_identical(rownames(observed), c("A", "B"))
  expect_identical(colnames(observed), c("A", "B"))
  expect_true(is.StochMat(observed))
})

test_that("StochMat() can construct a matrix from a vector", {
  observed <- StochMat(c(0.7, 0.3, 0.2, 0.8), nrow = 2, byrow = TRUE)
  expect_s3_class(observed, "StochMat")
  expect_identical(dim(observed), c(2L, 2L))
  expect_equal(as.numeric(rowSums(observed)), c(1, 1), tolerance = 1e-12)
})

test_that("StochMat() accepts zero transition probabilities", {
  observed <- StochMat(diag(2))
  expect_s3_class(observed, "StochMat")
  expect_equal(unname(unclass(observed)), diag(2))
})

test_that("StochMat() rejects nonsquare and nonnumeric matrices", {
  expect_error(StochMat(matrix(1 / 3, nrow = 2, ncol = 3)), "square matrix")
  expect_error(StochMat(matrix(letters[1:4], nrow = 2)), "numeric matrix")
})

test_that("StochMat() rejects missing and nonfinite values", {
  P_na <- make_test_matrix()
  P_na[1, 1] <- NA_real_
  P_inf <- make_test_matrix()
  P_inf[1, 1] <- Inf
  expect_error(StochMat(P_na), "finite and non-missing")
  expect_error(StochMat(P_inf), "finite and non-missing")
})

test_that("StochMat() rejects materially negative values", {
  P <- matrix(c(-0.01, 1.01,
                0.20, 0.80), nrow = 2, byrow = TRUE)
  expect_error(StochMat(P), "must be >= 0")
})

test_that("StochMat() clips tiny negative values and renormalizes rows", {
  for (negative in c(-1e-16, -1e-17)) {
    P <- matrix(c(negative, 1 + 5e-13,
                  0.4, 0.6), nrow = 2, byrow = TRUE)
    expect_warning(observed <- StochMat(P),
                   "set to zero and rows were normalized")
    expect_identical(as.numeric(observed[1, ]), c(0, 1))
    expect_equal(as.numeric(rowSums(observed)), c(1, 1), tolerance = 1e-15)
    expect_true(all(observed >= 0))
    expect_identical(P[1, 1], negative)
    expect_silent(is.StochMat(observed))
  }
})

test_that("StochMat() rejects negatives below the new tolerance", {
  for (negative in c(-1.01e-16, -1e-15, -1e-13)) {
    P <- matrix(c(negative, 1, 0.4, 0.6), nrow = 2, byrow = TRUE)
    expect_error(StochMat(P), "must be >= 0")
    expect_false(is.StochMat(new_StochMat(P)))
  }
})

test_that("StochMat() does not warn for nonnegative inputs", {
  expect_no_warning(suppressMessages(StochMat(diag(2))))
  expect_silent(StochMat(make_test_matrix()))
})

test_that("is.StochMat() checks tolerated negatives without changing input", {
  P <- new_StochMat(matrix(c(-1e-17, 1, 0.4, 0.6), 2, byrow = TRUE))
  expect_silent(valid <- is.StochMat(P))
  expect_true(valid)
  expect_identical(P[1, 1], -1e-17)
})

test_that("StochMat() rejects rows that do not sum to one", {
  P <- matrix(c(0.7, 0.2,
                0.2, 0.8), nrow = 2, byrow = TRUE)
  expect_error(StochMat(P), "Row values must sum to 1")
})

test_that("StochMat rejects different row and column names", {
  expect_error(
    StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE,
                    dimnames = list(c("low", "high"), c("down", "up")))),
    "Row and column names must be identical."
  )
})

test_that("set_state_names() fills missing column names when row names are sequential", {
  x <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE,
                       dimnames = list(c("1", "2"), NULL)))
  expect_identical(rownames(x), c("1", "2"))
  expect_identical(colnames(x), c("1", "2"))
})

test_that("set_state_names() fills missing row names when column names are sequential", {
  x <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE,
                       dimnames = list(c("1", "2"), NULL)))
  expect_identical(rownames(x), c("1", "2"))
  expect_identical(colnames(x), c("1", "2"))
})

test_that("StochMat rejects named rows with missing columns when names are nonsequential", {
  expect_error(
    StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE,
                    dimnames = list(c("low", "high"), NULL))),
    "Row and column names must be identical."
  )
})

test_that("StochMat rejects named rows with missing columns when names are nonsequential", {
  expect_error(
    StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE,
                    dimnames = list(NULL, c("low", "high")))),
    "Row and column names must be identical."
  )
})

test_that("is.StochMat() distinguishes matrices from StochMat objects", {
  P <- make_test_matrix()
  expect_false(is.StochMat(P))
  expect_true(is.StochMat(StochMat(P)))
})

test_that("print.StochMat() prints a summary and returns invisibly", {
  P <- StochMat(make_test_matrix())
  output <- capture.output(returned <- print(P))
  expect_match(paste(output, collapse = "\n"), "Stochastic Matrix")
  expect_match(paste(output, collapse = "\n"), "dim: 2 x 2")
  expect_identical(returned, P)
})

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# MarkovChain                      ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

test_that("MarkovChain() constructs its component classes", {
  observed <- make_test_chain()
  expect_s3_class(observed, "MarkovChain")
  expect_s3_class(observed$a, "StochVec")
  expect_s3_class(observed$P, "StochMat")
  expect_identical(names(observed), c("a", "P"))
  expect_identical(attr(observed, "order"), 1L)
  expect_true(is.MarkovChain(observed))
})

test_that("MarkovChain records and validates higher-order histories", {
  for (histories in list(c("a-b", "b-a"), c("a-b-a", "b-a-b"))) {
    order <- length(strsplit(histories[1L], "-", fixed = TRUE)[[1L]])
    initial <- setNames(c(1, 0), histories)
    P <- matrix(c(0, 1, 1, 0), 2, dimnames = list(histories, histories))
    chain <- MarkovChain(initial, P, order = order)
    expect_identical(attr(chain, "order"), order)
    expect_identical(get_state_names(chain), c("a", "b"))
    expect_identical(get_state_names(chain$P), c("a", "b"))
    expect_identical(get_histories(chain$P), histories)
    expect_identical(nstates(chain), 2L)
    expect_true(is.MarkovChain(chain))
    expect_identical(MarkovChainList(list(chain))[[1L]], chain)
    expect_match(paste(capture.output(print(chain)), collapse = "\n"),
                 paste("Order:", order))
  }
})

test_that("higher-order state names reject missing or extra separators", {
  for (label in c("a", "a-b-c", "-b", "a-", "a--b", "a-b-")) {
    P <- matrix(1, dimnames = list(label, label))
    expect_error(MarkovChain(setNames(1, label), P, order = 2L),
                 "Invalid history state name.*order 2.*exactly 2 nonempty")
  }
  expect_error(MarkovChain(1, matrix(1), order = 2L),
               "Invalid history state name.*order 2")
  expect_error(MarkovChain(c("b-a" = 0, "a-b" = 1),
                          matrix(c(0, 1, 1, 0), 2,
                                 dimnames = list(c("a-b", "b-a"),
                                                 c("a-b", "b-a"))),
                          order = 2L),
               "identical state names")
})

test_that("positive transitions must follow the shift rule", {
  histories <- c("a-b", "b-a")
  P <- matrix(c(0, 1, 1, 0), 2, dimnames = list(histories, histories))
  chain <- MarkovChain(setNames(c(1, 0), histories), P, order = 2L)
  chain$P[1L, ] <- c(1e-30, 1)
  expect_false(is.MarkovChain(chain))
  expect_error(validate_MarkovChain(chain),
               "Invalid order-2 transition from .*a-b.* to .*a-b.*shift")

  histories <- c("a-b-c", "b-c-a", "c-a-b")
  P <- diag(3)[c(2, 3, 1), ]
  dimnames(P) <- list(histories, histories)
  chain <- MarkovChain(setNames(c(1, 0, 0), histories), P, order = 3L)
  expect_equal(as.numeric(stat(chain)), rep(1 / 3, 3))
  P[1L, ] <- c(0, 0, 1)
  expect_error(MarkovChain(chain$a, P, order = 3L),
               "Invalid order-3 transition from .*a-b-c.* to .*c-a-b.*shift")

  single <- matrix(1, dimnames = list("a-a", "a-a"))
  expect_true(is.MarkovChain(MarkovChain(c("a-a" = 1), single, order = 2L)))
})

test_that("order validation and legacy order-one handling are consistent", {
  for (invalid in list(NULL, NA, Inf, 0L, 1.5, c(1, 2), "2", 2 + 0i,
                       matrix(2), .Machine$integer.max + 1)) {
    expect_error(MarkovChain(1, matrix(1), order = invalid),
                 "single positive integer")
  }
  first_order <- MarkovChain(c("a-b" = 1),
                            matrix(1, dimnames = list("a-b", "a-b")))
  attr(first_order, "order") <- NULL
  expect_true(is.MarkovChain(first_order))
  expect_identical(attr(validate_MarkovChain(first_order), "order"), 1L)
  expect_identical(get_state_names(first_order), "a-b")
  attr(first_order, "order") <- 1.5
  expect_false(is.MarkovChain(first_order))
})

test_that("MarkovChain() does not accept different state names", {
  expect_error(MarkovChain(a = c("A" = 1, "B" = 0), P = diag(2)))
})

test_that("MarkovChain() accepts zero initial and transition probabilities", {
  observed <- MarkovChain(a = c("A" = 1, "B" = 0),
                          P = matrix(c(1, 0, 0, 1), nrow = 2,
                                     dimnames = list(c("A", "B"), c("A", "B"))))
  expect_equal(as.numeric(observed$a), c(1, 0))
  expect_equal(unname(unclass(observed$P)), diag(2))
})

test_that("MarkovChain() propagates component validation errors", {
  expect_error(MarkovChain(a = c(0.4, 0.4), P = make_test_matrix()), "sum to 1")
  invalid_P <- matrix(c(0.7, 0.1, 0.2, 0.8), nrow = 2, byrow = TRUE)
  expect_error(MarkovChain(a = c(0.5, 0.5), P = invalid_P),
               "Row values must sum to 1")
})

test_that("is.MarkovChain() distinguishes lists from MarkovChain objects", {
  chain <- make_test_chain()
  plain <- unclass(chain)
  expect_true(is.MarkovChain(chain))
  expect_false(is.MarkovChain(plain))
})

test_that("print.MarkovChain() prints both components and returns invisibly", {
  chain <- make_test_chain()
  output <- capture.output(returned <- print(chain))
  text <- paste(output, collapse = "\n")
  expect_match(text, "Markov Chain")
  expect_match(text, "States (2): A, B", fixed = TRUE)
  expect_match(text, "Initial distribution")
  expect_match(text, "Transition matrix")
  expect_identical(returned, chain)
})

test_that("MarkovChain() can declare the matrix state order", {
  a <- c(z = 0.6, a = 0.4)
  P <- matrix(c(0.7, 0.3, 0.2, 0.8), 2L, byrow = TRUE,
              dimnames = list(names(a), names(a)))
  plain <- MarkovChain(a, P)
  ranked <- MarkovChain(a, P, ordered = TRUE)
  ascending <- MarkovChain(a, P, ordered = TRUE, direction = "ascending")

  expect_null(attr(plain, "ordered_state_levels", exact = TRUE))
  expect_identical(attr(ranked, "ordered_state_levels", exact = TRUE), c("z", "a"))
  expect_identical(ranked$P, plain$P)
  expect_identical(ranked$a, plain$a)
  expect_output(print(plain), "States (2): z, a", fixed = TRUE)
  expect_output(print(ranked), "States (2): z > a", fixed = TRUE)
  expect_output(print(ascending), "States (2): z < a", fixed = TRUE)
  expect_identical(ascending$P, ranked$P)
  expect_error(MarkovChain(a, P, ordered = TRUE, direction = "sideways"), "descending.*ascending")

  for (bad in list(NA, NULL, 1, "TRUE", c(TRUE, FALSE), matrix(TRUE))) {
    expect_error(MarkovChain(a, P, ordered = bad),
                 "`ordered` must be a single non-missing logical value.", fixed = TRUE)
  }
})

test_that("printing distinguishes original states from histories", {
  histories <- c("b-b", "b-a", "a-b", "a-a")
  P <- matrix(c(0.6, 0.4, 0, 0,
                0, 0, 0.3, 0.7,
                0.8, 0.2, 0, 0,
                0, 0, 0.1, 0.9), 4, byrow = TRUE,
              dimnames = list(histories, histories))
  x <- MarkovChain(setNames(rep(0.25, 4), histories), P, order = 2L)
  output <- paste(capture.output(returned <- print(x)), collapse = "\n")
  expect_match(output, "States (2): b, a", fixed = TRUE)
  expect_match(output, "Number of histories: 4")
  expect_identical(returned, x)
  ranked <- MarkovChain(x$a, x$P, order = 2L, ordered = TRUE)
  expect_output(print(ranked), "States (2): b > a", fixed = TRUE)
  expect_identical(get_histories(ranked), histories)
})

test_that("printing uses factor levels for ordered states", {
  x <- factor(c("high", "low", "high", "low"), c("low", "high"),
              ordered = TRUE)
  expect_output(print(fit(x)), "States (2): high > low", fixed = TRUE)
  expect_output(print(fit(x, order = 2L)), "States (2): high > low",
                fixed = TRUE)
  expect_output(print(fit(x, direction = "ascending")), "States (2): low < high",
                fixed = TRUE)
})

test_that("MarkovChain requires exactly the elements a and P", {
  a <- StochVec(c("A" = 0.5, "B" = 0.5))
  P <- StochMat(make_test_matrix())
  malformed <- structure(
    list(a = a, P = P, b = a),
    class = c("MarkovChain", "list")
  )
  expect_error(validate_MarkovChain(malformed))
})

test_that("MarkovChain requires identical state names in a and P", {
  a <- StochVec(c("A" = 0.3, "B" = 0.7))
  P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE,
                       dimnames = list(c("low", "high"), c("low", "high"))))
  expect_error(MarkovChain(a, P),
               "The initial distribution and transition matrix must have identical state names.")
})

test_that("MarkovChain requires compatible vector and matrix dimensions", {
  expect_error(MarkovChain(a = c(0.5, 0.5), P = diag(3)))
})

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# MarkovChainList                  ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

test_that("MarkovChainList() constructs a list of Markov chains", {
  first <- make_test_chain(c("A" = 1, "B" = 0))
  second <- make_test_chain(c("A" = 0, "B" = 1))
  observed <- MarkovChainList(list(first = first, second = second))
  expect_s3_class(observed, "MarkovChainList")
  expect_length(observed, 2)
  expect_identical(names(observed), c("first", "second"))
  expect_true(all(vapply(observed, is.MarkovChain, logical(1))))
})

test_that("MarkovChainList() rejects nonlists and invalid elements", {
  expect_error(MarkovChainList(make_test_chain()))
  expect_error(MarkovChainList(list(make_test_chain(), "not a chain")),
               "MarkovChain")
})

test_that("subsetting MarkovChainList preserves its class", {
  chains <- MarkovChainList(list(
    first = make_test_chain(c("A" = 1, "B" = 0)),
    second = make_test_chain(c("A" = 0, "B" = 1))
  ))
  observed <- chains[2]
  expect_s3_class(observed, "MarkovChainList")
  expect_length(observed, 1)
  expect_identical(names(observed), "second")
  expect_s3_class(observed[[1]], "MarkovChain")
})

test_that("MarkovChain validation returns cleaned components", {
  chain <- make_test_chain(c("A" = 1, "B" = 0))
  chain$a[1] <- 1 + 5e-13
  chain$P[1, ] <- c(-1e-17, 1 + 5e-13)
  original <- chain

  cleaned <- validate_MarkovChain(chain)

  expect_identical(as.numeric(cleaned$a), c(1, 0))
  expect_identical(as.numeric(cleaned$P[1, ]), c(0, 1))
  expect_equal(as.numeric(rowSums(cleaned$P)), c(1, 1), tolerance = 1e-15)
  expect_identical(names(cleaned$a), names(chain$a))
  expect_identical(dimnames(cleaned$P), dimnames(chain$P))
  expect_true(is.MarkovChain(cleaned))
  expect_identical(chain, original)
})

test_that("MarkovChainList subsetting rejects invalid resulting elements", {
  chains <- MarkovChainList(list(first = make_test_chain()))
  for (index in list(2, NA_integer_, "missing", c(TRUE, TRUE))) {
    expect_error(chains[index], "valid MarkovChain")
  }
  chains[[1]]$a[1] <- -1
  expect_error(chains[1], "valid MarkovChain")
})

test_that("MarkovChainList subsetting preserves valid empty and repeated subsets", {
  chains <- MarkovChainList(list(first = make_test_chain(),
                               second = make_test_chain()))
  for (index in list(integer(), FALSE, -c(1, 2))) {
    observed <- chains[index]
    expect_s3_class(observed, "MarkovChainList")
    expect_length(observed, 0)
  }
  expect_identical(chains[], chains)
  expect_identical(chains["second"], chains[2])
  repeated <- chains[c(2, 1, 2)]
  expect_identical(names(repeated), c("second", "first", "second"))
  expect_true(all(vapply(repeated, is.MarkovChain, logical(1))))
})

test_that("MarkovChain validation rejects corrupted components", {
  for (component in c("a", "P")) {
    for (value in c(-1, 2, NA_real_, Inf)) {
      chain <- make_test_chain()
      chain[[component]][1] <- value
      expect_false(is.MarkovChain(chain))
      expect_error(validate_MarkovChain(chain), "must be a valid")
      expect_error(sim(2, chain), "must be a valid")
      expect_error(MarkovChainList(list(chain)), "valid MarkovChain")
    }
    chain <- make_test_chain()
    chain[[component]] <- unclass(chain[[component]])
    expect_false(is.MarkovChain(chain))
  }
})

test_that("MarkovChain validation requires exactly one a and one P", {
  chain <- make_test_chain()
  malformed <- list(
    chain["a"],
    chain["P"],
    list(a = chain$a, a = chain$a),
    list(a = chain$a, P = chain$P, a = chain$a),
    unname(unclass(chain))
  )
  for (x in malformed) {
    class(x) <- c("MarkovChain", "list")
    expect_false(is.MarkovChain(x))
    expect_error(validate_MarkovChain(x), "exactly two elements")
  }
  expect_error(validate_MarkovChain(unclass(chain)), "MarkovChain object")
  reversed <- structure(unclass(chain)[c("P", "a")],
                        class = c("MarkovChain", "list"))
  expect_true(is.MarkovChain(reversed))
})

test_that("stochastic constructors reject invalid state labels", {
  invalid_names <- list(c("A", "A"), c("A", NA_character_), c("A", ""))
  for (labels in invalid_names) {
    expect_error(StochVec(setNames(c(0.4, 0.6), labels)), "State names")
    P <- make_test_matrix()
    dimnames(P) <- list(labels, labels)
    expect_error(StochMat(P), "State names")
  }
  expect_error(StochMat(matrix(numeric(), 0, 0)), "non-empty")
  expect_error(StochVec(numeric()))
})

test_that("MarkovChainList() accepts an empty list", {
  observed <- MarkovChainList(list())
  expect_s3_class(observed, "MarkovChainList")
  expect_length(observed, 0)
})
test_that("show methods print stochastic vectors, matrices and chains", {
  x <- MarkovChain(c(1, 0), diag(2L))
  expect_output(methods::show(x$a), "Stochastic Vector")
  expect_output(methods::show(x$P), "Stochastic Matrix")
  expect_output(methods::show(x), "Markov Chain")
  expect_error(StochVec("1"), "Input must be numeric")
})
test_that("summary separates original states and communicating history classes", {
  histories <- c("a-a", "a-b", "b-b")
  P <- rbind(c(0.5, 0.5, 0), c(0, 0, 1), c(0, 0, 1))
  dimnames(P) <- list(histories, histories)
  x <- MarkovChain(setNames(c(1, 0, 0), histories), P, order = 2L)
  result <- summary(x)
  expect_s3_class(result, "summary.MarkovChain")
  expect_identical(result$states, c("a", "b"))
  expect_identical(result$histories, histories)
  expect_identical(result$recurrent_classes, list("b-b"))
  expect_identical(result$transient_classes, list("a-a", "a-b"))
  expect_false(result$stationary_start)
  expect_output(print(result), "Recurrent classes: 1")
  expect_output(print(result), "Stationary initial distribution: no")
})

test_that("summary identifies a stationary start even for a reducible chain", {
  P <- rbind(c(0.7, 0.3), c(0, 1))
  result <- summary(MarkovChain(c(0, 1), P))
  expect_true(result$stationary_start)
  expect_output(print(result), "Stationary initial distribution: yes")
})
