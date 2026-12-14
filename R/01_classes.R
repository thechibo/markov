# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Classes                                                                   ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Stochastic Vector                ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

#' @rdname StochVec
#' @keywords internal
new_StochVec <- function(...) {
  x <- c(...)
  structure(x, class = c("StochVec", "numeric"))
}

#' @rdname StochVec
#' @keywords internal
validate_StochVec <- function(x, tol = 1e-12) {
  if (!is_probability_numeric(x)) {
    stop("Input must be numeric.", call. = FALSE)
  }

  if (anyNA(x) || any(!is.finite(x))) {
    stop("All values must be finite and non-missing.", call. = FALSE)
  }

  if (any(x < 0)) {
    stop("All values must be nonnegative.", call. = FALSE)
  }

  total <- sum(x)
  if (abs(total - 1) > tol) {
    stop(
      sprintf("Values must sum to 1 within %g. Observed sum: %.17g.", tol, total),
      call. = FALSE
    )
  }

  # Set and check the state names
  x <- set_state_names(x)

  # Normalize even at one ulp from unity. A later matrix power can amplify
  # an otherwise insignificant row-sum error.
  x / total
}

#' @title Stochastic Vector Class
#'
#' @description
#' Construct and validate a stochastic vector of finite, nonnegative
#' probabilities supplied as ordinary numeric values or existing
#' `StochVec` objects. The returned object has S3 class `"StochVec"`.
#'
#' @details
#' If the sum differs from one by at most `1e-12`, `StochVec()` divides
#' every entry by that sum without a warning. A larger deviation is an error.
#'
#' @section Validation:
#' A valid `StochVec` must satisfy all of:
#' \itemize{
#'   \item all entries are finite and nonnegative
#'   \item the sum is within `1e-12` of one
#'   \item state names are unique, non-missing, and non-empty
#' }
#'
#' @param ... For the constructors, numeric values combined into a flat vector.
#'   For the print method, additional arguments passed to [base::print()].
#' @param x An object to check with `is.StochVec()`, or a `StochVec` to validate
#'   or print.
#' @param tol Nonnegative numeric tolerance for the absolute difference between
#'   the sum and one. The validator defaults to `1e-12`.
#' @param digits Number of significant digits used to round displayed values.
#'   Defaults to `getOption("digits")`.
#'
#' @return
#' The constructors and validator return a numeric vector of class
#' `"StochVec"`. `is.StochVec()` returns a single logical value. The print method
#' invisibly returns the validated vector.
#'
#' @references
#' Norris, J. R. (1997). \emph{Markov Chains}. Cambridge University Press,
#' Section 1.1 (initial distributions). \doi{10.1017/CBO9780511810633}.
#'
#' @importFrom utils capture.output
#' @examples
#' StochVec(0.2, 0.3, 0.5)
#' x <- StochVec(c(0.1, 0.9))
#'
#' # check validity / class
#' is.StochVec(x)
#'
#' @seealso [new_StochVec()], [validate_StochVec()], [is.StochVec()]
#' @export
StochVec <- function(...) {
  unsupported_class <- function(value) is.object(value) && !is_probability_numeric(value)
  if (any(vapply(list(...), unsupported_class, logical(1)))) {
    stop("Input must be numeric. Supply ordinary numeric probabilities or a StochVec.",
         call. = FALSE)
  }
  validate_StochVec(new_StochVec(...))
}

#' @rdname StochVec
#' @export
is.StochVec <- function(x) {
  tryCatch(
    {
      suppressMessages(validate_StochVec(x))
      inherits(x, "StochVec")
    },
    error = function(e) { FALSE }
  )
}


setOldClass("StochVec")

#' @rdname StochVec
#' @export
print.StochVec <- function(x, digits = getOption("digits"), ...) {
  # ensure it's valid
  x <- validate_StochVec(x)

  cat("Stochastic Vector\n")
  cat("  length:", length(x), "\n")

  # drop class for numeric printing but keep names
  y <- unclass(x)
  attr(y, "order") <- NULL
  y <- signif(y, digits = digits)
  if (!is.null(names(x))) {
    names(y) <- names(x)
  }

  # indent printed vector
  vec_lines <- capture.output(print(y, ...))
  indent <- "  "
  cat(paste0(indent, vec_lines), sep = "\n")

  invisible(x)
}

setMethod("show", "StochVec", function(object) {
  print.StochVec(object)
})

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Stochastic Matrix                ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

#' @rdname StochMat
#' @keywords internal
new_StochMat <- function(x, ...) {
  if (!is.matrix(x)) {
    x <- matrix(x, ...)
  }
  structure(x, class = c("StochMat", "matrix"))
}

#' @rdname StochMat
#' @keywords internal
validate_StochMat <- function(x, tol = 1e-12) {

  if (!is.matrix(x) || (nrow(x) != ncol(x))) {
    stop("Input must be a square matrix.", call. = FALSE)
  }
  if (nrow(x) == 0L) {
    stop("The state space must be non-empty.", call. = FALSE)
  }
  if (!is.numeric(x)) {
    stop("Input must be a numeric matrix.", call. = FALSE)
  }
  plain <- is.double(x) && identical(class(x), c("StochMat", "matrix"))
  invalid <- anyNA(x)
  if (!invalid) {
    if (plain) {
      limits <- range(x)
      invalid <- !all(is.finite(limits))
    } else {
      invalid <- any(!is.finite(x))
    }
  }
  if (invalid) {
    stop("All stochastic matrix entries must be finite and non-missing.", call. = FALSE)
  }

  # Already nonnegative matrices skip the clipping pass.
  if (!plain || limits[1L] < 0) {
    if (any(x < -1e-16)) {
      stop("All values must be >= 0 (within numerical tolerance).", call. = FALSE)
    }
    x[x < 0] <- 0
  }

  # Check the row sums after clipping.
  rs <- rowSums(x)
  row_error <- abs(rs - 1)
  bad_row <- match(TRUE, row_error > tol, nomatch = 0L)
  if (bad_row != 0L) {
    stop(
      sprintf(
        "Row values must sum to 1 within %g. Row %d sums to %.17g.",
        tol, bad_row, rs[bad_row]
      ),
      call. = FALSE
    )
  }

  # Set and check the state names
  x <- set_state_names(x)

  # Skip the copy below the smallest representable gap from one. A
  # one-ulp deficit must still be corrected before repeated powers.
  if (plain && all(row_error < .Machine$double.eps / 2)) return(x)
  x / rs
}

#' @title Stochastic Matrix Class
#'
#' @description
#' Construct and validate a square matrix of finite, nonnegative transition
#' probabilities. The returned object has S3 class `"StochMat"`.
#'
#' @details
#' Input entries below `-1e-16` are rejected. Entries in `[-1e-16, 0)`
#' are set to zero. After clipping, each row sum must differ from one by at most
#' `1e-12`. A larger deviation is an error. Each accepted row is divided by
#' its sum. `StochMat()` warns only if it clips negative entries.
#'
#' @section Validation:
#' A valid `StochMat` must satisfy all of:
#' \itemize{
#'   \item is a square matrix (`nrow(x) == ncol(x)`)
#'   \item has at least one state
#'   \item all entries are finite and nonnegative
#'   \item every row sum is within `1e-12` of one
#'   \item state names are unique, non-missing, and non-empty
#' }
#'
#' Assign the returned object to retain corrections. `is.StochMat()` only
#' checks validity.
#'
#' @param ... For the constructors, data and arguments for [base::matrix()]
#'   when the input is supplied as data rather than as a matrix. For the print
#'   method, additional arguments passed to [base::print()].
#' @param x For `new_StochMat()`, a matrix or data for [base::matrix()]. For
#'   `is.StochMat()`, the object to check. For validation or printing, a `StochMat`.
#' @param tol Nonnegative numeric tolerance for the absolute difference between
#'   each row sum and one after clipping. The validator defaults to `1e-12`.
#' @param digits Number of significant digits used to round displayed values.
#'   Defaults to `getOption("digits")`.
#'
#' @return
#' The constructors and validator return a matrix of class `"StochMat"`.
#' `is.StochMat()` returns a single logical value. The print method invisibly
#' returns the validated matrix.
#'
#' @references
#' Norris, J. R. (1997). \emph{Markov Chains}. Cambridge University Press,
#' Section 1.1 (transition matrices). \doi{10.1017/CBO9780511810633}.
#'
#' @examples
#' StochMat(diag(3))
#' StochMat(matrix(c(0.2,0.8, 0.7,0.3), ncol = 2, byrow = TRUE))
#'
#' m <- StochMat(diag(2))
#' is.StochMat(m)
#'
#' @seealso [new_StochMat()], [validate_StochMat()], [is.StochMat()]
#' @export
StochMat <- function(...) {
  x <- new_StochMat(...)
  validated <- validate_StochMat(x)
  if (any(x < 0)) {
    warning("Tiny negative entries were set to zero and rows were normalized.",
            call. = FALSE)
  }
  validated
}

#' @rdname StochMat
#' @export
is.StochMat <- function(x) {
  tryCatch(
    {
      suppressMessages(validate_StochMat(x))
      inherits(x, "StochMat")
    },
    error = function(e) { FALSE }
  )
}

setOldClass("StochMat")

#' @rdname StochMat
#' @export
print.StochMat <- function(x, digits = getOption("digits"), ...) {
  # ensure it's valid
  x <- validate_StochMat(x)

  cat("Stochastic Matrix\n")
  cat("  dim:", nrow(x), "x", ncol(x), "\n")

  # drop class for printing but keep dimnames
  y <- unclass(x)
  attr(y, "order") <- NULL
  attr(y, "constraint_df") <- NULL
  attr(y, "missing_fit") <- NULL
  y[] <- signif(y, digits = digits)
  dimnames(y) <- dimnames(x)

  # indent printed matrix
  mat_lines <- capture.output(print(y, ...))
  indent <- "  "
  cat(paste0(indent, mat_lines), sep = "\n")

  invisible(x)
}

setMethod("show", "StochMat", function(object) {
  print.StochMat(object)
})

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Markov Chain                     ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

#' @rdname MarkovChain
#' @keywords internal
new_MarkovChain <- function(a, P, order = 1L) {
  order <- validate_chain_order(order)
  x <- list(a = StochVec(a), P = StochMat(P))
  structure(x, class = c("MarkovChain", "list"), order = order)
}

#' Normalize a positive scalar Markov order to an integer.
#' @noRd
validate_chain_order <- function(order) {
  if (length(order) != 1L || !is.null(dim(order)) || is.complex(order) ||
      !is_positive_integer(order)) {
    stop("`order` must be a single positive integer.", call. = FALSE)
  }
  as.integer(order)
}

#' @rdname MarkovChain
#' @keywords internal
validate_MarkovChain <- function(x) {
  if (!inherits(x, "MarkovChain") || !is.list(x)) {
    stop("`x` must be a MarkovChain object.", call. = FALSE)
  }
  components <- c("a", "P")
  fitted <- inherits(x, "FittedMarkovChain")
  if (fitted) components <- c(components, "data")
  if (length(x) != length(components) ||
      (!identical(names(x), components) && !setequal(names(x), components))) {
    if (fitted) {
      stop("A FittedMarkovChain must have elements 'a', 'P', and 'data'.",
           call. = FALSE)
    }
    stop("A Markov Chain must have exactly two elements named 'a' and 'P'.",
         call. = FALSE)
  }
  order <- attr(x, "order", exact = TRUE)
  order <- if (is.null(order) || identical(order, 1L)) 1L else validate_chain_order(order)
  a <- tryCatch(validate_StochVec(x$a), error = function(e) NULL)
  if (is.null(a) || !inherits(x$a, "StochVec")) {
    stop("`a` must be a valid StochVec object.", call. = FALSE)
  }
  P <- tryCatch(validate_StochMat(x$P), error = function(e) NULL)
  if (is.null(P) || !inherits(x$P, "StochMat")) {
    stop("`P` must be a valid StochMat object.", call. = FALSE)
  }
  validate_chain_components(x, a, P, order)
}

# The component constructors and the chain validator both supply checked inputs.
#' Check dimensions and labels of validated probabilities and attach the chain order.
#' @noRd
validate_chain_components <- function(x, a, P, order) {
  if (length(a) != nrow(P)) {
    stop("The initial distribution and transition matrix must be of compatible dimensions.")
  }
  # Check the state names
  a_names <- if (identical(class(a), c("StochVec", "numeric"))) names(a) else get_histories(a)
  P_names <- if (identical(class(P), c("StochMat", "matrix"))) rownames(P) else get_histories(P)
  if (!identical(a_names, P_names)) {
    stop("The initial distribution and transition matrix must have identical state names.", call. = FALSE)
  }
  if (order > 1L) validate_history_transitions(P, order)
  component_order <- if (order > 1L) order else NULL
  if (!identical(attr(a, "order", exact = TRUE), component_order)) {
    attr(a, "order") <- component_order
  }
  if (!identical(attr(P, "order", exact = TRUE), component_order)) {
    attr(P, "order") <- component_order
  }
  x$a <- a
  x$P <- P
  attr(x, "order") <- order
  x
}

#' Check that positive transitions shift each history by one state.
#' @noRd
validate_history_transitions <- function(P, order) {
  states <- get_histories(P)
  validate_history_names(states, order)
  prefix <- sub("-[^-]+$", "", states)
  suffix <- sub("^[^-]+-", "", states)
  for (i in seq_along(states)) {
    invalid <- match(TRUE, P[i, ] > 0 & prefix != suffix[i], nomatch = 0L)
    if (invalid != 0L) {
      stop(sprintf(paste("Invalid order-%d transition from %s to %s:",
                         "positive transitions must shift the history by one state."),
                   order, sQuote(states[i]), sQuote(states[invalid])),
           call. = FALSE)
    }
  }
}

# Reuse validation for the package's StochMat class and dispatch on subclasses.
#' Use the validated implementation for standard StochMat objects and dispatch subclasses.
#' @noRd
validated_stochmat_method <- function(P, implementation, generic) {
  if (identical(class(P), c("StochMat", "matrix"))) {
    return(implementation)
  }
  generic
}

#' Markov Chain (S3) Class
#'
#' Construct and validate a finite-state, discrete-time Markov chain, represented
#' by an initial distribution vector `a` and a row-stochastic transition
#' probability matrix `P`. Both are validated and coerced to classes
#' [`StochVec`] and [`StochMat`].
#'
#' @section Structure:
#' A `MarkovChain` is a list with two named elements:
#' \describe{
#'   \item{a}{initial distribution, of class `StochVec`}
#'   \item{P}{transition matrix, of class `StochMat`}
#' }
#' The integer `order` attribute records the chain's order. Objects created
#' before this attribute was introduced are interpreted as order one.
#' Higher-order components also carry the order so they can be inspected
#' on their own with [get_state_names()] and [get_histories()].
#'
#' @section Higher-order chains:
#' For order greater than one, the states are overlapping histories. Each
#' state name contains exactly `order` original labels separated by `-`,
#' from oldest to newest. Original labels in these histories must be
#' nonempty and cannot contain `-`. Each positive transition drops the
#' oldest label and appends one new label. The initial distribution is
#' over histories, and matrix-based analysis uses those history states.
#' At order one, state names are used as literal labels.
#'
#' @section Validation:
#' A valid `MarkovChain` must satisfy:
#' \itemize{
#'   \item has exactly two elements named `"a"` and `"P"`
#'   \item `a` validates as `StochVec`
#'   \item `P` validates as `StochMat`
#'   \item `length(a)` equals `nrow(P)`
#'   \item the names of `a` and the row and column names of `P` are identical,
#'     in the same order
#' }
#'
#' @param a Numeric vector of initial state probabilities, one per row of `P`.
#' @param P Square numeric row-stochastic matrix of transition probabilities.
#'   See [set_state_names()] for the default names assigned during construction.
#' @param order A single positive integer giving the chain's order.
#'   Defaults to one. Higher-order chains require named histories in both
#'   `a` and `P`.
#' @param ordered A single logical value. If `TRUE`, record the original
#'   states as ordered. At order one, use the row order of `P`. At higher
#'   orders, use the first appearance of each original state when reading the
#'   history labels in matrix row order, from oldest to newest within a history.
#'   Defaults to `FALSE`. This argument leaves the probabilities and matrix
#'   row and column order unchanged.
#' @param direction State ranking when `ordered = TRUE`. The default,
#'   `"descending"`, ranks earlier states higher (e.g., `good > bad`).
#'   Use `"ascending"` to rank earlier states lower.
#' @param x An object to check with `is.MarkovChain()`, a `MarkovChain` to
#'   validate or print, a list of valid chains to construct a `MarkovChainList`,
#'   or a `MarkovChainList` to subset.
#' @param digits Number of significant digits used to round displayed values.
#'   Defaults to `getOption("digits")`.
#' @param ... Additional arguments passed to [base::print()] for the initial
#'   distribution and transition matrix.
#'
#' @return
#' `MarkovChain()` returns a list of class `"MarkovChain"` with elements `a` and
#' `P` and an integer `order` attribute. `is.MarkovChain()` returns a single
#' logical value. The print method shows the original state names and
#' their count on one line. When states are declared ordered or a fit retains
#' ordered factor levels, the attribute `ordered_state_levels` records the
#' labels in display order. The print method uses `>` for descending
#' order and `<` for ascending order. [sim()] preserves this ranking in
#' its ordered factors. The print method invisibly returns the validated chain.
#'
#' @inherit sim references
#' @seealso [StochVec()], [StochMat()], [is.MarkovChain()], [FittedMarkovChain][is.FittedMarkovChain()]
#' @export
#'
#' @examples
#' # Choose the transition probability matrix and the initial law of the MC
#' a <- c(0.5, 0.5, 0)
#' P <- matrix(c(0.3, 0.7, 0,
#'               0.6, 0.1, 0.3,
#'               0.5, 0,   0.5), nrow = 3, ncol = 3, byrow = TRUE)
#'
#' # Create a Markov Chain
#' x <- MarkovChain(a = a, P = P)
#'
#' # Find Stationary distribution
#' pi_vec <- stat(x)
#'
#' # Simulate a single trajectory of length m
#' m <- 1e4
#' traj <- sim(m, x)
#'
#' # Estimate the transition probability matrix
#' y <- fit(traj)
#'
#' # Make a list of Markov Chains
#' L <- MarkovChainList(list(x, y))
#' L[[1]]
#'
#' # An order-two chain on a and b. Zeros mark impossible history shifts.
#' histories <- c("a-a", "a-b", "b-a", "b-b")
#' P2 <- matrix(c(0.9, 0.1, 0,   0,
#'                0,   0,   0.2, 0.8,
#'                0.7, 0.3, 0,   0,
#'                0,   0,   0.4, 0.6), nrow = 4, byrow = TRUE,
#'              dimnames = list(histories, histories))
#' x2 <- MarkovChain(a = setNames(rep(0.25, 4), histories), P = P2, order = 2L)
#' attr(x2, "order")
#' get_state_names(x2)
#' get_histories(x2)
#' print(x2)
MarkovChain <- function(a, P, order = 1L, ordered = FALSE,
                        direction = c("descending", "ascending")) {
  if (!is.logical(ordered) || length(ordered) != 1L ||
      !is.null(dim(ordered)) || is.na(ordered)) {
    stop("`ordered` must be a single non-missing logical value.", call. = FALSE)
  }
  direction <- match.arg(direction)
  x <- new_MarkovChain(a, P, order)
  x <- validate_chain_components(x, x$a, x$P, attr(x, "order", exact = TRUE))
  if (ordered) x <- set_chain_ranking(x, get_state_names(x), direction)
  x
}

#' Record the displayed sequence of ranked states, independent of matrix layout.
#' @noRd
set_chain_ranking <- function(x, states, direction) {
  attr(x, "ordered_state_levels") <- states
  attr(x, "ordered_state_direction") <- direction
  x
}

#' Return ranked labels in the order used to display the chain.
#' @noRd
chain_ranked_states <- function(x, states) {
  levels <- attr(x, "ordered_state_levels", exact = TRUE)
  if (all(states %in% levels)) intersect(levels, states)
}

#' Translate a chain's ranking into ascending R factor levels.
#' @noRd
chain_factor_levels <- function(x, states) {
  ranked <- chain_ranked_states(x, states)
  if (is.null(ranked)) return(states)
  if (identical(attr(x, "ordered_state_direction", exact = TRUE), "descending")) {
    rev(ranked)
  } else {
    ranked
  }
}

#' @rdname MarkovChain
#' @export
is.MarkovChain <- function(x) {
  tryCatch(
    {
      suppressMessages(validate_MarkovChain(x))
      inherits(x, "MarkovChain")
    },
    error = function(e) { FALSE }
  )
}

setOldClass("MarkovChain")
setOldClass(c("FittedMarkovChain", "MarkovChain"))

#' Identify the package's chain classes for optimized covariance calculations.
#' @noRd
is_standard_markov_chain <- function(x) {
  cls <- class(x)
  identical(cls, c("MarkovChain", "list")) ||
    identical(cls, c("FittedMarkovChain", "MarkovChain", "list"))
}

#' @rdname MarkovChain
#' @export
print.MarkovChain <- function(x, digits = getOption("digits"), ...) {
  # validate & unpack
  x <- validate_MarkovChain(x)
  a <- x$a
  P <- x$P
  order <- attr(x, "order", exact = TRUE)
  states <- get_state_names(x)

  indent <- "    "  # 4 spaces

  fitted <- inherits(x, "FittedMarkovChain")
  cat(if (fitted) "Fitted Markov Chain\n" else "Markov Chain\n")
  cat("  Order:", order, "\n")
  ranked <- chain_ranked_states(x, states)
  separator <- ", "
  if (!is.null(ranked)) {
    states <- ranked
    descending <- identical(attr(x, "ordered_state_direction", exact = TRUE), "descending")
    separator <- if (descending) " > " else " < "
  }
  cat(sprintf("  States (%d): %s\n", length(states),
              paste(states, collapse = separator)))
  if (order > 1L) cat("  Number of histories:", length(a), "\n")
  if (fitted) cat("  Likelihood contributions:", stats::nobs(x), "\n")
  cat("\n")

  ## Initial distribution
  cat("  Initial distribution (a):\n")
  a_num <- signif(unclass(a), digits = digits)
  attr(a_num, "order") <- NULL
  if (!is.null(names(a))) names(a_num) <- names(a)

  a_lines <- capture.output(print(a_num, ...))
  cat(paste0(indent, a_lines), sep = "\n")
  cat("\n")

  ## Transition matrix
  cat("  Transition matrix (P):\n")
  P_mat <- unclass(P)
  attr(P_mat, "order") <- NULL
  attr(P_mat, "missing_fit") <- NULL
  P_mat[] <- signif(P_mat, digits = digits)
  dimnames(P_mat) <- dimnames(P)

  P_lines <- capture.output(print(P_mat, ...))
  cat(paste0(indent, P_lines), sep = "\n")

  invisible(x)
}

setMethod("show", "MarkovChain", function(object) {
  print.MarkovChain(object)
})

#' Summarize a Markov Chain
#'
#' @param object A [MarkovChain()] object.
#' @param x A summary returned by `summary()` for a Markov chain.
#' @param ... Additional arguments. Currently unused.
#' @details The initial distribution \eqn{a} is treated as stationary if
#'   every entry of \eqn{aP - a} is within `1e-12` of zero. For models
#'   of order greater than one, the calculation uses the distribution on
#'   histories. This checks stationarity under the supplied transition
#'   law. To assess time homogeneity in aligned observations, use
#'   [test_const()].
#' @return `summary()` returns a list of class `summary.MarkovChain` with
#'   `order`, original `states`, `histories`, and lists of
#'   `recurrent_classes` and `transient_classes`. Classes contain history
#'   labels. The logical `stationary_start` indicates whether the initial
#'   distribution is stationary under the transition law. The print method
#'   displays this information and returns `x` invisibly.
#' @srrstats {TS2.4} The chain summary checks whether the supplied initial
#'   distribution is invariant, including on histories for higher-order chains.
#' @srrstats {TS2.4a} The printed summary indicates whether the start is
#'   stationary under the fitted transition law.
#' @references
#' Norris, J. R. (1997). \emph{Markov Chains}. Cambridge University Press,
#' Sections 1.2, 1.5 and 1.7. \doi{10.1017/CBO9780511810633}.
#' @seealso [mc_classes()], [get_histories()]
#' @examples
#' x <- MarkovChain(c(1, 0), rbind(c(0.7, 0.3), c(0, 1)))
#' summary(x)
#' @export
summary.MarkovChain <- function(object, ...) {
  object <- validate_MarkovChain(object)
  ids <- mc_class_ids(object$P)
  classes <- mc_class_members(object$P, ids)
  recurrent <- unique(ids) > 0L
  initial <- as.numeric(object$a)
  next_step <- as.numeric(initial %*% object$P)
  stationary_start <- all(abs(next_step - initial) <= 1e-12)
  structure(
    list(order = attr(object, "order", exact = TRUE),
         states = get_state_names(object),
         histories = get_histories(object),
         recurrent_classes = classes[recurrent],
         transient_classes = classes[!recurrent],
         stationary_start = stationary_start),
    class = "summary.MarkovChain"
  )
}

#' @rdname summary.MarkovChain
#' @export
print.summary.MarkovChain <- function(x, ...) {
  cat("Markov Chain Summary\n")
  cat("  Order:", x$order, "\n")
  cat("  States:", paste(x$states, collapse = ", "), "\n")
  if (x$order > 1L) cat("  Histories:", length(x$histories), "\n")
  cat("  Recurrent classes:", length(x$recurrent_classes), "\n")
  cat("  Transient classes:", length(x$transient_classes), "\n")
  if (!is.null(x$stationary_start)) {
    cat("  Stationary initial distribution:", if (x$stationary_start) "yes" else "no", "\n")
  }
  invisible(x)
}

#' @rdname MarkovChain
#' @keywords internal
new_MarkovChainList <- function(x) {
  validate_chain_list_input(x)
  structure(x, class = c("MarkovChainList", "list"))
}

#' Check the input container for a list of Markov chains.
#' @noRd
validate_chain_list_input <- function(x) {
  if (!is.list(x)) {
    stop("`x` must be a list of valid MarkovChain objects.", call. = FALSE)
  }
}

#' @rdname MarkovChain
#' @keywords internal
validate_MarkovChainList <- function(x) {
  validate_chain_list_input(x)
  for (i in seq_along(x)) {
    if (!is.MarkovChain(x[[i]])) {
      stop("All list elements must be valid MarkovChain objects. Stopped at index ",
           i, call. = FALSE)
    }
  }

  x

}

#' @rdname MarkovChain
#' @section MarkovChainList:
#' `MarkovChainList()` constructs a container of multiple `MarkovChain` objects.
#' All elements must be of class `"MarkovChain"`. Subsetting preserves the class.
#' Subsets containing invalid elements, including `NULL` from `NA` or
#' out-of-range indices, are rejected. Empty subsets are allowed.
#'
#' @param i A numeric, character, or logical index for list subsetting. If
#'   omitted, all elements are selected.
#'
#' @return `MarkovChainList()` and its subsetting method return an object of
#'   class `"MarkovChainList"`.
#'
#' @export
MarkovChainList <- function(x) {
  validate_MarkovChainList(new_MarkovChainList(x))
}

#' @rdname MarkovChain
#' @export
`[.MarkovChainList` <- function(x, i) {
  MarkovChainList(NextMethod())
}

setOldClass(c("MarkovChainList", "list"))
