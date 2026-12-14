# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Tools
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Trajectory Validation            ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Validate an observed trajectory without coercing its values or attributes.
#' Check vector or matrix inputs representing ordered observations.
#' @srrstats {G2.13} Trajectory validation checks missing observations before
#'   counting; list_trajectory_data() applies the same checks to lists.
#' @srrstats {G2.14} One-step counting requires complete data. fit() can
#'   alternatively marginalize missing states using the observed-data likelihood.
#' @srrstats {G2.14a} An explicit NA in a path raises a preprocessing error.
#' @srrstats {TS1.2} validate_trajectories() and list_trajectory_data() check
#'   supported path shapes.
#' @srrstats {TS2.1a} An NA in a path is rejected before any transition is
#'   counted.
#' @noRd
validate_trajectories <- function(x, allow_missing = FALSE) {
  if (!is.matrix(x) && length(x) < 2) {
    stop("`x` must have length >= 2 to estimate transitions.")
  }
  if (!is.atomic(x) || (!is.null(dim(x)) && !is.matrix(x))) {
    stop("`x` must be an atomic vector or matrix of observed states.",
         call. = FALSE)
  }
  if (is.matrix(x) && (nrow(x) < 1L || ncol(x) < 2L)) {
    stop("`x` must have at least one row and two columns.", call. = FALSE)
  }
  x <- normalize_state_values(x, "x")
  validate_finite_states(x, "x")
  if (!allow_missing && anyNA(x)) missing_trajectory_values()
  x
}

#' Report explicit missing observations in a complete-data analysis.
#' @noRd
missing_trajectory_values <- function() {
  stop("`x` contains NA values.", call. = FALSE)
}

#' Reject numeric undefined or infinite values used as state labels.
#' @srrstats {G2.16} Observation and state-label validation rejects numeric
#'   NaN and infinities before matching or counting transitions. An ordinary
#'   NA follows the missing-observation policy. Character labels remain literal.
#' @noRd
validate_finite_states <- function(x, argument) {
  if ((is.double(x) || is.complex(x)) && (any(is.nan(x)) || any(is.infinite(x)))) {
    stop(sprintf("`%s` cannot contain NaN, Inf, or -Inf as state values.", argument),
         call. = FALSE)
  }
}

# Common indexing for one path or matrix rows, without between-path transitions.
#' Flatten fixed-width paths and retain their boundaries.
#' @noRd
trajectory_data <- function(x, check_gaps = TRUE) {
  if (is.matrix(x)) {
    return(index_trajectories(as.vector(t(x)), rep.int(ncol(x), nrow(x))))
  }
  row <- coerce_trajectory(x)
  step <- if (check_gaps) consecutive_path_steps(row) else {
    validate_path_index(row)
    row$step
  }
  index_trajectories(row$states, length(row$states), list(step))
}

#' Index the first observation and within-path pairs for each trajectory.
#' @noRd
index_trajectories <- function(values, widths, steps = NULL, times = NULL) {
  last <- cumsum(widths)
  first <- last - widths + 1L
  list(values = values, first = first, widths = widths,
       from = seq_along(values)[-last], to = seq_along(values)[-first],
       steps = steps, times = times)
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# State Names                      ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

#' Get State or History Names
#'
#' @description
#' Utilities for assigning and retrieving the state names associated with
#' stochastic vectors, stochastic matrices, and Markov chains.
#'
#' `set_state_names()` assigns default sequential state names when names are
#' missing and reports the assignment. Existing names are preserved.
#'
#' `get_state_names()` returns the original state labels.
#' `get_histories()` returns the labels used to index the vector or matrix.
#'
#' @param x A `StochVec`, `StochMat`, or for the accessors, a `MarkovChain`.
#' @param ... Additional arguments passed to methods. Currently unused.
#'
#' @details
#' For an unnamed `StochVec`, `set_state_names()` assigns the names
#' `"1"`, `"2"`, ..., according to the vector length.
#'
#' For a `StochMat`, missing row or column names are assigned as
#' `"1"`, `"2"`, ..., according to the matrix dimensions. After assignment,
#' the row and column names must be identical. An error is raised when they
#' differ.
#'
#' State names must be unique, non-missing, and non-empty.
#'
#' For a higher-order chain and its components, `get_state_names()`
#' decodes histories and returns unique original labels in their first
#' appearance order. `get_histories()` returns the encoded history names in
#' matrix or vector order. At order one, both accessors return the literal
#' state labels. Standalone vectors and matrices without order metadata
#' are treated as order one.
#'
#' @return
#' `set_state_names()` returns `x` with state names assigned where necessary.
#'
#' Both accessors return character vectors.
#'
#' @examples
#' a <- StochVec(c(0.4, 0.6))
#' get_state_names(a)
#'
#' P <- StochMat(matrix(c(0.8, 0.2,
#'                        0.3, 0.7),
#'                      nrow = 2, byrow = TRUE))
#' get_state_names(P)
#'
#' named_a <- StochVec(c(low = 0.4, high = 0.6))
#' get_state_names(named_a)
#'
#' named_P <- StochMat(
#'   matrix(c(0.8, 0.2,
#'            0.3, 0.7),
#'          nrow = 2, byrow = TRUE,
#'          dimnames = list(c("low", "high"), c("low", "high")))
#' )
#' get_state_names(named_P)
#'
#' mc <- MarkovChain(a = named_a, P = named_P)
#' get_state_names(mc)
#'
#' histories <- c("a-b", "b-a")
#' P <- matrix(c(0, 1, 1, 0), 2, dimnames = list(histories, histories))
#' mc <- MarkovChain(c("a-b" = 1, "b-a" = 0), P, order = 2L)
#' get_state_names(mc)
#' get_state_names(mc$P)
#' get_histories(mc)
#' get_histories(mc$a)
#' get_histories(mc$P)
#'
#' @name state_names
NULL

#' @rdname state_names
#' @export
set_state_names <- function(x, ...) {
  UseMethod("set_state_names", x)
}

#' @rdname state_names
#' @export
set_state_names.StochVec <- function(x, ...) {
  states <- names(x)
  if (is.null(states)) {
    states <- as.character(seq_along(x))
    names(x) <- states
    message("State names were missing from the vector. Assigned sequential names starting at 1.")
  }
  validate_state_names(states)
  x
}

#' @rdname state_names
#' @export
set_state_names.StochMat <- function(x, ...) {
  rows <- rownames(x)
  missing_rows <- is.null(rows)
  missing_cols <- is.null(colnames(x))
  if (missing_rows) {
    rownames(x) <- as.character(seq_len(nrow(x)))
    rows <- rownames(x)
  }
  cols <- colnames(x)
  if (is.null(cols)) {
    colnames(x) <- as.character(seq_len(ncol(x)))
    cols <- colnames(x)
    rows <- rownames(x)
  }
  if (!identical(rows, cols)) {
    stop("Row and column names must be identical.", call. = FALSE)
  }
  validate_state_names(rows)
  if (missing_rows || missing_cols) {
    axes <- if (missing_rows && missing_cols) "rows and columns" else
      if (missing_rows) "rows" else "columns"
    message("State labels were missing from the matrix ", axes,
            ". Assigned sequential labels starting at 1.")
  }
  x
}

#' Validate the labels of a stochastic vector or matrix.
#' @noRd
validate_state_names <- function(states) {
  if (anyNA(states) || any(!nzchar(states)) || anyDuplicated(states)) {
    stop("State names must be unique, non-missing, and non-empty.", call. = FALSE)
  }
}

#' Report an unsupported input to a state or history accessor.
#' @noRd
invalid_state_accessor_input <- function() {
  stop("`x` must be a `StochVec`, a `StochMat`, or a `MarkovChain` object.",
       call. = FALSE)
}

#' @rdname state_names
#' @export
set_state_names.default <- function(x, ...) {
  stop("`x` must be a `StochVec` or `StochMat` object.", call. = FALSE)
}

#' @rdname state_names
#' @export
get_state_names <- function(x, ...) {
  UseMethod("get_state_names")
}

#' @rdname state_names
#' @export
get_state_names.StochVec <- function(x, ...) {
  original_state_names(x)
}

#' @rdname state_names
#' @export
get_state_names.StochMat <- function(x, ...) {
  original_state_names(x)
}

#' @rdname state_names
#' @export
get_state_names.MarkovChain <- function(x, ...) {
  original_state_names(x)
}

#' Recover original state labels from a chain's state or history names.
#' @noRd
original_state_names <- function(x) {
  labels <- get_histories(x)
  order <- attr(x, "order", exact = TRUE)
  if (is.null(order) || order == 1L) return(labels)
  unique(unlist(strsplit(labels, "-", fixed = TRUE), use.names = FALSE))
}

#' @rdname state_names
#' @export
get_histories <- function(x, ...) {
  UseMethod("get_histories")
}

#' @rdname state_names
#' @export
get_histories.StochVec <- function(x, ...) {
  names(x)
}

#' @rdname state_names
#' @export
get_histories.StochMat <- function(x, ...) {
  rownames(x)
}

#' @rdname state_names
#' @export
get_histories.MarkovChain <- function(x, ...) {
  get_histories(x$P)
}

#' @rdname state_names
#' @export
get_histories.default <- function(x, ...) {
  invalid_state_accessor_input()
}

#' Split histories into their ordered original state labels.
#' @noRd
chain_state_components <- function(x) {
  states <- get_histories(x)
  order <- attr(x, "order", exact = TRUE)
  if (is.null(order) || order == 1L) return(as.list(states))
  strsplit(states, "-", fixed = TRUE)
}

#' Check that labels encode exactly the specified number of states.
#' @noRd
validate_history_names <- function(states, order) {
  histories <- strsplit(states, "-", fixed = TRUE)
  malformed <- lengths(histories) != order | grepl("^-|--|-$", states)
  first <- match(TRUE, malformed, nomatch = 0L)
  if (first != 0L) {
    stop(sprintf(paste("Invalid history state name %s for order %d:",
                       "expected exactly %d nonempty labels separated by '-'."),
                 sQuote(states[first]), order, order),
         call. = FALSE)
  }
  invisible(NULL)
}

#' @rdname state_names
#' @export
get_state_names.default <- function(x, ...) {
  invalid_state_accessor_input()
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Number of States                 ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

#' Number of States
#'
#' @description
#' Returns the number of states in a Markov chain or stochastic matrix.
#' For a higher-order chain, this is the number of history states in its
#' transition matrix. Use [get_state_names()] for the original labels.
#'
#' @param x A `StochVec`, a `StochMat`, or a `MarkovChain` object.
#'
#' @return A positive integer giving the number of states.
#'
#' @examples
#' P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE))
#'
#' a <- StochVec(c(0.4, 0.6))
#' x <- MarkovChain(a = a, P = P)
#' nstates(a)
#' nstates(P)
#' nstates(x)
#'
#' @name nstates
NULL

#' @rdname nstates
#' @export
nstates <- function(x) {
  UseMethod("nstates", x)
}

#' @rdname nstates
#' @export
nstates.StochVec <- function(x) {
  length(x)
}

#' @rdname nstates
#' @export
nstates.StochMat <- function(x) {
  nrow(x)
}

#' @rdname nstates
#' @export
nstates.MarkovChain <- function(x) {
  nstates(x$P)
}

#' @rdname nstates
#' @export
nstates.default <- function(x) {
  invalid_state_accessor_input()
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Matrix Powers                    ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

#' Eigendecomposition of a Transition Matrix
#'
#' @description
#' Computes the eigendecomposition of the transpose of a transition matrix.
#'
#' @param P A square numeric transition matrix.
#'
#' @return
#' An object of class `"eigen"` containing the eigenvalues and eigenvectors
#' of `t(P)`.
#'
#' @details
#' The transpose is decomposed so that the resulting eigenvectors can be used
#' to reconstruct powers of the original transition matrix with [Ppower()].
#'
#' No validation is performed to confirm that `P` is stochastic or square.
#' Invalid inputs are handled by [base::eigen()].
#'
#' @references
#' Higham, N. J. (2008). \emph{Functions of Matrices: Theory and Computation}.
#' Society for Industrial and Applied Mathematics, Section 1.2.
#' \doi{10.1137/1.9780898717778}.
#'
#' @examples
#' P <- matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE)
#' decomposition <- Pdecomp(P)
#' decomposition$values
#'
#' @seealso [base::eigen()], [markov::Ppower()]
#'
#' @export
Pdecomp <- function(P) {
  eigen(t(P))
}

#' Powers of a Transition Matrix
#'
#' @description
#' Raises a transition matrix to each of the requested powers.
#'
#' @param x A nonempty square numeric, complex, or logical matrix with finite
#'   entries, or an `"eigen"` object returned by [Pdecomp()].
#' @param k A numeric vector of finite exponents. For Markov-chain transition
#'   matrices, these are normally nonnegative integers.
#' @param ... Additional arguments passed to methods.
#'
#' @return
#' An unnamed list of numeric or complex matrices in the order specified by
#' `k`, with one matrix per exponent. A single exponent returns a one-element
#' list, and an empty numeric vector returns an empty list. For a matrix input,
#' the results preserve its row and column names.
#'
#' @details
#' For nonnegative integer exponents and a matrix input, the function computes
#' the powers in increasing order and reuses powers of two to advance from one
#' exponent to the next. Consecutive powers are obtained by multiplying by
#' `x`. Power zero is the identity matrix. Different multiplication orders
#' can produce small floating-point differences.
#'
#' For negative or fractional exponents of matrix inputs, the function computes
#' the eigendecomposition of `t(x)` using [Pdecomp()]. An `"eigen"` input
#' supplies that decomposition directly. If
#'
#' \deqn{P^\mathsf{T} = V D V^{-1},}
#'
#' then the result is calculated as
#'
#' \deqn{P^k = \left(V D^k V^{-1}\right)^\mathsf{T}.}
#'
#' This method requires an invertible eigenvector matrix. Complex results
#' may be returned when the decomposition has complex eigenvalues or
#' eigenvectors. Fractional powers of negative real eigenvalues can give
#' `NaN`. Very small transitions can be lost in the eigendecomposition.
#' Supply the matrix directly for integer powers when those probabilities matter.
#'
#' @references
#' Norris, J. R. (1997). \emph{Markov Chains}. Cambridge University Press,
#' Section 1.1 (Chapman--Kolmogorov equations).
#' \doi{10.1017/CBO9780511810633}.
#'
#' Higham, N. J. (2008). \emph{Functions of Matrices: Theory and Computation}.
#' Society for Industrial and Applied Mathematics, Section 1.2
#' (matrix functions via diagonalization). \doi{10.1137/1.9780898717778}.
#'
#' @examples
#' P <- matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE)
#'
#' powers <- Ppower(P, k = c(0, 2, 5))
#' powers[[2]] # P^2
#' Ppower(P, k = 2)[[1]]
#'
#' decomposition <- Pdecomp(P)
#' Ppower(decomposition, k = c(0.5, 2))
#'
#' @seealso [Pdecomp()]
#'
#' @name Ppower
NULL

#' @rdname Ppower
#' @export
Ppower <- function(x, k, ...) {
  if (is.matrix(x) && !is.object(x) && !missing(k)) {
    native <- .Call(C_scalar_matrix_power, x, k)
    if (!is.null(native)) return(native)
  }
  UseMethod("Ppower", x)
}

#' @rdname Ppower
#' @name %^%
#' @usage x \%^\% k
#' @details `x %^% k` returns a single matrix for a single nonnegative integer
#' exponent. Real and logical dense matrices use compiled multiplication by
#' squaring. Complex matrices use the matrix method of `Ppower()`.
#' @export
`%^%` <- function(x, k) {
  if (is.complex(x)) {
    validate_power_exponents(k)
    if (length(k) != 1L || k < 0 || k != floor(k)) {
      stop("`k` must be a single nonnegative integer exponent.", call. = FALSE)
    }
    return(Ppower.matrix(x, k)[[1L]])
  }
  .Call(C_matrix_power, x, k, FALSE)
}

#' @rdname Ppower
#' @export
Ppower.eigen <- function(x, k, ...) {
  validate_power_exponents(k)
  if (!length(k)) return(list())

  exponents <- unique(k)
  inverse <- solve(x$vectors)
  powers <- lapply(exponents, function(exponent) {
    scaled_inverse <- sweep(inverse, 1L, x$values ^ exponent, "*")
    t(x$vectors %*% scaled_inverse)
  })
  powers[match(k, exponents)]
}

#' @rdname Ppower
#' @export
Ppower.matrix <- function(x, k, ...) {
  native <- .Call(C_matrix_power, x, k, TRUE)
  if (!is.null(native)) return(native)
  validate_power_exponents(k)
  if (!(is.numeric(x) || is.complex(x) || is.logical(x)) ||
      nrow(x) == 0L || nrow(x) != ncol(x) || any(!is.finite(x))) {
    stop("`x` must be a nonempty square matrix with finite numeric entries.",
         call. = FALSE)
  }

  if (!length(k)) return(list())
  reorder <- is.unsorted(k, strictly = TRUE)
  exponents <- if (reorder) sort(unique(k)) else k
  integer_powers <- exponents >= 0 & exponents == floor(exponents)
  dims <- dim(x)
  labels <- dimnames(x)
  all_integer <- all(integer_powers)
  plain_integer_powers <- all_integer && !is.object(x)
  if (plain_integer_powers) {
    if (is.integer(x) || is.logical(x)) storage.mode(x) <- "double"
    attributes(x) <- list(dim = dims)
  }
  if (all_integer) {
    powers <- integer_matrix_powers(x, exponents)
  } else {
    powers <- vector("list", length(exponents))
    if (any(integer_powers)) {
      powers[integer_powers] <- integer_matrix_powers(x, exponents[integer_powers])
    }
    powers[!integer_powers] <- Ppower(Pdecomp(x), k = exponents[!integer_powers], ...)
  }

  if (!plain_integer_powers || !is.null(labels)) {
    powers <- lapply(powers, function(power) {
      if (is.integer(power) || is.logical(power)) storage.mode(power) <- "double"
      attributes(power) <- list(dim = dims, dimnames = labels)
      power
    })
  }
  if (reorder) powers[match(k, exponents)] else powers
}

#' Check a numeric vector of finite matrix exponents.
#' @noRd
validate_power_exponents <- function(k) {
  if (!is_plain_numeric(k) || !is.null(dim(k)) || any(!is.finite(k))) {
    stop("`k` must be a numeric vector of finite exponents.", call. = FALSE)
  }
}

#' Compute requested integer powers with shared intermediate products.
#' @noRd
integer_matrix_powers <- function(x, exponents) {
  n <- length(exponents)
  if (n == 1L) return(list(single_matrix_power(x, exponents[1L])))

  powers <- vector("list", n)
  gaps <- diff(exponents)
  if (all(gaps == 1)) {
    powers[[1L]] <- single_matrix_power(x, exponents[1L])
    previous <- 1L
    if (exponents[1L] == 0) {
      powers[[2L]] <- x
      previous <- 2L
    }
    while (previous < n) {
      powers[[previous + 1L]] <- powers[[previous]] %*% x
      previous <- previous + 1L
    }
    return(powers)
  }

  gaps <- c(exponents[1L], gaps)
  squares <- matrix_squares(x, max(gaps))
  current <- NULL
  for (i in seq_along(exponents)) {
    if (exponents[i] == 0) {
      powers[[i]] <- diag(nrow(x))
    } else {
      current <- apply_matrix_power(squares, gaps[i], current, row = TRUE)
      powers[[i]] <- current
    }
  }
  powers
}

#' Compute one nonnegative integer power by repeated squaring.
#' @noRd
single_matrix_power <- function(x, k) {
  if (k == 0) return(diag(nrow(x)))
  power <- NULL
  while (k >= 1) {
    half <- k %/% 2
    if (k - 2 * half == 1) {
      power <- if (is.null(power)) x else power %*% x
    }
    k <- half
    if (k >= 1) x <- x %*% x
  }
  power
}

# Evaluate a curve directly from a transition matrix and initial probabilities.
#' Evaluate availability or reliability directly from a matrix and initial law.
#' @noRd
matrix_operational_curve <- function(P, time, up, initial, reliability) {
  if (is.null(initial)) {
    stop("Supply `initial` when `x` is a transition matrix.", call. = FALSE)
  }
  if (!is.object(P) && !is.object(initial) && !is.object(up) && !is.object(time) &&
      identical(getOption("matprod"), "default")) {
    result <- .Call(C_operational_curve, P, initial, up, time, reliability)
    if (!is.null(result)) return(result)
  }

  P <- if (inherits(P, "StochMat")) validate_StochMat(P) else StochMat(P)
  if (reliability) validate_rel_time(time) else validate_avail_time(time)
  states <- get_histories(P)
  initial <- align_initial_prob(initial, states)
  up <- validate_avail_up(up, states)
  if (!length(up)) return(numeric(length(time)))
  if (length(up) == length(states)) return(rep(1, length(time)))
  if (reliability) {
    return(transition_expectations(P[up, up, drop = FALSE], time, initial[up], NULL))
  }
  transition_expectations(P, time, initial, as.numeric(states %in% up), stochastic = TRUE)
}

# Evaluate a P^t b across requested times, reusing the current state vector.
#' Evaluate weighted transition expectations by advancing across time gaps.
#' @noRd
transition_expectations <- function(P, time, initial, weights, stochastic = FALSE) {
  steps <- sort(unique(time))
  gaps <- diff(c(0, steps))
  powers <- matrix_squares(P, max(gaps), stochastic = stochastic)
  current <- as.numeric(initial)
  result <- numeric(length(steps))
  for (i in seq_along(steps)) {
    gap <- gaps[i]
    if (gap == 1) {
      current <- current %*% P
    } else if (gap > 1) {
      current <- apply_matrix_power(powers, gap, current, row = TRUE)
    }
    result[i] <- if (is.null(weights)) sum(current) else sum(current * weights)
  }
  result[match(time, steps)]
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Other Helpers                    ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

#' Matrix Kronecker Product
#'
#' @description
#' Computes the Kronecker product of two matrices.
#'
#' @param x A numeric matrix.
#' @param y A numeric matrix. By default, the Kronecker product of `x` with
#'   itself is computed.
#'
#' @return
#' A numeric matrix with
#' `nrow(x) * nrow(y)` rows and `ncol(x) * ncol(y)` columns.
#'
#' @details
#' The Kronecker product replaces each element of `x` with that element
#' multiplied by the complete matrix `y`.
#'
#' The function is a wrapper for [fastmatrix::kronecker.prod()].
#'
#' @references
#' Van Loan, C. F. (2000). The ubiquitous Kronecker product.
#' \emph{Journal of Computational and Applied Mathematics}, 123(1--2),
#' 85--100. \doi{10.1016/S0377-0427(00)00393-9}.
#'
#' @examples
#' A <- matrix(c(1, 2, 3, 4), nrow = 2)
#' B <- matrix(c(0, 1, 1, 0), nrow = 2)
#'
#' kp(A, B)
#' kp(A)
#'
#' @seealso [fastmatrix::kronecker.prod()]
#'
#' @export
kp <- function(x, y = x) {
  fastmatrix::kronecker.prod(x, y)
}

#' Kronecker Delta Vector
#'
#' @description
#' Creates a vector of length `n` with a one at position `i` and zeros
#' elsewhere.
#'
#' @param i Position of the nonzero element.
#' @param n Length of the vector.
#'
#' @return A numeric vector of length `n`.
#'
#' @examples
#' cron(2, 4)
#'
#' @export
cron <- function(i, n) {
  x <- rep(0, n)
  x[i] <- 1
  x
}

#' Validate or Coerce Positive Integer Values
#'
#' @description
#' Utilities for validating and coercing positive integer-valued numeric
#' vectors.
#'
#' `is_positive_integer()` tests whether every element of `m` is finite,
#' integer-valued, greater than or equal to one, and representable as a
#' base R integer.
#'
#' `as_positive_integer()` performs the same validation and converts `m` to
#' an integer vector. It raises an error when validation fails.
#'
#' @param m An object to validate or coerce.
#'
#' @details
#' A value is considered a positive integer when it:
#'
#' - is numeric;
#' - has positive length;
#' - contains no missing or infinite values;
#' - contains only whole numbers;
#' - is greater than or equal to one; and
#' - does not exceed `.Machine$integer.max`.
#'
#' Zero, negative numbers, fractional values, `NA`, `NaN`, `Inf`, and
#' non-numeric objects are rejected.
#'
#' @return
#' `is_positive_integer()` returns a single logical value.
#'
#' `as_positive_integer()` returns `m` as an integer vector, or raises an
#' error if `m` is not a valid positive integer vector.
#'
#' @examples
#' is_positive_integer(3)
#' is_positive_integer(c(1, 2, 3))
#' is_positive_integer(c(1, 2.5))
#' is_positive_integer(0)
#'
#' as_positive_integer(3)
#' as_positive_integer(c(1, 2, 3))
#'
#' @rdname positive_integer
#' @export
is_positive_integer <- function(m) {
  is_plain_numeric(m) && is.null(dim(m)) && length(m) > 0L &&
    all(is.finite(m)) &&
    all(m >= 1 & m <= .Machine$integer.max & m == floor(m))
}

#' @rdname positive_integer
#' @export
as_positive_integer <- function(m) {
  if (!is_positive_integer(m)) {
    stop(
      sprintf(
        "`%s` must be a positive integer vector.",
        deparse1(substitute(m))
      ),
      call. = FALSE
    )
  }
  as.integer(m)
}
