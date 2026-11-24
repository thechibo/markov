# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Tools
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Trajectory Validation            ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Validate an observed trajectory without coercing its values or attributes.
validate_trajectories <- function(x) {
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
  if (anyNA(x)) {
    stop("`x` contains NA values.", call. = FALSE)
  }
  x
}

# Common indexing for one path or matrix rows, without between-path transitions.
trajectory_data <- function(x) {
  values <- if (is.matrix(x)) as.vector(t(x)) else x
  widths <- if (is.matrix(x)) rep.int(ncol(x), nrow(x)) else length(x)
  index_trajectories(values, widths)
}

index_trajectories <- function(values, widths) {
  last <- cumsum(widths)
  first <- last - widths + 1L
  list(values = values, first = first, widths = widths,
       from = seq_along(values)[-last], to = seq_along(values)[-first])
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
#' missing. Existing names are preserved.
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
  if (is.null(names(x))) {
    names(x) <- as.character(seq_along(x))
  }
  if (anyNA(names(x)) || any(names(x) == "") || anyDuplicated(names(x))) {
    stop("State names must be unique, non-missing, and non-empty.",
         call. = FALSE)
  }
  x
}

#' @rdname state_names
#' @export
set_state_names.StochMat <- function(x, ...) {
  if (is.null(rownames(x))) {
    rownames(x) <- as.character(seq_len(nrow(x)))
  }
  if (is.null(colnames(x))) {
    colnames(x) <- as.character(seq_len(ncol(x)))
  }
  if (!identical(rownames(x), colnames(x))) {
    stop("Row and column names must be identical.", call. = FALSE)
  }
  if (anyNA(rownames(x)) || any(rownames(x) == "") ||
      anyDuplicated(rownames(x))) {
    stop("State names must be unique, non-missing, and non-empty.",
         call. = FALSE)
  }
  x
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
  stop("`x` must be a `StochVec`, a `StochMat`, or a `MarkovChain` object.",
       call. = FALSE)
}

chain_state_components <- function(x) {
  states <- get_histories(x)
  order <- attr(x, "order", exact = TRUE)
  if (is.null(order) || order == 1L) return(as.list(states))
  strsplit(states, "-", fixed = TRUE)
}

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
  stop("`x` must be a `StochVec`, a `StochMat`, or a `MarkovChain` object.",
       call. = FALSE)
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
  stop("`x` must be a `StochVec`, a `StochMat`, or a `MarkovChain` object.",
       call. = FALSE)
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

#' Power of a Transition Matrix
#'
#' @description
#' Raises a transition matrix to a specified power.
#'
#' @param x A nonempty square numeric or complex matrix with finite entries,
#'   or an `"eigen"` object returned by [Pdecomp()].
#' @param ... Additional arguments passed to methods.
#' @param k A numeric scalar giving the exponent. For Markov-chain transition
#'   matrices, this is normally a non-negative integer.
#'
#' @return
#' A numeric or complex matrix representing the transition matrix raised to
#' the power `k`. For a nonnegative integer power of a matrix input, the
#' result preserves its row and column names.
#'
#' @details
#' For a matrix input and a nonnegative integer `k`, `Ppower()` uses
#' repeated squaring. Power zero returns the identity matrix. For positive
#' integer powers of real numeric matrices, the result corresponds to
#' `Ppowers(x, k)[[k + 1]]`.
#' The order of multiplication can produce floating-point differences.
#'
#' For other exponents of matrix inputs, `Ppower()` computes the
#' eigendecomposition of `t(x)` using [Pdecomp()]. An `"eigen"` input
#' supplies that decomposition directly. If
#'
#' \deqn{P^\mathsf{T} = V D V^{-1},}
#'
#' then the result is calculated as
#'
#' \deqn{P^k = \left(V D^k V^{-1}\right)^\mathsf{T}.}
#'
#' This method requires the eigenvector matrix to be invertible. An error is
#' raised by [base::solve()] when the matrix cannot be inverted. Complex
#' results may be returned when the eigendecomposition contains complex
#' eigenvalues or eigenvectors. Very small transitions can be lost in the
#' eigendecomposition. Supply the matrix directly for integer powers when
#' those probabilities matter.
#'
#' @examples
#' P <- matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE)
#'
#' Ppower(P, k = 0)
#' Ppower(P, k = 2)
#'
#' Peigen <- Pdecomp(P)
#' Ppower(Peigen, k = 2)
#'
#' @seealso [Pdecomp()], [Ppowers()]
#'
#' @name Ppower
NULL

#' @rdname Ppower
#' @export
Ppower <- function (x, k, ...) {
  UseMethod("Ppower", x)
}

#' @rdname Ppower
#' @export
Ppower.eigen <- function(x, k, ...) {
  eigenvalues <- diag(x$values ^ k, nrow = length(x$values))
  t(x$vectors %*% eigenvalues %*% solve(x$vectors))
}

#' @rdname Ppower
#' @export
Ppower.matrix <- function(x, k, ...) {
  if (!is.numeric(k) || length(k) != 1L || !is.null(dim(k)) ||
      !is.finite(k) || k < 0 || k != floor(k)) {
    return(Ppower(Pdecomp(x), k = k, ...))
  }
  if (!(is.numeric(x) || is.complex(x) || is.logical(x)) ||
      nrow(x) == 0L || nrow(x) != ncol(x) || any(!is.finite(x))) {
    stop("`x` must be a nonempty square matrix with finite numeric entries.",
         call. = FALSE)
  }

  if (k == 0) {
    result <- diag(nrow(x))
  } else {
    powers <- matrix_squares(x, k)
    highest <- length(powers)
    # Start with the highest power-of-two term and apply the remaining bits.
    result <- apply_matrix_power(powers[-highest], k, powers[[highest]])
  }
  if (is.integer(result) || is.logical(result)) storage.mode(result) <- "double"
  attributes(result) <- list(dim = dim(x), dimnames = dimnames(x))
  result
}

#' Successive Powers of a Transition Matrix
#'
#' @description
#' Computes successive powers of a transition matrix by repeated matrix
#' multiplication.
#'
#' @param P A nonempty square numeric matrix with finite entries.
#' @param k A single positive integer giving the highest matrix power to compute.
#'
#' @return
#' A list of `k + 1` matrices. Element `j + 1` contains \eqn{P^j}, beginning
#' with the identity matrix \eqn{P^0}. The matrices preserve the row and
#' column names of `P`.
#'
#' @details
#' Each power is obtained by multiplying the preceding power by `P`:
#'
#' \deqn{P^j = P^{j-1}P.}
#'
#' Repeated multiplication can be useful when all powers from \eqn{P^0}
#' through \eqn{P^k} are required. Use [Ppower()] for a single integer power.
#'
#' The current implementation expects `k` to be at least one.
#'
#' @examples
#' P <- matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE)
#'
#' powers <- Ppowers(P, k = 3)
#'
#' powers[[1]] # P^0
#' powers[[2]] # P^1
#' powers[[4]] # P^3
#'
#' @seealso [Ppower()]
#'
#' @export
Ppowers <- function(P, k) {
  if (!is.matrix(P) || !is.numeric(P) || nrow(P) != ncol(P) ||
      nrow(P) == 0L || any(!is.finite(P))) {
    stop("`P` must be a nonempty square numeric matrix with finite entries.",
         call. = FALSE)
  }
  if (length(k) != 1L || !is.null(dim(k)) || !is_positive_integer(k)) {
    stop("`k` must be a single positive integer.", call. = FALSE)
  }

  n_powers <- k + 1
  Pj <- vector("list", n_powers)
  s <- nrow(P)
  Pj[[1L]] <- diag(1, s)              # P ^ 0
  dimnames(Pj[[1L]]) <- dimnames(P)
  for (j in seq.int(2L, n_powers)) {
    Pj[[j]] <- Pj[[j - 1L]] %*% P   # P ^ (j - 1)
  }
  Pj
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

#' Matrix Transformed Cross-Product
#'
#' @description
#' Computes the matrix product \eqn{C C^\mathsf{T}}, where
#' \eqn{C = A \, \mathrm{mat\_gamma}(B)}.
#'
#' @param A A numeric matrix used as the left transformation matrix.
#' @param B An object accepted by `vcov_p()`.
#'
#' @return
#' A symmetric numeric matrix with `nrow(A)` rows and columns.
#'
#' @details
#' This function is equivalent to `tcrossprod(A %*% vcov_p(B), A)`
#' provided that the matrix dimensions are conformable.
#'
#' More precisely, because the second argument to [base::tcrossprod()] is
#' supplied, the returned value is
#' \eqn{(A \, \mathrm{vcov_p}(B)) A^\mathsf{T}}.
#'
#' @examples
#' \dontrun{
#' A <- diag(2)
#' B <- c(0.5, 0.5)
#' cp(A, B)
#' }
#'
#' @seealso [base::tcrossprod()]
cp <- function(A, B) {
  tcrossprod(A %*% vcov_p(B), A)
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
  !(any(!is.numeric(m)) ||
    any(!is.finite(m)) ||
    any(m < 1) ||
    any(m %% 1 != 0) ||
    any(m > .Machine$integer.max))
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
