# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Classes                          ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

#' Communicating Classes
#'
#' @description
#' Partitions the states of a Markov chain into communicating classes.
#'
#' @param x A valid `MarkovChain` or `StochMat` object.
#' @param ... Additional arguments passed to methods. Currently unused.
#'
#' @return
#' A list of character vectors containing the state names in each
#' communicating class.
#'
#' @examples
#' P <- StochMat(matrix(c(0.5, 0.5, 0,
#'                        0.5, 0.5, 0,
#'                          0,   0, 1),
#'                      nrow = 3, byrow = TRUE))
#' mc_classes(P)
#'
#' @name mc_classes
#' @export
NULL

#' @rdname mc_classes
#' @export
mc_classes <- function(x, ...) UseMethod("mc_classes")

#' @rdname mc_classes
#' @export
mc_classes.MarkovChain <- function(x, ...) {
  x <- validate_MarkovChain(x)
  mc_classes_validated(x$P)
}

#' @rdname mc_classes
#' @export
mc_classes.StochMat <- function(x, ...) {
  mc_classes_validated(validate_StochMat(x))
}

mc_classes_validated <- function(x) {
  # Preliminaries
  state_names <- get_histories(x)
  s <- nstates(x)
  adj <- (x > 0)
  diag(adj) <- TRUE
  id <- seq_len(s)

  reach <- adj
  for (k in seq_len(s)) {
    reach <- reach | outer(reach[id, k], reach[k, id], "&")
  }

  comm <- reach & t(reach)

  classes <- list()
  visited <- rep(FALSE, s)

  for (i in seq_len(s)) {
    if (visited[i]) {
      next
    }
    idx <- which(comm[i, ])
    visited[idx] <- TRUE
    classes[[length(classes) + 1L]] <- state_names[idx]
  }

  classes
}

#' Validate a Communicating Class
#'
#' @description
#' Checks whether a set of state names forms a communicating class.
#'
#' @param P A `StochMat` object.
#' @param c A non-empty character or integer vector containing state names.
#'
#' @return `TRUE` if `c` identifies a communicating class; otherwise `FALSE`.
#'   Invalid state names raise an error.
#'
#' @examples
#' P <- StochMat(matrix(c(0.5, 0.5, 0,
#'                        0.5, 0.5, 0,
#'                          0,   0, 1),
#'                      nrow = 3, byrow = TRUE))
#'
#' is_com_class(P, c(1L, 3L))
#' is_com_class(P, 3L)
#'
#' @export
is_com_class <- function(P, c) {
  check_state_class(P, c)$communicating
}

check_state_class <- function(P, c) {
  if (!inherits(P, "StochMat")) {
    stop("`P` must be a `StochMat` object.", call. = FALSE)
  }
  P <- validate_StochMat(P)
  if (length(c) == 0L) {
    stop("`c` must be a non-empty vector.", call. = FALSE)
  }
  if (anyNA(c)) {
    stop("`c` contains NAs.", call. = FALSE)
  }
  class_names <- as.character(c)
  state_names <- get_histories(P)
  if (!all(class_names %in% state_names)) {
    stop("All values in `c` must be valid state names.", call. = FALSE)
  }

  classes <- mc_classes_validated(P)
  communicating <- any(vapply(classes, setequal, logical(1), y = class_names))
  list(P = P, names = class_names, communicating = communicating)
}

#' Identify a Recurrent Class
#'
#' @description
#' Checks whether a set of states forms a recurrent class.
#'
#' @param P A `StochMat` object.
#' @param c A non-empty character or integer vector containing state names.
#'
#' @return `TRUE` for a closed communicating class and `FALSE` for a transient
#'   communicating class. An error is raised if `c` does not identify a
#'   communicating class.
#'
#' @examples
#' P <- StochMat(matrix(c(0.5, 0.5, 0,
#'                        0.5, 0.5, 0,
#'                          0,   0, 1),
#'                      nrow = 3, byrow = TRUE))
#'
#' is_rec_class(P, c(1L, 2L))
#' is_rec_class(P, 3L)
#'
#' @export
is_rec_class <- function(P, c) {
  is_recurrent_class_checked(check_state_class(P, c))
}

is_recurrent_class_checked <- function(state_class) {
  if (!state_class$communicating) {
    stop("`c` must identify a communicating class.", call. = FALSE)
  }
  is_closed_class(state_class$P, state_class$names)
}

# Check a known communicating class for transitions to outside states.
is_closed_class <- function(P, class_names) {
  outside <- setdiff(get_histories(P), class_names)
  if (length(outside) == 0L) {
    return(TRUE)
  }
  !any(P[class_names, outside, drop = FALSE] > 0)
}

#' Stationary Distribution on a Recurrent Class
#'
#' @description
#' Computes the stationary distribution associated with a recurrent
#' communicating class and embeds it in the full state space.
#'
#' @param P A `StochMat` object.
#' @param c A non-empty character or integer vector containing the state names
#'   in a recurrent class.
#'
#' @details
#' The stationary probabilities within the class are computed with the
#' Grassmann, Taksar and Heyman (1985) algorithm, using off-diagonal
#' transition probabilities. See [stat()] for the limits of this calculation
#' when intermediate transition products underflow.
#'
#' @return
#' A `StochVec` containing the stationary probabilities. States outside the
#' recurrent class have probability zero.
#'
#' @inherit stat references
#'
#' @importFrom stats setNames
#'
#' @examples
#' P <- StochMat(matrix(c(0.8, 0.2, 0,
#'                        0.3, 0.7, 0,
#'                          0,   0, 1),
#'                      nrow = 3, byrow = TRUE))
#'
#' stat_on_class(P, c(1L, 2L))
#' stat_on_class(P, 3L)
#'
#' @export
stat_on_class <- function(P, c) {
  state_class <- check_state_class(P, c)
  if (!is_recurrent_class_checked(state_class)) {
    stop("`c` must identify a recurrent class.", call. = FALSE)
  }
  stat_on_closed_class(state_class$P, state_class$names)
}

stat_on_closed_class <- function(P, class_names) {
  state_names <- get_histories(P)
  Pc <- P[class_names, class_names, drop = FALSE]
  pic <- gth_stationary(Pc)
  if (max(abs(as.numeric(pic %*% Pc) - pic)) >
      sqrt(.Machine$double.eps)) {
    stop("Could not compute a valid stationary distribution.", call. = FALSE)
  }

  # Embed in full state space
  pi_full <- setNames(
    numeric(length(state_names)),
    state_names
  )
  pi_full[class_names] <- pic
  result <- StochVec(pi_full)
  attr(result, "order") <- attr(P, "order", exact = TRUE)
  result
}

# Grassmann, Taksar and Heyman (1985), doi:10.1287/opre.33.5.1107.
# P is the transition matrix of one closed communicating class.
gth_stationary <- function(P) {
  n <- nrow(P)
  remaining <- seq_len(n)
  eliminated <- integer(n - 1L)
  diag(P) <- 0

  for (step in seq_along(eliminated)) {
    exit_rates <- rowSums(P[remaining, remaining, drop = FALSE])
    # The largest exit rate keeps every elimination multiplier at most one.
    pivot <- which.max(exit_rates)
    state <- remaining[pivot]
    exit_rate <- exit_rates[pivot]
    if (!is.finite(exit_rate) || exit_rate <= 0) {
      stop("Could not compute a valid stationary distribution.", call. = FALSE)
    }
    eliminated[step] <- state
    remaining <- remaining[-pivot]

    incoming <- P[remaining, state] / exit_rate
    reduced <- P[remaining, remaining, drop = FALSE] +
      outer(incoming, P[state, remaining])
    diag(reduced) <- 0
    P[remaining, remaining] <- reduced
    P[remaining, state] <- incoming
  }

  # Restore the eliminated states in reverse order. Rescale at each step
  # so the weights stay bounded even when stationary probabilities vary widely.
  probabilities <- numeric(n)
  probabilities[remaining] <- 1
  for (state in rev(eliminated)) {
    weight <- sum(probabilities[remaining] * P[remaining, state])
    probabilities[remaining] <- probabilities[remaining] / (1 + weight)
    probabilities[state] <- weight / (1 + weight)
    remaining <- c(remaining, state)
  }
  probabilities
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Irreducibility                   ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

#' Test Whether a Markov Chain is Irreducible
#'
#' @description
#' Determines whether all states of a finite Markov chain communicate.
#'
#' @param x A valid `MarkovChain` or `StochMat` object.
#' @param ... Additional arguments passed to methods. Currently unused.
#'
#' @return A single logical value: `TRUE` if the chain is irreducible and
#'   `FALSE` otherwise.
#'
#' @export
is_irreducible <- function(x, ...) {
  UseMethod("is_irreducible", x)
}

#' @rdname is_irreducible
#' @export
is_irreducible.MarkovChain <- function(x, ...) {
  length(mc_classes.MarkovChain(x, ...)) == 1L
}

#' @rdname is_irreducible
#' @export
is_irreducible.StochMat <- function(x, ...) {
  length(mc_classes.StochMat(x, ...)) == 1L
}

#' @rdname is_irreducible
#' @export
is_irreducible.default <- function(x, ...) {
  stop(
    "`x` must be a `MarkovChain` or `StochMat` object.",
    call. = FALSE
  )
}


#' Recurrent, Transient, and Absorbing States
#'
#' Classify the states and communicating classes of a finite Markov chain.
#'
#' @inheritParams hitting
#' @details A recurrent class is a communicating class with no transition to
#'   another class. States in the remaining classes are transient. An
#'   absorbing state forms a recurrent class by itself.
#' @return rec_classes() and trans_classes() return lists of character
#'   vectors. rec_states(), trans_states(), and abs_states() return
#'   character vectors in transition matrix order. An empty result contains
#'   zero classes or states.
#' @seealso [mc_classes()], [is_rec_class()]
#' @examples
#' P <- StochMat(matrix(c(0.5, 0.5, 0, 1), 2, byrow = TRUE))
#' rec_classes(P)
#' trans_classes(P)
#' rec_states(P)
#' trans_states(P)
#' abs_states(P)
#' @name state_classes
#' @export
rec_classes <- function(x) {
  classify_classes(mc_matrix(x))$recurrent
}

#' @rdname state_classes
#' @export
trans_classes <- function(x) {
  classify_classes(mc_matrix(x))$transient
}

#' @rdname state_classes
#' @export
rec_states <- function(x) {
  P <- mc_matrix(x)
  setdiff(rownames(P), transient_names(P))
}

#' @rdname state_classes
#' @export
trans_states <- function(x) {
  transient_names(mc_matrix(x))
}

#' @rdname state_classes
#' @export
abs_states <- function(x) {
  P <- mc_matrix(x)
  outgoing <- P > 0
  diag(outgoing) <- FALSE
  rownames(P)[rowSums(outgoing) == 0]
}

classify_classes <- function(P) {
  classes <- mc_classes_validated(P)
  closed <- vapply(classes, function(states) is_closed_class(P, states),
                   logical(1))
  list(recurrent = classes[closed], transient = classes[!closed])
}

class_states <- function(P, classes) {
  rownames(P)[rownames(P) %in% unlist(classes, use.names = FALSE)]
}

transient_names <- function(P) {
  class_states(P, classify_classes(P)$transient)
}

#' Absorption Probabilities and Mean Times
#'
#' Describe the first entry of a finite Markov chain into any closed class.
#'
#' @inheritParams hitting
#' @param by_class A single logical value. If TRUE, sum the entry
#'   probabilities within each closed class.
#' @details Let Q be the transition matrix restricted to transient states
#'   and R the block for transitions from transient to recurrent states.
#'   The probability matrix solves \eqn{(I-Q)B=R}. The mean times solve
#'   \eqn{(I-Q)m=\mathbf{1}}.
#'   These are the absorbing-chain equations of Grinstead and Snell
#'   (1997), section 11.2, with the recurrent states as the entry targets.
#' @return abs_prob() returns a numeric matrix with transient states in
#'   rows and recurrent destination states in columns, or one column per
#'   closed class (named by its first state). abs_mean() returns a named
#'   numeric vector ordered by transient state. With no transient states,
#'   the results have zero rows or zero length, respectively.
#' @inherit hitting references
#' @seealso [hit_prob()], [hit_mean()], [rec_classes()]
#' @examples
#' P <- StochMat(matrix(c(0.5, 0.5, 0, 1), 2, byrow = TRUE))
#' abs_prob(P)
#' abs_mean(P)
#' @name absorption
#' @export
abs_prob <- function(x, by_class = FALSE) {
  P <- mc_matrix(x)
  if (!is.logical(by_class) || length(by_class) != 1L ||
      !is.null(dim(by_class)) || is.na(by_class)) {
    stop("'by_class' must be TRUE or FALSE.", call. = FALSE)
  }
  classes <- classify_classes(P)
  transient <- class_states(P, classes$transient)
  recurrent <- class_states(P, classes$recurrent)
  entry <- P[transient, recurrent, drop = FALSE]
  if (by_class) {
    groups <- classes$recurrent
    names(groups) <- vapply(groups, function(states) states[1L], character(1))
    entry <- block_totals(entry, groups)
  }
  if (!length(transient)) return(entry)
  result <- solve_exit_validated(P, transient, entry)
  dimnames(result) <- dimnames(entry)
  result[] <- pmin(1, pmax(0, result))
  result
}

#' @rdname absorption
#' @export
abs_mean <- function(x) {
  P <- mc_matrix(x)
  transient <- transient_names(P)
  if (!length(transient)) return(setNames(numeric(), transient))
  times <- solve_exit_validated(P, transient, rep(1, length(transient)))
  setNames(as.numeric(times), transient)
}

#' Solve a Markov Chain Exit System by Gaussian Elimination
#'
#' Solve \eqn{(I-Q)X=B} for a transient state block \eqn{Q}, or compute
#' its fundamental matrix \eqn{(I-Q)^{-1}}.
#'
#' @param x A [MarkovChain()] or [StochMat()] containing the full transition
#'   matrix. For a higher-order chain, select history labels in `states`.
#' @param states A nonempty character vector of distinct state or history
#'   names. Every selected state must be able to reach the complement.
#' @param rhs A numeric vector of length `length(states)` or a numeric matrix
#'   with that many rows and at least one column. Entries must be finite and
#'   nonnegative and are matched by position in `states`. The default, `NULL`,
#'   uses the identity matrix.
#' @details Here \eqn{Q} is the block of the transition matrix indexed by
#'   `states`. An all-ones right-hand side gives the expected number of steps
#'   to exit the block from each selected starting state.
#'
#'   The solver first tries [base::solve()] with row scaling. If that fails
#'   or gives a negative or nonfinite result, it uses the GTH-like Gaussian
#'   elimination of Alfa, Xue, and Ye (2002, Section 3.1, Algorithm 1),
#'   specialized to \eqn{I-Q}. It uses the explicit exit probabilities as
#'   row sums and the internal transitions as negated off-diagonal entries.
#'   The implementation chooses the largest current diagonal as the pivot
#'   and updates all right-hand sides during elimination. This preserves
#'   rare exits that could be lost when subtracting nearly equal numbers.
#'   At extreme scales, exit probabilities can still underflow and the
#'   solution can exceed the range of double precision.
#' @return A named numeric vector for a vector `rhs`, or a numeric matrix
#'   for a matrix or `NULL` `rhs`. Solution rows follow `states`. A matrix
#'   result keeps the right-hand-side column names. With `rhs = NULL`,
#'   both dimensions of the fundamental matrix are named by `states`.
#' @references
#'   Alfa, A. S., Xue, J., and Ye, Q. (2002).
#'   Accurate computation of the smallest eigenvalue of a diagonally
#'   dominant M-matrix. \emph{Mathematics of Computation}, 71(237), 217--236.
#'   \doi{10.1090/S0025-5718-01-01325-4}.
#' @seealso [abs_mean()], [hit_mean()], [mttf()]
#' @examples
#' P <- StochMat(matrix(c(0.5, 0.5, 0, 1), 2, byrow = TRUE))
#' solve_exit(P, "1")
#' solve_exit(P, "1", rhs = 1)
#' @export
solve_exit <- function(x, states, rhs = NULL) {
  P <- mc_matrix(x)
  states <- select_mc_states(states, rownames(P), "states", allow_null = FALSE)
  n <- length(states)
  if (is.null(rhs)) {
    rhs <- diag(n)
    colnames(rhs) <- states
  }
  if (!is.numeric(rhs) || is.complex(rhs) ||
      !(is.null(dim(rhs)) || is.matrix(rhs)) || NROW(rhs) != n ||
      !length(rhs) || any(!is.finite(rhs)) || any(rhs < 0)) {
    stop("`rhs` must be a finite nonnegative numeric vector or matrix with one row per selected state.",
         call. = FALSE)
  }
  solution <- solve_exit_validated(P, states, rhs)
  if (is.matrix(rhs)) {
    dimnames(solution) <- list(states, colnames(rhs))
  } else {
    names(solution) <- states
  }
  solution
}

solve_exit_validated <- function(P, states, rhs) {
  rates <- P[states, states, drop = FALSE]
  diag(rates) <- 0
  exit <- rowSums(P[states, setdiff(colnames(P), states), drop = FALSE])
  if (any(exit == 0) && !all(graph_reach(t(rates) > 0, which(exit > 0)))) {
    stop("Every selected state must be able to exit the selected set.",
         call. = FALSE)
  }

  # Assemble and scale the system from explicit off-diagonal probabilities.
  scale <- exit + rowSums(rates)
  system <- -rates
  diag(system) <- scale
  scaled_rhs <- rhs / scale
  if (all(is.finite(scaled_rhs))) {
    result <- tryCatch(
      solve(system / scale, scaled_rhs, tol = sqrt(.Machine$double.eps)),
      error = function(e) NULL
    )
    if (!is.null(result) && all(is.finite(result)) && all(result >= 0)) {
      return(result)
    }
  }
  exit_elimination(rates, exit, rhs)
}

# Preserve explicit exit probabilities when internal transitions nearly cancel
# the diagonal in a direct solve. Eliminate with nonnegative operations.
exit_elimination <- function(rates, exit, rhs) {
  values <- as.matrix(rhs)
  remaining <- seq_along(exit)
  pivots <- integer(length(remaining))
  totals <- numeric(length(remaining))

  for (step in seq_along(pivots)) {
    outgoing <- exit[remaining] + rowSums(rates[remaining, remaining, drop = FALSE])
    position <- which.max(outgoing)
    pivot <- remaining[position]
    pivots[step] <- pivot
    totals[pivot] <- outgoing[position]
    if (totals[pivot] == 0) {
      stop("Exit probabilities are below numerical precision.", call. = FALSE)
    }
    remaining <- remaining[-position]
    connected <- remaining[rates[remaining, pivot] > 0]
    incoming <- rates[connected, pivot] / totals[pivot]
    exit[connected] <- exit[connected] + incoming * exit[pivot]
    values[connected, ] <- values[connected, , drop = FALSE] +
      outer(incoming, values[pivot, ])
    rates[connected, remaining] <- rates[connected, remaining, drop = FALSE] +
      outer(incoming, rates[pivot, remaining])
    diag(rates) <- 0
  }

  result <- values
  solved <- integer()
  for (pivot in rev(pivots)) {
    connected <- solved[rates[pivot, solved] > 0]
    result[pivot, ] <- values[pivot, ] / totals[pivot]
    if (length(connected)) {
      result[pivot, ] <- result[pivot, ] + as.numeric(
        (rates[pivot, connected] / totals[pivot]) %*%
          result[connected, , drop = FALSE]
      )
    }
    solved <- c(solved, pivot)
  }
  if (is.null(dim(rhs))) as.numeric(result) else result
}

#' Mean Recurrence Time
#'
#' @inheritParams hitting
#' @details The mean positive return time to a recurrent state is
#'   \eqn{1/\pi_i}, using the stationary distribution normalized within its
#'   closed class. A self-transition is a return at step one.
#' @return A named numeric vector of mean steps to return, in transition
#'   matrix order, for recurrent states only.
#' @inherit hitting references
#' @examples
#' P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE))
#' rec_mean(P)
#' @export
rec_mean <- function(x) {
  P <- mc_matrix(x)
  classes <- classify_classes(P)$recurrent
  recurrent <- class_states(P, classes)
  result <- setNames(numeric(length(recurrent)), recurrent)
  for (states in classes) {
    result[states] <- 1 / gth_stationary(P[states, states, drop = FALSE])
  }
  result
}

#' Test State Accessibility
#'
#' @inheritParams hitting
#' @param from A nonempty character vector of distinct starting state names.
#' @param to A nonempty character vector of distinct destination state names.
#' @details A state is accessible if it can be reached with positive
#'   probability in some number of steps. Zero steps allow each state to
#'   reach itself.
#' @return A logical value for one pair, or a logical matrix with origins
#'   in rows and destinations in columns.
#' @examples
#' P <- StochMat(matrix(c(0.5, 0.5, 0, 1), 2, byrow = TRUE))
#' is_accessible(P, "1", "2")
#' @export
is_accessible <- function(x, from, to) {
  P <- mc_matrix(x)
  states <- rownames(P)
  from <- select_mc_states(from, states, "from", allow_null = FALSE)
  to <- select_mc_states(to, states, "to", allow_null = FALSE)
  adjacency <- P > 0
  result <- vapply(match(from, states), function(origin) {
    graph_reach(adjacency, origin)[match(to, states)]
  }, logical(length(to)))
  if (length(result) == 1L) return(as.logical(result))
  t(matrix(result, length(to), length(from), dimnames = list(to, from)))
}

graph_reach <- function(adjacency, origins) {
  is.finite(graph_distances(adjacency, origins))
}

graph_distances <- function(adjacency, origins) {
  distance <- rep(Inf, nrow(adjacency))
  distance[origins] <- 0
  frontier <- origins
  step <- 0L
  while (length(frontier)) {
    frontier <- which(is.infinite(distance) &
                        colSums(adjacency[frontier, , drop = FALSE]) > 0)
    step <- step + 1L
    distance[frontier] <- step
  }
  distance
}

#' Period of an Irreducible Chain
#'
#' @inheritParams hitting
#' @details The period is the greatest common divisor of positive return
#'   times with nonzero probability. The implementation uses distances
#'   from a root in the transition graph and takes the greatest common
#'   divisor of \eqn{d(i)+1-d(j)} over directed edges.
#' @return A positive integer. A reducible chain raises an error.
#' @seealso [mix_time()]
#' @examples
#' P <- StochMat(matrix(c(0, 1, 1, 0), 2))
#' period(P)
#' @export
period <- function(x) {
  chain_period(mc_matrix(x))
}

chain_period <- function(P) {
  adjacency <- P > 0
  distance <- graph_distances(adjacency, 1L)
  if (any(!is.finite(distance)) || !all(graph_reach(t(adjacency), 1L))) {
    stop("The chain must be irreducible.", call. = FALSE)
  }
  if (any(diag(adjacency))) return(1L)
  edges <- which(adjacency, arr.ind = TRUE)
  gcd <- 0
  for (difference in unique(abs(distance[edges[, 1L]] + 1 -
                                distance[edges[, 2L]]))) {
    while (difference != 0) {
      remainder <- gcd %% difference
      gcd <- difference
      difference <- remainder
    }
    if (gcd == 1) break
  }
  as.integer(gcd)
}

#' Test Detailed Balance
#'
#' @inheritParams hitting
#' @param tol A single finite nonnegative absolute tolerance.
#' @details Checks whether stationary flows satisfy
#'   \eqn{\pi_i P_{ij}=\pi_j P_{ji}} to within tol for every pair.
#' @section Numerical tolerance:
#' The default `tol = sqrt(.Machine$double.eps)` is about `1.5e-8` and
#' applies to absolute differences in stationary flow. A rare one-way
#' transition can pass the check when its stationary flow is below `tol`.
#' If such differences matter, choose `tol` below the smallest flow
#' imbalance you want to detect. With `tol = 0`, even differences from
#' floating-point rounding can fail the check.
#' @return A logical value. A reducible chain raises an error.
#' @examples
#' P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE))
#' is_reversible(P)
#'
#' # The one-way cycle has a stationary flow of p / 3 along each edge.
#' p <- 1e-18
#' cycle <- StochMat(rbind(c(1 - p, p, 0), c(0, 1 - p, p), c(p, 0, 1 - p)))
#' is_reversible(cycle)
#' is_reversible(cycle, tol = p / 10)
#' @export
is_reversible <- function(x, tol = sqrt(.Machine$double.eps)) {
  P <- mc_matrix(x)
  validate_mc_tolerance(tol)
  adjacency <- P > 0
  if (!all(graph_reach(adjacency, 1L)) ||
      !all(graph_reach(t(adjacency), 1L))) {
    stop("The chain must be irreducible.", call. = FALSE)
  }
  flow <- gth_stationary(P) * P
  all(abs(flow - t(flow)) <= tol)
}

#' Total Variation Mixing Time
#'
#' @inheritParams hitting
#' @param eps A single finite total variation threshold strictly between
#'   zero and one.
#' @param max_time A single positive integer search limit less than
#'   .Machine$integer.max.
#' @details For a finite irreducible aperiodic chain, searches for the first
#'   positive step at which the maximum over all starting states of the
#'   total variation distance to stationarity is at most eps. See Levin and
#'   Peres (2017), section 4.5. The search doubles the horizon until it
#'   brackets the threshold, then uses binary search with cached squared
#'   powers. Comparisons near the threshold are subject to rounding.
#' @return A positive integer, or zero for a one-state chain. A reducible
#'   or periodic chain raises an error, as does exceeding max_time.
#' @references
#' Levin, D. A., and Peres, Y. (2017). \emph{Markov Chains and Mixing Times},
#' 2nd edition. American Mathematical Society. \doi{10.1090/mbk/107}.
#' @examples
#' P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE))
#' mix_time(P)
#' @export
mix_time <- function(x, eps = 0.25, max_time = 10000L) {
  P <- mc_matrix(x)
  if (!is.numeric(eps) || length(eps) != 1L || !is.null(dim(eps)) ||
      !is.finite(eps) || eps <= 0 || eps >= 1) {
    stop("'eps' must be a number strictly between zero and one.", call. = FALSE)
  }
  if (length(max_time) != 1L || !is.null(dim(max_time)) ||
      !is_positive_integer(max_time) || max_time >= .Machine$integer.max) {
    stop("'max_time' must be a positive integer less than .Machine$integer.max.",
         call. = FALSE)
  }
  if (chain_period(P) != 1L) {
    stop("The chain must be aperiodic.", call. = FALSE)
  }
  if (nrow(P) == 1L) return(0L)
  stationary <- gth_stationary(P)
  within_threshold <- function(current) {
    max(rowSums(abs(sweep(current, 2L, stationary))) / 2) <= eps
  }

  powers <- list(P)
  current <- P
  lower <- upper <- 1
  identity <- diag(nrow(P))
  while (!within_threshold(current)) {
    if (upper == max_time) {
      stop("Mixing threshold was not reached by 'max_time'.", call. = FALSE)
    }
    lower <- upper + 1
    upper <- 2 * upper
    if (upper > max_time) {
      upper <- max_time
      current <- apply_matrix_power(powers, upper, identity)
    } else {
      current <- current %*% current
      current <- current / rowSums(current)
      powers[[length(powers) + 1L]] <- current
    }
  }

  while (lower < upper) {
    middle <- floor((lower + upper) / 2)
    if (within_threshold(apply_matrix_power(powers, middle, identity))) {
      upper <- middle
    } else {
      lower <- middle + 1
    }
  }
  as.integer(lower)
}

validate_mc_tolerance <- function(tol) {
  if (!is.numeric(tol) || length(tol) != 1L || !is.null(dim(tol)) ||
      !is.finite(tol) || tol < 0) {
    stop("'tol' must be a finite nonnegative number.", call. = FALSE)
  }
}


mc_matrix <- function(x) {
  if (inherits(x, "MarkovChain")) {
    return(validate_MarkovChain(x)$P)
  }
  if (inherits(x, "StochMat")) {
    return(validate_StochMat(x))
  }
  stop("`x` must be a `MarkovChain` or `StochMat` object.", call. = FALSE)
}
