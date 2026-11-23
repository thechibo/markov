# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Estimate Markov Chain Parameters                                          ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

#' Estimate a Markov Chain from One or More Trajectories
#'
#' @description
#' Estimates a time-homogeneous, discrete-time Markov chain from an observed
#' sequence of states or independent trajectories sharing a transition matrix.
#'
#' @param x An atomic vector or factor of observed states in time order, or
#'   an atomic matrix with one independent trajectory per row and observation
#'   times in columns, or a nonempty list of vectors or factors representing
#'   independent paths of possibly different lengths. Vectors and matrix
#'   rows must have at least two observations. List elements can have one
#'   observation. Missing values and empty state labels are not allowed.
#' @param states Optional nonempty vector of distinct state values defining
#'   the state space and its order. It must include every observed state.
#' @param init Initial distribution to attach to the fitted Markov chain.
#'   Must be exactly one of:
#'   \describe{
#'     \item{`"uniform"`}{Uniform distribution over the state space.}
#'     \item{`"realized"`}{Empirical distribution of the initial states across paths; for one path, concentrated on its first state. This is the default choice.}
#'     \item{`"stationary"`}{The unique stationary distribution of the estimated transition matrix (via `stat()`).}
#'   }
#'
#' @details
#' By default, the state space consists of distinct observed values, reading
#' matrix rows or list elements in order. Numeric and ordered observations
#' give sorted states. List elements must share a type, with integer and
#' double values accepted together and factors accepted with character
#' paths. Ordered factors retain their order when all paths have the same
#' ordered levels. Otherwise, states follow their first appearance.
#' Numeric state labels use additional precision when needed to distinguish
#' values with identical default character representations.
#'
#' The function computes the empirical transition frequencies and normalizes by
#' row to obtain a transition probability matrix. Counts are pooled over paths;
#' no transitions are counted between the end of one path and the next path.
#' For estimation, at least one transition must be observed across the paths.
#'
#' If a state never appears as an origin (i.e., it is never observed at times
#' `t = 1, ..., n-1`), the corresponding transition row has no empirical counts.
#' In that case the function treats that state as absorbing (probability 1 on the
#' diagonal) and emits a warning.
#'
#' The row-normalized transition matrix is validated by [StochMat()].
#'
#' @return A `MarkovChain` object.
#'
#' @seealso [trans_counts()], [MarkovChain()], [sim()], [stat()]
#'
#' @inherit MarkovChain examples
#' @export
fit <- function(x, init = "realized", states = NULL) {

  if (!is.character(init) || length(init) != 1L ||
      !is.null(dim(init)) || !init %in% c("realized", "uniform", "stationary")) {
    stop(
      '`init` must be one of "realized", "uniform", or "stationary".',
      call. = FALSE
    )
  }

  paths <- observed_paths(x, states)
  if (!length(paths$from)) {
    stop("At least one within-path transition is required to fit a chain.",
         call. = FALSE)
  }
  P <- count_transitions(paths)
  labels <- paths$states
  s <- length(labels)

  # Row-normalize to transition probabilities
  rs <- rowSums(P)

  # Handle states that never appear as an origin (row sum = 0)
  if (any(rs == 0)) {
    zero_states <- labels[rs == 0]
    warning(
      "Some states never appear as an origin in `x`;
      treating them as absorbing states: ",
      paste(zero_states, collapse = ", ")
    )
    for (i in which(rs == 0)) {
      P[i, i] <- 1
    }
    rs <- rowSums(P)
  }

  P <- sweep(P, 1, rs, "/")

  # Initial distribution
  if (init == "uniform") {
    a <- rep(1 / s, s)
    names(a) <- labels
  } else if (init == "realized") {
    a <- setNames(tabulate(paths$ids[paths$first], nbins = s) /
                    length(paths$first), labels)
  } else { # init == "stationary"
    a <- stat(StochMat(P))
    if (is.list(a)) {
      stop("A unique stationary distribution is required for 'init = \"stationary\"'.",
           call. = FALSE)
    }
    a <- setNames(as.numeric(a), labels)
  }

  MarkovChain(a = a, P = P)
}

#' Count Observed Transitions
#'
#' @inheritParams fit
#' @details Counts adjacent states within each path. A one-observation
#'   path contributes no transitions.
#' @return A square integer matrix indexed by starting state in rows and
#'   destination state in columns. Row sums are the observed departure
#'   counts. Declared states with no observed departures have zero rows.
#' @examples
#' paths <- list(c("a", "b", "a"), c("b", "b"))
#' trans_counts(paths, states = c("a", "b", "c"))
#' @seealso [fit()]
#' @export
trans_counts <- function(x, states = NULL) {
  count_transitions(observed_paths(x, states))
}

count_transitions <- function(paths) {
  ids <- factor(paths$ids, levels = seq_along(paths$states),
                labels = paths$states)
  unclass(table(ids[paths$from], ids[paths$to], dnn = NULL))
}

observed_paths <- function(x, states = NULL) {
  paths <- if (is.list(x) && is.null(dim(x))) {
    list_trajectory_data(x)
  } else {
    trajectory_data(validate_trajectories(x))
  }
  observed <- unique(paths$values)
  if (is.numeric(observed) || is.ordered(observed)) {
    observed <- sort(observed)
  }
  observed_labels <- trajectory_labels(observed)
  if (anyNA(observed_labels) || any(!nzchar(observed_labels)) ||
      anyDuplicated(observed_labels)) {
    stop("State labels in `x` must be unique, non-missing, and non-empty.",
         call. = FALSE)
  }

  indices <- match(paths$values, observed)
  if (is.null(states)) {
    paths$states <- observed_labels
    paths$ids <- indices
    return(paths)
  }
  if (!is.atomic(states) || !is.null(dim(states)) || !length(states) ||
      anyNA(states) || anyDuplicated(states)) {
    stop("`states` must contain distinct, non-missing state values.",
         call. = FALSE)
  }
  labels <- trajectory_labels(states)
  if (anyNA(labels) || any(!nzchar(labels)) || anyDuplicated(labels)) {
    stop("`states` must have distinct, nonempty labels.", call. = FALSE)
  }
  state_index <- if (is.numeric(observed) && is.numeric(states)) {
    match(observed, states)
  } else {
    matched <- match(observed_labels, labels)
    if (is.numeric(observed) && !is.complex(observed) && is.character(states)) {
      precise <- match(sprintf("%.17g", observed), labels)
      matched[!is.na(precise)] <- precise[!is.na(precise)]
    }
    matched
  }
  if (anyNA(state_index)) {
    stop("`states` must include every observed state.", call. = FALSE)
  }
  paths$states <- labels
  paths$ids <- state_index[indices]
  paths
}

trajectory_labels <- function(values) {
  labels <- as.character(values)
  if (is.numeric(values) && !is.complex(values) && anyDuplicated(labels)) {
    labels <- sprintf("%.17g", values)
  }
  labels
}

list_trajectory_data <- function(x) {
  valid <- vapply(x, function(path) {
    is.atomic(path) && is.null(dim(path)) && length(path) > 0L
  }, logical(1))
  if (!length(x) || !all(valid)) {
    stop("`x` must be a nonempty list of nonempty atomic vectors.",
         call. = FALSE)
  }
  if (any(vapply(x, anyNA, logical(1)))) {
    stop("`x` contains NA values.", call. = FALSE)
  }
  modes <- vapply(x, function(path) {
    if (is.factor(path)) return("character")
    if (is.numeric(path) && !is.complex(path)) return("numeric")
    typeof(path)
  }, character(1))
  if (length(unique(modes)) != 1L) {
    stop("All paths in `x` must use the same state type.", call. = FALSE)
  }
  values <- if (modes[1L] == "character") {
    unlist(lapply(x, as.character), use.names = FALSE)
  } else {
    unlist(x, use.names = FALSE)
  }
  ordered_paths <- all(vapply(x, function(path) {
    is.ordered(path) && identical(levels(path), levels(x[[1L]]))
  }, logical(1)))
  if (ordered_paths) values <- ordered(values, levels(x[[1L]]))
  index_trajectories(values, lengths(x))
}
