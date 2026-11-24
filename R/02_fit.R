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
#'   the alphabet and its order. It must include every observed state.
#'   For higher-order chains the matrix includes the histories observed
#'   in the paths, in first-appearance order.
#' @param order A single positive integer giving the chain's order. For
#'   orders greater than one, every path must have at least `order`
#'   observations and original state labels cannot contain `-`.
#' @param init Initial distribution to attach to the fitted Markov chain.
#'   Must be exactly one of:
#'   \describe{
#'     \item{`"uniform"`}{Uniform distribution over the state space.}
#'     \item{`"realized"`}{Empirical distribution of the initial states or
#'       histories across paths. This is the default.}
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
#' The conditional maximum likelihood estimate divides each transition
#' count by its origin's total departures (Anderson and Goodman, 1957).
#' For higher orders, the origins and destinations are overlapping
#' histories. For example, the path `a, b, c` contributes the transition
#' `a-b` to `b-c` at order two. A path with exactly `order` observations
#' contributes an initial history and zero transitions. Counts are pooled
#' within paths, and estimation requires at least one observed transition.
#'
#' At order one, a state with no observed departures is treated as
#' absorbing and triggers a warning. At higher orders, a history with
#' no observed departures causes an error identifying that history.
#'
#' The row-normalized transition matrix is validated by [StochMat()].
#'
#' @return A `MarkovChain` object at the requested order.
#' @references
#' Anderson, T. W., and Goodman, L. A. (1957). Statistical inference about
#' Markov chains. \emph{The Annals of Mathematical Statistics}, 28(1), 89--110.
#' \doi{10.1214/aoms/1177707039}.
#'
#' @seealso [trans_counts()], [MarkovChain()], [sim()], [stat()]
#'
#' @inherit MarkovChain examples
#' @examples
#' paths <- list(c("a", "b", "a", "b"), c("b", "a", "b"))
#' x <- fit(paths, order = 2L)
#' trans_counts(paths, order = 2L)
#' sim(6, x, initial = "a-b")
#' @export
fit <- function(x, init = "realized", states = NULL, order = 1L) {

  if (!is.character(init) || length(init) != 1L ||
      !is.null(dim(init)) || !init %in% c("realized", "uniform", "stationary")) {
    stop(
      '`init` must be one of "realized", "uniform", or "stationary".',
      call. = FALSE
    )
  }

  order <- validate_chain_order(order)
  paths <- transition_paths(x, states, order)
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
    if (order > 1L) {
      stop("No observed departures from histories: ",
           paste(sQuote(zero_states), collapse = ", "), ".", call. = FALSE)
    }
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

  MarkovChain(a = a, P = P, order = order)
}

#' Count Observed Transitions
#'
#' @inheritParams fit
#' @details Counts adjacent states or overlapping histories within each
#'   path. A path of length `order` contributes zero transitions.
#' @return A square integer matrix with origins in rows and destinations in
#'   columns. Row sums are observed departure counts, with zero rows for
#'   states or histories with no observed departures.
#' @examples
#' paths <- list(c("a", "b", "a"), c("b", "b"))
#' trans_counts(paths, states = c("a", "b", "c"))
#' trans_counts(paths, order = 2L)
#' @seealso [fit()]
#' @export
trans_counts <- function(x, states = NULL, order = 1L) {
  order <- validate_chain_order(order)
  count_transitions(transition_paths(x, states, order))
}

transition_paths <- function(x, states, order) {
  paths <- observed_paths(x, states)
  if (order == 1L) return(paths)

  short <- which(paths$widths < order)
  if (length(short)) {
    stop(sprintf("Paths must have at least %d observations. Too short: %s.",
                 order, paste(short, collapse = ", ")), call. = FALSE)
  }
  validate_history_labels(paths$states)

  widths <- paths$widths - order + 1L
  first_positions <- rep.int(paths$first - 1L, widths) + sequence(widths)
  histories <- history_labels_at(paths$states[paths$ids], first_positions, order)
  encoded <- index_trajectories(histories, widths)
  encoded$states <- unique(histories)
  encoded$ids <- match(histories, encoded$states)
  encoded
}

history_labels_at <- function(labels, starts, order) {
  components <- lapply(seq_len(order) - 1L, function(offset) {
    labels[starts + offset]
  })
  do.call(paste, c(components, list(sep = "-")))
}

validate_history_labels <- function(states) {
  reserved <- grepl("-", states, fixed = TRUE)
  if (any(reserved)) {
    stop("Original state labels cannot contain '-' for higher-order chains: ",
         paste(sQuote(states[reserved]), collapse = ", "), ".",
         call. = FALSE)
  }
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
