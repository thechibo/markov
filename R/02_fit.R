# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Estimate Markov Chain Parameters                                          ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

#' Estimate a Markov Chain from One or More Trajectories
#'
#' @description
#' Estimates a time-homogeneous, discrete-time Markov chain from an observed
#' sequence of states or independent trajectories sharing a transition matrix.
#'
#' @param x An indexed [path()], an aligned [paths()] collection, a univariate
#'   [stats::ts()] series, a vector of states in time order (including dates,
#'   date-times, durations and factors), an atomic matrix with one independent path per row, or a nonempty
#'   list of independent paths of possibly different lengths. List elements
#'   can be indexed paths, univariate series or state vectors. Bare vectors and matrix rows
#'   must have at least two observations. Indexed paths and list elements
#'   can have one observation. Empty state labels are rejected.
#'   Numeric `NaN`, `Inf` and `-Inf` are rejected as observations and
#'   declared states. To use these strings as labels, supply character data.
#'   Other single-trajectory classes can supply an [as.path()] method.
#'   Path indices must use a regular integer step grid. [path()] describes
#'   the conversion of dates, date-times and durations to consistent state labels.
#' @param states Optional nonempty vector of distinct state values defining
#'   the alphabet and its order. It must include every observed state.
#'   For higher-order chains the matrix includes the histories observed
#'   in the paths, in first-appearance order.
#' @param direction Display direction for an inherited ordered factor ranking.
#'   The default, `"descending"`, lists the highest-ranked state first.
#'   Use `"ascending"` to list the lowest-ranked state first. This leaves
#'   the factor's ranking and the order of the fitted matrix unchanged.
#' @param order A single positive integer giving the chain's order. For
#'   orders greater than one, every path must have at least `order`
#'   observations and original state labels cannot contain `-`.
#' @param constraints Optional named character matrix of transition constraints.
#'   Use `NA` for a free cell, a string such as `"0"` or `"0.25"` for a fixed
#'   probability, or an affine expression such as `"p"`, `"3p"`, `"3*p"`,
#'   `"1 - p"` or `"p + q"`. A shared parameter name has the same value wherever
#'   it occurs. Use `"p = 0.1"` to fix a cell while linking it to other cells.
#'   Columns name the next states. Rows name origin states at order one and
#'   overlapping histories such as `"a-b"` at higher orders.
#' @param init Initial distribution to attach to the fitted Markov chain.
#'   String choices are case-sensitive. Supply one of:
#'   \describe{
#'     \item{`"uniform"`}{Uniform distribution over the state space.}
#'     \item{`"realized"`}{Empirical distribution of the initial states or
#'       histories across paths. This is the default.}
#'     \item{`"stationary"`}{The unique stationary distribution of the estimated transition matrix (via `stat()`).}
#'     \item{Numeric vector or `StochVec`}{One finite, nonnegative
#'       probability per fitted state (or history), summing to one.
#'       Supply values in fitted row order, or name all states or histories
#'       to match by label. The supplied distribution leaves the transition estimate unchanged.}
#'   }
#'
#' @details
#' By default, the state space consists of distinct observed values, reading
#' matrix rows or list elements in order. Numeric and ordered observations
#' give sorted states. List elements must share a type, with integer and
#' double values accepted together and factors accepted with character
#' paths. Ordered factors retain their order when all paths have the same
#' ordered levels. Otherwise, states follow their first appearance. A message
#' reports when pooling drops factor levels or their ordering.
#' Numeric state labels use additional precision when needed to distinguish
#' values with identical default character representations.
#'
#' The same transition law is assumed at each observation step. The initial
#' distribution can differ from the stationary distribution, including when
#' fitting starts from the observed initial states. [test_const()] checks
#' whether transition probabilities are constant across observation steps
#' in aligned replicate paths. [stat()] addresses the separate question
#' of which distribution is invariant under the fitted transition matrix.
#' At a stationary start, each state's indicator has a constant mean and
#' variance, and its covariance with any other state's indicator depends
#' only on the lag. From a nonstationary start, both the marginal probabilities
#' and these moments can vary with the observation step.
#'
#' The conditional maximum likelihood estimate divides each transition
#' count by its origin's total departures (Anderson and Goodman, 1957).
#' For higher orders, the origins and destinations are overlapping
#' histories. For example, the path `a, b, c` contributes the transition
#' `a-b` to `b-c` at order two. A path with exactly `order` observations
#' contributes an initial history and zero transitions. Counts exclude
#' transitions between paths. An unrestricted fit requires at least one
#' observed transition.
#'
#' In an unrestricted fit at order one, a state with no observed departures is treated as
#' absorbing and triggers a warning. At higher orders, a history with
#' no observed departures causes an error identifying that history.
#'
#' The row-normalized transition matrix is validated by [StochMat()].
#'
#' @section Unindexed and indexed trajectories:
#' Like [stats::arima()], which uses [stats::as.ts()] to interpret an
#' unindexed vector as a regular series, `fit()` assigns an index during
#' preprocessing. A vector represents a single path at consecutive steps
#' starting at one. For a matrix, each row is an independent path and the
#' column positions give its steps. A list can hold independent paths of
#' different lengths. Transition counts and likelihood contributions are
#' computed separately within each path.
#'
#' An indexed [path()] keeps its supplied steps, and a univariate
#' [stats::ts()] keeps its observation times and frequency through [as.path()].
#' Each sampling interval for a `ts` is one model step. Use an explicit index
#' when observations are separated by gaps, or keep those steps as `NA`
#' placeholders in an unindexed input.
#'
#' @section Missing observations:
#' When observations are missing, `fit()` reports that it is using the
#' observed-data likelihood. This requires an unrestricted first-order chain
#' and assumes the missingness mechanism can be ignored in likelihood inference.
#' Supply
#' ordinary `NA` values in a vector, matrix, time series or list, or omit
#' unavailable steps from an indexed path. Use `as.path()` to preserve `NA`
#' values when creating an indexed path.
#' Given successive observed states \eqn{i} and \eqn{j} separated by
#' \eqn{d} steps, their conditional likelihood contribution is
#' \eqn{(P^d)_{ij}}. This sums over every possible intervening state.
#' Each independent path is conditioned on its first observed state.
#' Leading and trailing missing values and wholly unobserved paths supply no
#' transition information. With `init = "realized"`, each path with an
#' observation contributes its first observed state to the initial distribution.
#' Supply `states` for known states that never appear among the observations.
#'
#' The likelihood can have local or multiple maxima. A constrained optimizer
#' searches from several starting matrices, returns the best converged
#' solution, and warns if it finds distinct solutions with the same likelihood.
#' If the gaps leave the one-step matrix weakly identified, the solution may
#' be sensitive to the data. Use [stats::logLik()] to score incomplete paths
#' with a fitted model. Confidence intervals require a suitable covariance for
#' the missing-data estimator, supplied through `vcov` (see [ci_p()]).
#'
#' @section Constrained likelihood:
#' The column names of `constraints` define the state alphabet when `states`
#' is omitted. When `states` is supplied, names are matched to that alphabet.
#' At higher orders, include each observed history as a row. Additional
#' histories can be supplied. A shift to a history outside the matrix is
#' assigned probability zero.
#'
#' Fixed values, affine relations, nonnegativity and row sums are imposed
#' jointly when maximizing the conditional log-likelihood. With fixed
#' values alone, each row allocates its remaining mass in proportion to the
#' counts of its free cells. With linked cells, linear programming determines
#' feasibility and a sequential quadratic programming solver optimizes the
#' likelihood. An observed transition must have positive fitted probability.
#' Infeasible constraints and likelihoods with multiple maximizers give an
#' error. An unobserved row can be estimated if the constraints and other
#' observed transitions determine it.
#'
#' [stats::logLik()], [stats::AIC()] and [stats::BIC()] use the dimension of
#' the constrained transition model for fits made with `constraints`.
#' The package's existing asymptotic covariance and confidence-interval
#' methods are for unrestricted fits.
#'
#' @return A [FittedMarkovChain][is.FittedMarkovChain()] at the requested order. It retains the
#'   original input in `$data`. Use [stats::nobs()] for the number of
#'   likelihood contributions.
#' @references
#' Anderson, T. W., and Goodman, L. A. (1957). Statistical inference about
#' Markov chains. \emph{The Annals of Mathematical Statistics}, 28(1), 89--110.
#' \doi{10.1214/aoms/1177707039}.
#'
#' @srrstats {G1.0} The fit help cites Anderson and Goodman (1957) for the
#'   conditional maximum likelihood estimator.
#' @srrstats {G2.0a} The fit help gives the minimum path lengths, scalar order
#'   and single initialization choice.
#' @srrstats {G2.1a} The fit help documents vector, factor, matrix and list
#'   inputs and the state alphabet.
#' @srrstats {G2.3b} The fit initialization choices are documented as case-
#'   sensitive.
#' @srrstats {G2.5} The fit help explains how ordered and unordered factors
#'   affect state ordering.
#' @srrstats {TS1.0} The indexed trajectory interface retains supplied time
#'   information. The help documents internal coercion of vectors and matrix
#'   rows to consecutive steps, following the interface precedent of arima().
#' @srrstats {TS1.1} The fit help documents supported trajectory
#'   representations and gives examples with path lists and state codes from
#'   a regular ts series. The indexed path example preserves integer steps.
#' @srrstats {TS2.0} The observed-data fit diagnoses gaps and uses the
#'   integer step distance between endpoints. One-step counting requires
#'   consecutive observations.
#' @srrstats {TS2.1} The fit help explains automatic missing-data handling and the
#'   assumptions of the observed-data likelihood.
#' @srrstats {TS2.1b} Explicit NA and equivalent skipped steps give the
#'   same observed-data estimate. Each gap contributes a matrix power.
#' @srrstats {TS2.2} The fit details explain how stationary and nonstationary
#'   starts affect the means, variances and lagged covariances of state indicators.
#' @srrstats {TS2.3} The fit help distinguishes time homogeneity from a
#'   stationary initial distribution.
#' @seealso [trans_counts()], [MarkovChain()], [sim()], [stat()]
#'
#' @inherit MarkovChain examples
#' @examples
#' observed <- c("a", "a", "b", "b", "a")
#' fitted <- fit(observed)
#' nobs(fitted)
#' fit(observed, init = c(b = 0.75, a = 0.25))
#' indexed <- path(observed, step = 0:4)
#' fit(indexed)
#'
#' paths <- list(c("a", "b", "a", "b"), c("b", "a", "b"))
#' x <- fit(paths, order = 2L)
#' trans_counts(paths, order = 2L)
#' sim(6, x, initial = "a-b")
#'
#' # Fit consecutive state codes from a regular time series.
#' recorded <- stats::ts(c(1L, 1L, 2L, 2L, 1L), start = 2020, frequency = 4)
#' fit(recorded, states = c(1L, 2L), init = "uniform")
#'
#' constraints <- rbind(a = c(a = NA, b = "p"), b = c(a = "p", b = NA))
#' fit(paths, constraints = constraints)
#' fit(c("a", "a", NA, "b", "b", "a", "b"))
#' @export
fit <- function(x, init = "realized", states = NULL, order = 1L,
                constraints = NULL, direction = c("descending", "ascending")) {

  direction <- match.arg(direction)
  supplied_init <- is_probability_numeric(init)
  if (!supplied_init && (!is.character(init) || length(init) != 1L ||
      !is.null(dim(init)) || !init %in% c("realized", "uniform", "stationary"))) {
    stop(
      '`init` must be one of "realized", "uniform", or "stationary", or a probability vector.',
      call. = FALSE
    )
  }

  order <- validate_chain_order(order)
  if (!is.null(constraints)) {
    validate_constraint_matrix(constraints)
    if (is.null(states)) states <- colnames(constraints)
  }
  paths <- observed_paths(x, states, allow_missing = TRUE)
  ordered_levels <- if (is.ordered(states)) levels(states) else levels(paths$values)
  if (!is.ordered(states) && !is.ordered(paths$values)) ordered_levels <- NULL
  incomplete <- has_missing_observations(paths)
  if (incomplete) {
    if (order != 1L || !is.null(constraints)) {
      stop("Missing-data estimation requires order = 1 and no constraints.",
           call. = FALSE)
    }
    pairs <- observed_endpoint_pairs(paths)
    nobs <- length(pairs$gap)
    message("Missing observations detected. Using the observed-data likelihood.")
    P <- fit_missing_transitions(pairs, paths$states)
  } else {
    paths <- encode_transition_histories(paths, order)
    nobs <- length(paths$from)
    if (is.null(constraints)) {
      if (nobs == 0L) {
        stop("At least one within-path transition is required to fit a chain.",
             call. = FALSE)
      }
      P <- fit_unconstrained_transitions(count_transitions(paths), order)
    } else {
      data <- transition_constraint_spec(paths, states, order, constraints)
      estimated <- fit_constrained_transitions(count_transitions(paths), data)
      P <- estimated$P
    }
  }
  labels <- rownames(P)
  s <- length(labels)

  if (supplied_init) {
    a <- align_initial_prob(init, labels, arg = "init")
  } else if (init == "uniform") {
    a <- setNames(rep(1 / s, s), labels)
  } else if (init == "realized") {
    starts <- if (incomplete) pairs$initial else paths$ids[paths$first]
    if (!is.null(constraints) && order > 1L) {
      starts <- match(paths$states, labels)[starts]
    }
    a <- setNames(tabulate(starts, nbins = s) / length(starts), labels)
  } else {
    a <- stat(StochMat(P))
    if (is.list(a)) {
      stop("A unique stationary distribution is required for 'init = \"stationary\"'.",
           call. = FALSE)
    }
    a <- setNames(as.numeric(a), labels)
  }

  model <- MarkovChain(a = a, P = P, order = order)
  if (!is.null(ordered_levels)) {
    if (direction == "descending") ordered_levels <- rev(ordered_levels)
    model <- set_chain_ranking(model, ordered_levels, direction)
  }
  if (!is.null(constraints)) model <- set_constraint_df(model, estimated$df)
  if (incomplete) attr(model$P, "missing_fit") <- TRUE
  new_fitted_markov_chain(model, x, nobs)
}

#' Normalize transition counts, handling origin rows with no departures.
#' @noRd
fit_unconstrained_transitions <- function(P, order) {
  labels <- rownames(P)
  rs <- rowSums(P)

  # Handle states that never appear as an origin (row sum = 0)
  if (any(rs == 0)) {
    zero_states <- labels[rs == 0]
    if (order > 1L) {
      stop("No observed departures from histories: ",
           paste(sQuote(zero_states), collapse = ", "), ".", call. = FALSE)
    }
    warning(
      "Treating states with no observed departures in `x` as absorbing states: ",
      paste(zero_states, collapse = ", "), call. = FALSE
    )
    for (i in which(rs == 0)) {
      P[i, i] <- 1
    }
    rs <- rowSums(P)
  }

  sweep(P, 1, rs, "/")
}

#' Count Observed Transitions
#'
#' @inheritParams fit
#' @details Counts adjacent states or overlapping histories within each
#'   path. A path of length `order` contributes zero transitions. Observations
#'   must be complete and consecutive.
#' @return A square integer matrix with origins in rows and destinations in
#'   columns. Row sums are observed departure counts, with zero rows for
#'   states or histories with no observed departures.
#' @inherit fit references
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

#' Encode observed paths as states or overlapping histories for transition counting.
#' @srrstats {TS1.3} transition_paths() starts from observed_paths(), the
#'   common path validator and encoder used by fitting, counting and occupancy
#'   comparisons.
#' @noRd
transition_paths <- function(x, states, order) {
  encode_transition_histories(observed_paths(x, states), order)
}

#' Encode validated paths as overlapping histories at the requested order.
#' @noRd
encode_transition_histories <- function(paths, order) {
  if (order == 1L) return(paths)

  validate_history_widths(paths$widths, order)
  validate_history_labels(paths$states)

  widths <- paths$widths - order + 1L
  first_positions <- rep.int(paths$first - 1L, widths) + sequence(widths)
  histories <- history_labels_at(paths$states[paths$ids], first_positions, order)
  steps <- if (!is.null(paths$steps)) {
    lapply(paths$steps, function(step) step[seq_along(step) >= order])
  }
  times <- if (!is.null(paths$times)) {
    lapply(paths$times, function(index) {
      if (!is.null(index)) index$time <- index$time[seq_along(index$time) >= order]
      index
    })
  }
  encoded <- index_trajectories(histories, widths, steps, times)
  encoded$states <- unique(histories)
  encoded$ids <- match(histories, encoded$states)
  encoded
}

#' Require enough observations to form the first history of each path.
#' @noRd
validate_history_widths <- function(widths, order) {
  short <- which(widths < order)
  if (length(short)) {
    stop(sprintf("Paths must have at least %d observations. Too short: %s.",
                 order, paste(short, collapse = ", ")), call. = FALSE)
  }
}

#' Join state labels into histories at the requested starting positions.
#' @noRd
history_labels_at <- function(labels, starts, order) {
  components <- lapply(seq_len(order) - 1L, function(offset) {
    labels[starts + offset]
  })
  do.call(paste, c(components, list(sep = "-")))
}

#' Reject original state labels containing the history delimiter.
#' @noRd
validate_history_labels <- function(states) {
  reserved <- grepl("-", states, fixed = TRUE)
  if (any(reserved)) {
    stop("Original state labels cannot contain '-' for higher-order chains: ",
         paste(sQuote(states[reserved]), collapse = ", "), ".",
         call. = FALSE)
  }
}

#' Tabulate origin and destination indices within encoded paths.
#' @srrstats {G2.4d} Transition counting uses factor() with explicit levels so
#'   zero-count states retain rows and columns.
#' @noRd
count_transitions <- function(paths) {
  ids <- factor(paths$ids, levels = seq_along(paths$states),
                labels = paths$states)
  unclass(table(ids[paths$from], ids[paths$to], dnn = NULL))
}

#' Validate trajectories and encode states in the requested alphabet order.
#' @noRd
observed_paths <- function(x, states = NULL, allow_missing = FALSE) {
  if (is_path_panel(x)) x <- as.list(x)
  paths <- if (is_indexed_path(x)) {
    list_trajectory_data(list(x), !allow_missing, allow_missing)
  } else if (is.list(x) && is.null(dim(x))) {
    list_trajectory_data(x, !allow_missing, allow_missing)
  } else {
    trajectory_data(validate_trajectories(x, allow_missing), !allow_missing)
  }
  observed <- unique(paths$values)
  observed <- observed[!is.na(observed)]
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
  states <- normalize_state_values(states, "states")
  validate_finite_states(states, "states")
  if (!is.atomic(states) || !is.null(dim(states)) || !length(states) ||
      anyNA(states) || anyDuplicated(states)) {
    stop("`states` must contain distinct, non-missing state values.",
         call. = FALSE)
  }
  labels <- trajectory_labels(states)
  if (anyNA(labels) || any(!nzchar(labels)) || anyDuplicated(labels)) {
    stop("`states` must have distinct, nonempty labels.", call. = FALSE)
  }
  state_index <- match_trajectory_states(observed, states, labels, observed_labels)
  if (anyNA(state_index)) {
    stop("`states` must include every observed state.", call. = FALSE)
  }
  paths$states <- labels
  paths$ids <- state_index[indices]
  paths
}

#' Match observed values to model states without losing numeric precision.
#' @noRd
match_trajectory_states <- function(values, states, labels, value_labels) {
  if (is.numeric(values) && is.numeric(states)) return(match(values, states))

  matched <- match(value_labels, labels)
  if (is.numeric(values) && !is.complex(values) && is.character(states)) {
    precise <- match(sprintf("%.17g", values), labels)
    matched[!is.na(precise)] <- precise[!is.na(precise)]
  }
  matched
}

#' Create distinct character labels for distinct numeric states when extra precision is needed.
#' @srrstats {G2.4c} trajectory_labels() uses as.character() and raises
#'   formatting precision if numeric labels collide.
#' @srrstats {G2.4e} Conversion uses factor labels through as.character();
#'   list_trajectory_data() restores shared ordered levels where appropriate.
#' @noRd
trajectory_labels <- function(values) {
  labels <- as.character(values)
  if (is.numeric(values) && !is.complex(values) && anyDuplicated(labels)) {
    labels <- sprintf("%.17g", values)
  }
  labels
}

#' Flatten compatible trajectories while retaining their boundaries.
#' @srrstats {TS1.4} Integer steps, original ts observation times and frequency
#'   are retained. Encoded histories keep the index of their endpoints.
#' @noRd
list_trajectory_data <- function(x, check_gaps = TRUE, allow_missing = FALSE,
                                 report = TRUE) {
  valid <- vapply(x, function(row) {
    (is.atomic(row) && is.null(dim(row)) && length(row) > 0L) || is_indexed_path(row)
  }, logical(1))
  if (!length(x) || !all(valid)) {
    stop("`x` must be a nonempty list of nonempty atomic vectors.",
         call. = FALSE)
  }
  rows <- lapply(x, coerce_trajectory)
  steps <- if (check_gaps) lapply(rows, consecutive_path_steps)
  else lapply(rows, function(row) {
    validate_path_index(row)
    row$step
  })
  times <- lapply(rows, function(row) {
    if (is.null(row$time)) NULL else list(time = row$time, frequency = row$frequency)
  })
  if (all(vapply(times, is.null, logical(1)))) times <- NULL
  x <- lapply(rows, function(row) row$states)
  x <- lapply(x, normalize_state_values, argument = "x")
  for (path in x) validate_finite_states(path, "x")
  if (!allow_missing && any(vapply(x, anyNA, logical(1)))) missing_trajectory_values()
  modes <- vapply(x, trajectory_state_type, character(1))
  if (allow_missing) {
    # A bare NA or all-NA logical vector has no observed state type.
    unspecified <- modes == "logical" & vapply(x, function(row) all(is.na(row)), logical(1))
    specified <- which(!unspecified)
    if (length(specified)) modes[unspecified] <- modes[specified[1L]]
  }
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
  if (ordered_paths) {
    values <- ordered(values, levels(x[[1L]]))
  } else if (report && any(vapply(x, is.factor, logical(1)))) {
    message("Pooled factor states as character labels. Factor levels and ordering were dropped. ",
            "An inferred state alphabet follows first appearance.")
  }
  index_trajectories(values, lengths(x), unname(steps), unname(times))
}

#' Identify compatible storage types for pooling state labels.
#' @noRd
trajectory_state_type <- function(states) {
  if (is.factor(states)) return("character")
  if (is.numeric(states) && !is.complex(states)) return("numeric")
  typeof(states)
}
