#' Forecast State Occupancy
#'
#' @inheritParams hitting
#' @param time A nonempty vector of nonnegative integer steps less than
#'   `.Machine$integer.max`. Step zero is the starting state or the last
#'   observation of the starting history. Step one is the next observation.
#' @param initial A single state name for a first-order chain, a single
#'   history name for a higher-order chain, or a numeric probability vector
#'   over all states or histories, respectively. State and history names are
#'   case-sensitive. Named probabilities are matched to labels, and unnamed
#'   probabilities follow transition matrix
#'   order. The default uses the initial distribution of a `MarkovChain`
#'   or uniform probabilities over the rows of a `StochMat`.
#' @param type Output columns. Use `"state"` (default) for original states
#'   or `"history"` for transition matrix histories. The two outputs coincide
#'   for first-order chains.
#' @details For initial row vector \eqn{a}, the distribution at time
#'   \eqn{t} is \eqn{a P^t}. Successive distributions are propagated
#'   in time order, using repeated squaring across gaps.
#'
#'   For a higher-order chain, this calculation gives a probability for
#'   each history. The original-state probability sums the probabilities
#'   of all histories ending in that state. This also applies at step zero.
#'   Use [predict.MarkovChain()] to forecast directly from an observed path.
#'   To supply a history name, join the last \eqn{k} observations from
#'   oldest to most recent with `"-"`, where \eqn{k} is the model order.
#'
#'   A `StochMat` carrying the order metadata of a higher-order chain
#'   follows the same rules. A standalone matrix without order metadata
#'   treats each row label as a state. Use `type = "history"` to recover
#'   the transition matrix columns returned by earlier versions for
#'   higher-order chains.
#' @return A numeric matrix with one row per requested time, in input
#'   order including duplicates. Columns follow [get_state_names()] for
#'   original states and [get_histories()] for histories.
#' @references
#' Norris, J. R. (1997). \emph{Markov Chains}. Cambridge University Press,
#' Section 1.1 (Chapman--Kolmogorov equations).
#' \doi{10.1017/CBO9780511810633}.
#' @srrstats {G2.3} state_prob() validates the choice of original-state or
#'   history columns before forecasting.
#' @srrstats {G2.3a} state_prob() uses match.arg() for the supported output
#'   types.
#' @srrstats {G2.4} Forecast preprocessing converts matched state indicators
#'   and normalized starting probabilities to numeric vectors.
#' @srrstats {G2.4b} occupancy_initial() converts validated starting
#'   probabilities with as.numeric().
#' @seealso [ci_state_prob()], [visits_mean()], [stat()], [sim()], [plot_fit()]
#' @examples
#' P <- StochMat(matrix(c(0.75, 0.25, 0.5, 0.5), 2, byrow = TRUE))
#' state_prob(P, time = 0:5, initial = "1")
#'
#' histories <- c("a-a", "a-b", "b-a", "b-b")
#' P2 <- matrix(c(0.7, 0.3, 0, 0,
#'                0, 0, 0.6, 0.4,
#'                0.2, 0.8, 0, 0,
#'                0, 0, 0.3, 0.7),
#'              nrow = 4, byrow = TRUE, dimnames = list(histories, histories))
#' chain <- MarkovChain(setNames(c(1, 0, 0, 0), histories), P2, order = 2)
#' path <- c("b", "a", "a", "b")
#' recent <- paste(tail(path, 2), collapse = "-")
#' state_prob(chain, time = 0:3, initial = recent)
#' state_prob(chain, time = 0:3, initial = recent, type = "history")
#' @export
state_prob <- function(x, time, initial = NULL, type = c("state", "history")) {
  type <- match.arg(type)
  has_initial <- inherits(x, "MarkovChain")
  if (has_initial) x <- validate_MarkovChain(x)
  P <- if (has_initial) x$P else mc_matrix(x)
  validate_rel_time(time)
  if (is.null(initial) && has_initial) initial <- x$a
  current <- occupancy_initial(P, initial)
  forecast <- occupancy_forecaster(P, time, type)
  forecast(current)
}

#' Resolve a starting state or distribution in transition matrix order.
#' @noRd
occupancy_initial <- function(P, initial) {
  histories <- get_histories(P)
  order <- attr(P, "order", exact = TRUE)
  higher_order <- !is.null(order) && order > 1L
  if (is.null(initial)) {
    initial <- rep(1 / length(histories), length(histories))
  }
  if (has_temporal_state_class(initial)) initial <- normalize_state_values(initial, "initial")
  if (is.character(initial) && length(initial) == 1L && is.null(dim(initial))) {
    if (higher_order && !initial %in% histories) {
      stop("`initial` must be a valid history name for a higher-order chain.",
           call. = FALSE)
    }
    origin <- select_mc_states(initial, histories, "initial")
    initial <- as.numeric(histories == origin)
  }
  if (!is_probability_numeric(initial) || !is.null(dim(initial)) ||
      length(initial) != length(histories)) {
    if (higher_order) {
      stop("`initial` must be a history name or one probability per history.",
           call. = FALSE)
    }
    stop("`initial` must be a state name or one probability per state.",
         call. = FALSE)
  }
  if (!higher_order && !is.null(names(initial))) {
    select_mc_states(names(initial), histories, "initial")
  }
  as.numeric(sim_start_prob(initial, histories))
}

#' Predict Future States from Observed Paths
#'
#' Forecast state probabilities conditional on the end of one or more paths.
#'
#' @param object A valid [MarkovChain()] object, for example from [fit()].
#' @param newdata An indexed [path()], a univariate [stats::ts()] series,
#'   an aligned [paths()] collection, a vector or factor of observed states
#'   in time order, or a nonempty list of such paths. Indexed steps must be
#'   consecutive. Each path must have at least as many
#'   observations as the model's order. Only the final observations forming
#'   the starting history are used. They must be nonmissing, finite states in the
#'   model and together must form a history present in the model.
#'   Other single-trajectory classes can supply an [as.path()] method.
#' @param time A nonempty vector of nonnegative integer horizons less than
#'   `.Machine$integer.max`. The default, step one, forecasts the next
#'   observation. Step zero returns the last observed state with probability one.
#' @param ... Unused.
#' @param n Optional number of observed transitions for a pointwise confidence
#'   interval, as in [ci_state_prob()].
#' @param level Confidence level used when `n` is supplied.
#' @inheritParams ci_p
#' @section Custom covariance:
#' When `n` is supplied, use the same `vcov` convention as [ci_state_prob()].
#' A function is called as `vcov(object, time, initial, "state")`, with a
#' named starting probability vector. For multiple paths, a function is
#' evaluated for each distinct starting history. A supplied vector or matrix
#' is reused for every path.
#' @details The last \eqn{k} observations of each path, where \eqn{k} is the
#'   model order, determine the starting history for [state_prob()]. The
#'   forecast uses this history as its initial condition. For higher orders,
#'   it sums the probabilities of all histories that end in each state.
#' @return For a vector or factor, a numeric matrix with one row per requested
#'   horizon, in input order including duplicates, and columns in
#'   [get_state_names()] order. For a list of paths, a list of such matrices
#'   in path order, with the input list's names if present.
#'   When `n` is supplied, each forecast is a data frame as returned by
#'   [ci_state_prob()].
#' @references
#' Norris, J. R. (1997). \emph{Markov Chains}. Cambridge University Press,
#' Section 1.1 (Chapman--Kolmogorov equations).
#' \doi{10.1017/CBO9780511810633}.
#'
#' Gavrilopoulos, G., Trevezas, S., and Votsi, I. (2026).
#' \emph{Matrix asymptotic calculus for plug-in maximum likelihood estimators in finite Markov chains}.
#' arXiv preprint arXiv:2607.17161v2. \url{https://arxiv.org/abs/2607.17161v2}.
#' See Proposition 5 for the optional confidence intervals.
#' @srrstats {TS4.2} Prediction help gives the return class, shape and ordering
#'   for probabilities and confidence intervals.
#' @srrstats {TS4.7} predict() separates forecast values from the observations
#'   used to initialize the chain.
#' @srrstats {TS4.7a} Forecasts return state probabilities and optional
#'   intervals, including horizon zero only when requested.
#' @seealso [fit()], [state_prob()], [ci_state_prob()], [logLik.MarkovChain()]
#' @examples
#' path <- rep(c("a", "a", "b", "b"), 4)
#' model <- fit(c(path, "a", "a"), order = 2L)
#' predict(model, newdata = c("b", "a", "a", "b"), time = 0:3)
#' predict(model, newdata = list(first = c("a", "b"), second = c("b", "b")))
#' @importFrom stats predict
#' @export
predict.MarkovChain <- function(object, newdata, time = 1L, ..., n = NULL,
                                level = 0.95, vcov = NULL) {
  object <- validate_MarkovChain(object)
  validate_rel_time(time)
  if (!is.null(n)) validate_ci_parameters(n, level)
  if (is.null(n) && !is.null(vcov)) {
    stop("Supply `n` to use `vcov` in prediction intervals.", call. = FALSE)
  }
  if (inherits(newdata, "markov_paths")) newdata <- as.list(newdata)
  single <- is_indexed_path(newdata) || !is.list(newdata)
  paths <- if (single) list(newdata) else newdata
  if (!length(paths) || (!is_indexed_path(newdata) && !is.null(dim(newdata)))) {
    stop("`newdata` must be a path vector or a nonempty list of path vectors.",
         call. = FALSE)
  }

  order <- attr(object, "order", exact = TRUE)
  states <- get_state_names(object)
  histories <- get_histories(object)
  starts <- vapply(seq_along(paths), function(index) {
    trajectory <- paths[[index]]
    indexed <- is_indexed_path(trajectory)
    if (!indexed && (!is.atomic(trajectory) || !is.null(dim(trajectory)))) {
      stop(sprintf("Path %d in `newdata` must be an atomic vector.", index),
           call. = FALSE)
    }
    if (indexed || length(trajectory)) {
      trajectory <- coerce_trajectory(trajectory)
      consecutive_path_steps(trajectory)
      trajectory <- trajectory$states
    }
    if (length(trajectory) < order) {
      stop(sprintf("Path %d in `newdata` must have at least %d observations.",
                   index, order), call. = FALSE)
    }
    recent <- trajectory[seq.int(length(trajectory) - order + 1L, length(trajectory))]
    recent <- normalize_state_values(recent, "newdata")
    validate_finite_states(recent, "newdata")
    labels <- as.character(recent)
    if (anyNA(recent) || anyNA(labels) || any(!nzchar(labels))) {
      stop(sprintf("Path %d must end with %d nonmissing, nonempty observations.",
                   index, order), call. = FALSE)
    }
    ids <- match_trajectory_states(recent, states, states, labels)
    if (anyNA(ids)) {
      unknown <- paste(sQuote(unique(labels[is.na(ids)])), collapse = ", ")
      stop(sprintf("Unknown state in the starting history for path %d: %s.",
                   index, unknown),
           call. = FALSE)
    }
    history <- history_labels_at(states[ids], 1L, order)
    start <- match(history, histories)
    if (is.na(start)) {
      stop(sprintf("History %s at the end of path %d is absent from the model.",
                   sQuote(history), index), call. = FALSE)
    }
    start
  }, integer(1))

  forecast <- if (is.null(n)) {
    occupancy_forecaster(object$P, time, type = "state")
  } else {
    occupancy_interval_forecaster(object$P, time, "state", n, level, vcov, object)
  }
  origins <- unique(starts)
  probabilities <- lapply(origins, function(origin) {
    forecast(seq_along(histories) == origin)
  })
  if (single) return(probabilities[[1L]])
  setNames(probabilities[match(starts, origins)], names(paths))
}

#' Resolve output labels and the grouping of histories by their final state.
#' @noRd
occupancy_layout <- function(P, type) {
  histories <- get_histories(P)
  order <- attr(P, "order", exact = TRUE)
  labels <- histories
  group <- NULL
  if (!is.null(order) && order > 1L && type == "state") {
    labels <- get_state_names(P)
    group <- history_end_groups(P, labels, order)
  }
  list(labels = labels, group = group)
}

#' Prepare a reusable probability calculation for one or more starting distributions.
#' @noRd
occupancy_forecaster <- function(P, time, type,
                                powers = matrix_squares(P, max(gaps), stochastic = TRUE)) {
  layout <- occupancy_layout(P, type)
  labels <- layout$labels
  group <- layout$group
  columns <- if (!is.null(group)) sort(unique(group))
  steps <- sort(unique(time))
  gaps <- diff(c(0, steps))
  force(powers)
  rows <- match(time, steps)
  function(current) {
    result <- matrix(0, length(steps), length(labels),
                     dimnames = list(as.character(steps), labels))
    for (index in seq_along(steps)) {
      current <- apply_matrix_power(powers, gaps[index], current, row = TRUE)
      current <- as.numeric(current) / sum(current)
      if (is.null(group)) {
        result[index, ] <- current
      } else {
        result[index, columns] <- rowsum(current, group)[, 1L]
      }
    }
    result[rows, , drop = FALSE]
  }
}

#' Map histories to the original states at their endpoints.
#' @noRd
history_end_groups <- function(P, states, order) {
  endpoints <- vapply(chain_state_components(P), function(history) history[[order]],
                      character(1))
  match(endpoints, states)
}

#' Confidence Intervals for State Occupancy Forecasts
#'
#' Compute pointwise normal-approximation confidence intervals for forecast
#' state or history probabilities with a fixed initial distribution.
#'
#' @inheritParams state_prob
#' @inheritParams ci_p
#' @param x A [MarkovChain()] or [StochMat()]. For the package variance at
#'   positive horizons, the
#'   transition matrix must come from an unrestricted fit of an irreducible
#'   finite-state chain to a long trajectory.
#' @param initial A starting state or history name, or a probability vector,
#'   as in [state_prob()]. The default uses the initial distribution stored
#'   in a [MarkovChain()] or the uniform distribution for a [StochMat()].
#'   The calculation treats this distribution as fixed.
#' @details For a fixed initial row vector \eqn{a} and a destination
#'   indicator vector \eqn{w}, the estimated probability at horizon \eqn{t}
#'   is \eqn{a\widehat P^t w}. The variance follows from the differential of
#'   the matrix power and the one-step covariance in [vcov_p()]. This is the
#'   scalar Markov-curve construction of Gavrilopoulos, Trevezas, and Votsi
#'   (2026, Proposition 5). For higher-order forecasts on original states,
#'   the indicator includes every history ending in that state, so the
#'   calculation incorporates covariance between their probabilities.
#'
#'   The implementation differentiates the products used in repeated
#'   squaring and contracts the resulting gradient with the row-wise
#'   covariance blocks. At horizon zero the package variance is zero.
#'   The standard errors describe uncertainty in the estimated probabilities
#'   from estimating the transition matrix. They depend on the starting
#'   state or distribution, the transition matrix, and the number of
#'   observed transitions. They can widen over the first few steps and
#'   need not increase monotonically. If the chain is also aperiodic,
#'   forecast probabilities and their standard errors approach the
#'   corresponding stationary quantities.
#' @inheritSection ci_p Pointwise coverage
#' @section Custom covariance:
#' A function is called as `vcov(x, time, initial, type)`, with a named
#' starting probability vector and all requested horizons in their original
#' order. Supply variances or covariance entries in horizon order, then
#' in state or history order within each horizon.
#' @return A data frame with `time`, `state`, `estimate`, `std.error`,
#'   `lower`, and `upper`. Horizons follow the input order, including
#'   duplicates, and keep the integer or double type of `time`. States or
#'   histories follow the column order of [state_prob()].
#' @inherit vcov_avail references
#' @srrstats {TS3.2} The interval help explains the drivers of forecast
#'   standard errors and how they can change with horizon.
#' @srrstats {TS3.3} The forecast interval example filters horizons using a
#'   standard-error threshold.
#' @srrstats {TS3.3a} The example retains horizons where every state's standard
#'   error is within the chosen threshold.
#' @srrstats {TS4.3} Interval rows label the horizon in observation steps and
#'   the state or history.
#' @srrstats {TS4.6} Forecasts can return point estimates, standard errors and
#'   pointwise intervals.
#' @srrstats {TS4.6b} For each state and horizon the interval output includes
#'   an estimated probability and its standard error.
#' @seealso [state_prob()], [predict.MarkovChain()], [ci_stat()], [ci_pk()]
#' @examples
#' P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE))
#' ci_state_prob(P, time = 0:3, n = 1000, level = 0.9, initial = "1")
#'
#' path <- rep(c("a", "a", "b", "b", "a", "b"), 4L)
#' higher_order <- fit(path, order = 2L)
#' ci_state_prob(higher_order, time = 1:2, n = length(path) - 2L,
#'               type = "history")
#'
#' # Retain horizons where every state's standard error is at most 0.025.
#' forecast <- ci_state_prob(P, time = 1:5, n = 500, initial = "1")
#' max_se <- tapply(forecast$std.error, forecast$time, max)
#' keep <- names(max_se)[max_se <= 0.025]
#' forecast[forecast$time %in% keep, ]
#' @export
ci_state_prob <- function(x, time, n, level = 0.95, initial = NULL,
                          type = c("state", "history"), vcov = NULL) {
  type <- match.arg(type)
  validate_ci_parameters(n, level)
  validate_rel_time(time)
  has_initial <- inherits(x, "MarkovChain")
  if (has_initial) x <- validate_MarkovChain(x)
  P <- if (has_initial) x$P else mc_matrix(x)
  if (is.null(initial) && has_initial) initial <- x$a
  current <- occupancy_initial(P, initial)
  forecast <- occupancy_interval_forecaster(P, time, type, n, level, vcov, x)
  forecast(current)
}

#' Prepare pointwise forecast intervals with shared horizons and covariance weights.
#' @noRd
occupancy_interval_forecaster <- function(P, time, type, n, level, vcov, x) {
  steps <- sort(unique(time))
  powers <- matrix_squares(P, max(time), stochastic = TRUE)
  forecast <- occupancy_forecaster(P, steps, type, powers)
  layout <- occupancy_layout(P, type)
  group <- if (is.null(layout$group)) seq_len(nrow(P)) else layout$group
  if (is.null(vcov)) variance_at <- occupancy_variance_forecaster(P, max(time), group, powers)

  function(initial) {
    estimate <- forecast(initial)
    select <- match(time, steps)
    point <- as.vector(t(estimate[select, , drop = FALSE]))
    variance <- ci_variances(vcov, length(point), {
      by_step <- matrix(0, nrow(estimate), ncol(estimate))
      for (i in which(steps > 0L)) {
        by_step[i, ] <- variance_at(steps[i], initial, estimate[i, ])
      }
      as.vector(t(by_step[select, , drop = FALSE]))
    }, x, time, setNames(as.numeric(initial), get_histories(P)), type)
    data.frame(time = rep(time, each = ncol(estimate)),
               state = rep(layout$labels, times = length(time)),
               norm_ci(point, variance, n, level))
  }
}

#' Prepare the shared transition covariance calculation for positive horizons.
#' @noRd
occupancy_variance_forecaster <- function(P, horizon, group,
                                         powers = matrix_squares(P, horizon, stochastic = TRUE)) {
  if (horizon == 0L) return(NULL)
  weight <- sqrt(P) / sqrt(stationary_for_covariance(P))
  anchor <- cbind(seq_len(nrow(P)), max.col(P, ties.method = "first"))
  force(group)
  force(powers)
  function(time, initial, estimate) {
    occupancy_variances(P, time, initial, powers, group, weight, anchor, estimate)
  }
}

#' Propagate row-wise transition uncertainty into forecast probabilities.
#' @noRd
occupancy_variances <- function(P, time, initial, powers, group, weight, anchor, estimate) {
  # Store the row vector immediately before each selected binary power.
  bits <- as.logical(intToBits(as.integer(time)))
  last <- max(which(bits))
  left <- vector("list", last)
  current <- initial
  for (j in which(bits)) {
    left[[j]] <- current
    if (j < last) current <- as.numeric(current %*% powers[[j]])
  }
  variance <- numeric(length(estimate))
  # Under the row-wise covariance, unreachable and certain outputs are fixed.
  if (sum(estimate > 0) <= 1L) return(variance)
  for (destination in which(estimate > 0)) {
    right <- as.numeric(group == destination)
    gradient <- tcrossprod(left[[last]], right)
    if (last > 1L) right <- as.numeric(powers[[last]] %*% (right - right[1L]))
    for (j in rev(seq_len(last - 1L))) {
      # The adjoint of the squaring differential E B + B E at B.
      gradient <- gradient - gradient[anchor]
      power <- powers[[j]]
      gradient <- crossprod(power, gradient) + tcrossprod(gradient, power)
      if (bits[j]) {
        right <- right - right[1L]
        gradient <- gradient + tcrossprod(left[[j]], right)
        if (j > 1L) right <- as.numeric(power %*% right)
      }
    }
    gradient <- gradient - gradient[anchor]
    centered <- gradient - rowSums(gradient * P)
    variance[destination] <- sum((centered * weight)^2)
  }
  variance
}
