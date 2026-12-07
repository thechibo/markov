#' Forecast State Occupancy
#'
#' @inheritParams hitting
#' @param time A nonempty vector of nonnegative integer steps less than
#'   `.Machine$integer.max`. Step zero is the starting state or the last
#'   observation of the starting history. Step one is the next observation.
#' @param initial A single state name for a first-order chain, a single
#'   history name for a higher-order chain, or a numeric probability vector
#'   over all states or histories, respectively. Named probabilities are
#'   matched to labels, and unnamed probabilities follow transition matrix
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
#' @inherit hitting references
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
  if (is.character(initial) && length(initial) == 1L && is.null(dim(initial))) {
    if (higher_order && !initial %in% histories) {
      stop("`initial` must be a valid history name for a higher-order chain.",
           call. = FALSE)
    }
    origin <- select_mc_states(initial, histories, "initial")
    initial <- as.numeric(histories == origin)
  }
  if (!is.numeric(initial) || is.complex(initial) || !is.null(dim(initial)) ||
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
#' @param newdata A vector or factor of observed states in time order, or a
#'   nonempty list of such paths. Each path must have at least as many
#'   observations as the model's order. Only the final observations forming
#'   the starting history are used. They must be nonmissing states in the
#'   model and together must form a history present in the model.
#' @param time A nonempty vector of nonnegative integer horizons less than
#'   `.Machine$integer.max`. The default, step one, forecasts the next
#'   observation. Step zero returns the last observed state with probability one.
#' @param ... Unused.
#' @param n Optional number of observed transitions for a pointwise confidence
#'   interval, as in [ci_state_prob()].
#' @param level Confidence level used when `n` is supplied.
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
#' @seealso [fit()], [state_prob()], [ci_state_prob()], [logLik.MarkovChain()]
#' @examples
#' path <- rep(c("a", "a", "b", "b"), 4)
#' model <- fit(c(path, "a", "a"), order = 2L)
#' predict(model, newdata = c("b", "a", "a", "b"), time = 0:3)
#' predict(model, newdata = list(first = c("a", "b"), second = c("b", "b")))
#' @importFrom stats predict
#' @export
predict.MarkovChain <- function(object, newdata, time = 1L, ..., n = NULL, level = 0.95) {
  object <- validate_MarkovChain(object)
  validate_rel_time(time)
  if (!is.null(n)) validate_ci_parameters(n, level)
  single <- !is.list(newdata)
  paths <- if (single) list(newdata) else newdata
  if (!length(paths) || !is.null(dim(newdata))) {
    stop("`newdata` must be a path vector or a nonempty list of path vectors.",
         call. = FALSE)
  }

  order <- attr(object, "order", exact = TRUE)
  states <- get_state_names(object)
  histories <- get_histories(object)
  starts <- vapply(seq_along(paths), function(index) {
    path <- paths[[index]]
    if (!is.atomic(path) || !is.null(dim(path))) {
      stop(sprintf("Path %d in `newdata` must be an atomic vector.", index),
           call. = FALSE)
    }
    if (length(path) < order) {
      stop(sprintf("Path %d in `newdata` must have at least %d observations.",
                   index, order), call. = FALSE)
    }
    recent <- path[seq.int(length(path) - order + 1L, length(path))]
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
    occupancy_interval_forecaster(object$P, time, "state", n, level)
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
#' @param x A [MarkovChain()] or [StochMat()]. For positive horizons, the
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
#'   covariance blocks. At horizon zero the variance is zero.
#' @inheritSection ci_p Pointwise coverage
#' @return A data frame with `time`, `state`, `estimate`, `std.error`,
#'   `lower`, and `upper`. Horizons follow the input order, including
#'   duplicates. States or histories follow the column order of [state_prob()].
#' @inherit vcov_avail references
#' @seealso [state_prob()], [predict.MarkovChain()], [ci_stat()], [ci_pk()]
#' @examples
#' P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE))
#' ci_state_prob(P, time = 0:3, n = 1000, initial = "1")
#' @export
ci_state_prob <- function(x, time, n, level = 0.95, initial = NULL,
                          type = c("state", "history")) {
  type <- match.arg(type)
  validate_ci_parameters(n, level)
  validate_rel_time(time)
  has_initial <- inherits(x, "MarkovChain")
  if (has_initial) x <- validate_MarkovChain(x)
  P <- if (has_initial) x$P else mc_matrix(x)
  if (is.null(initial) && has_initial) initial <- x$a
  current <- occupancy_initial(P, initial)
  forecast <- occupancy_interval_forecaster(P, time, type, n, level)
  forecast(current)
}

#' Prepare pointwise forecast intervals with shared horizons and covariance weights.
#' @noRd
occupancy_interval_forecaster <- function(P, time, type, n, level) {
  steps <- sort(unique(time))
  positive <- which(steps > 0L)
  powers <- matrix_squares(P, max(time), stochastic = TRUE)
  forecast <- occupancy_forecaster(P, steps, type, powers)
  layout <- occupancy_layout(P, type)
  group <- if (is.null(layout$group)) seq_len(nrow(P)) else layout$group
  if (length(positive)) {
    weight <- sqrt(P) / sqrt(stationary_for_covariance(P))
    anchor <- cbind(seq_len(nrow(P)), max.col(P, ties.method = "first"))
  }

  function(initial) {
    estimate <- forecast(initial)
    variance <- matrix(0, nrow(estimate), ncol(estimate))
    for (i in positive) {
      variance[i, ] <- occupancy_variances(P, steps[i], initial, powers, group,
                                            weight, anchor, estimate[i, ])
    }
    select <- match(time, steps)
    data.frame(time = rep(time, each = ncol(estimate)),
               state = rep(layout$labels, times = length(time)),
               norm_ci(as.vector(t(estimate[select, , drop = FALSE])),
                       as.vector(t(variance[select, , drop = FALSE])), n, level))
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
