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
#'   For forecasts conditional on an observed path, join the last
#'   \eqn{k} observations from oldest to most recent with `"-"`, where
#'   \eqn{k} is the model order.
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
#' @seealso [visits_mean()], [stat()], [sim()], [plot_fit()]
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
  histories <- get_histories(P)
  order <- attr(P, "order", exact = TRUE)
  higher_order <- !is.null(order) && order > 1L
  if (is.null(initial)) {
    initial <- if (has_initial) x$a else rep(1 / length(histories), length(histories))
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
  current <- as.numeric(sim_start_prob(initial, histories))

  labels <- histories
  group <- NULL
  if (higher_order && type == "state") {
    labels <- get_state_names(P)
    group <- history_end_groups(P, labels, order)
    columns <- sort(unique(group))
  }

  steps <- sort(unique(time))
  gaps <- diff(c(0, steps))
  powers <- matrix_squares(P, max(gaps), stochastic = TRUE)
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
  result[match(time, steps), , drop = FALSE]
}

history_end_groups <- function(P, states, order) {
  endpoints <- vapply(chain_state_components(P), function(history) history[[order]],
                      character(1))
  match(endpoints, states)
}
