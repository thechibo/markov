#' Forecast State Occupancy
#'
#' @inheritParams hitting
#' @param time A nonempty vector of nonnegative integer steps less than
#'   `.Machine$integer.max`. Step zero returns the initial distribution.
#' @param initial A single state name or a numeric probability vector.
#'   Named probabilities are matched to state names. An unnamed vector
#'   follows transition matrix order. By default, use the initial
#'   distribution of a `MarkovChain` or uniform probabilities for a
#'   `StochMat`.
#' @details For initial row vector \eqn{a}, the distribution at time
#'   \eqn{t} is \eqn{a P^t}. Successive distributions are propagated
#'   in time order, using repeated squaring across gaps.
#' @return A numeric matrix with one row per requested time, in input
#'   order including duplicates, and one column per state.
#' @inherit hitting references
#' @seealso [visits_mean()], [stat()], [plot_fit()]
#' @examples
#' P <- StochMat(matrix(c(0.75, 0.25, 0.5, 0.5), 2, byrow = TRUE))
#' state_prob(P, time = 0:5, initial = "1")
#' @export
state_prob <- function(x, time, initial = NULL) {
  has_initial <- inherits(x, "MarkovChain")
  if (has_initial) x <- validate_MarkovChain(x)
  P <- if (has_initial) x$P else mc_matrix(x)
  validate_rel_time(time)
  states <- rownames(P)
  if (is.null(initial)) {
    initial <- if (has_initial) x$a else rep(1 / length(states), length(states))
  }
  if (is.character(initial) && length(initial) == 1L && is.null(dim(initial))) {
    origin <- select_mc_states(initial, states, "initial")
    initial <- as.numeric(states == origin)
  }
  if (!is.numeric(initial) || !is.null(dim(initial)) ||
      length(initial) != length(states)) {
    stop("`initial` must be a state name or one probability per state.",
         call. = FALSE)
  }
  if (!is.null(names(initial))) {
    select_mc_states(names(initial), states, "initial")
    initial <- initial[states]
  }
  current <- as.numeric(StochVec(initial))
  steps <- sort(unique(time))
  gaps <- diff(c(0, steps))
  powers <- matrix_squares(P, max(gaps), stochastic = TRUE)
  result <- matrix(0, length(steps), length(states),
                   dimnames = list(as.character(steps), states))
  for (index in seq_along(steps)) {
    current <- apply_matrix_power(powers, gaps[index], current, row = TRUE)
    current <- as.numeric(current) / sum(current)
    result[index, ] <- current
  }
  result[match(time, steps), , drop = FALSE]
}
