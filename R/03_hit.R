#' Hitting Probabilities and Times
#'
#' Calculate the probability of reaching a target, the probability of first
#' reaching it at a given step, or the expected time to reach it.
#'
#' @param x A valid [MarkovChain()] or [StochMat()] object.
#' @param from A nonempty character vector of distinct starting state names,
#'   or NULL to include all states.
#' @param to A nonempty character vector of distinct state names defining
#'   one target set. NULL, where supported, evaluates each destination
#'   separately.
#' @param time A nonempty vector of positive integer steps less than
#'   .Machine$integer.max, in the desired output order.
#'
#' @details
#' Hitting probabilities and the first-passage mass function start counting
#' at step one. A chain starting in the target therefore has to visit it
#' again. Mean hitting times count from step zero, so a starting state in
#' the target has mean zero. If a chain can avoid the target forever with
#' positive probability, its mean hitting time is infinite.
#'
#' For a target set with complement B, let Q be the restriction of P to
#' B, and let b be the vector of transition probabilities into the target.
#' The first-passage probability at step t from outside the target is the
#' corresponding entry of \eqn{Q^{t-1}b}. Eventual probabilities and mean
#' times use first-step equations after determining reachability. See
#' Norris (1997, Section 1.3) for the first-step equations.
#'
#' @return
#' With to = NULL, hit_prob() and hit_mean() return numeric matrices with
#' origins in rows and destinations in columns. For a supplied target set,
#' they return named numeric vectors indexed by origin. hit_at() returns a
#' numeric matrix with origins in rows and requested steps in columns.
#' @references
#' Norris, J. R. (1997). \emph{Markov Chains}. Cambridge University Press,
#' Sections 1.3 and 1.4. \doi{10.1017/CBO9780511810633}.
#' @seealso [rec_mean()], [abs_prob()], [ftp()], [mttf()]
#' @examples
#' P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE))
#' hit_prob(P)
#' hit_at(P, time = 1:3, to = "2")
#' hit_mean(P, to = "2")
#' @name hitting
#' @export
hit_prob <- function(x, from = NULL, to = NULL) {
  P <- mc_matrix(x)
  states <- rownames(P)
  from <- select_mc_states(from, states, "from")
  if (!is.null(to)) {
    to <- select_mc_states(to, states, "to")
    return(hit_prob_set(P, to)[from])
  }
  result <- vapply(states, function(target) hit_prob_set(P, target)[from],
                   numeric(length(from)))
  matrix(result, length(from), length(states), dimnames = list(from, states))
}

#' @rdname hitting
#' @export
hit_at <- function(x, time, to, from = NULL) {
  P <- mc_matrix(x)
  validate_ftp_time(time)
  states <- rownames(P)
  to <- select_mc_states(to, states, "to", allow_null = FALSE)
  from <- select_mc_states(from, states, "from")

  outside <- setdiff(states, to)
  Q <- P[outside, outside, drop = FALSE]
  steps <- unique(time)
  result <- matrix(0, length(from), length(steps),
                   dimnames = list(from, as.character(steps)))
  result[, steps == 1] <- rowSums(P[from, to, drop = FALSE])
  if (length(outside) && max(steps) > 1) {
    entry <- rowSums(P[outside, to, drop = FALSE])
    first_step <- P[from, outside, drop = FALSE]
    powers <- matrix_squares(Q, max(steps) - 2)
    for (index in which(steps > 1)) {
      before_entry <- apply_matrix_power(powers, steps[index] - 2, entry)
      result[, index] <- as.numeric(first_step %*% before_entry)
    }
  }
  result[, match(time, steps), drop = FALSE]
}

#' @rdname hitting
#' @export
hit_mean <- function(x, to = NULL, from = NULL) {
  P <- mc_matrix(x)
  states <- rownames(P)
  from <- select_mc_states(from, states, "from")
  if (!is.null(to)) {
    to <- select_mc_states(to, states, "to")
    return(hit_mean_set(P, to)[from])
  }
  result <- vapply(states, function(target) hit_mean_set(P, target)[from],
                   numeric(length(from)))
  matrix(result, length(from), length(states), dimnames = list(from, states))
}

# Find the origins that can reach a target and those that reach it surely.
#' Find states outside the boundary that can or must reach the target.
#' @noRd
hit_origins <- function(P, to, before = character()) {
  outside <- setdiff(rownames(P), c(to, before))
  adjacency <- P[outside, outside, drop = FALSE] > 0
  direct <- rowSums(P[outside, to, drop = FALSE]) > 0
  possible <- graph_reach(t(adjacency), which(direct))
  can_lose <- rowSums(P[outside, before, drop = FALSE]) > 0
  can_miss <- graph_reach(t(adjacency), which(!possible | can_lose))
  list(possible = outside[possible], sure = outside[!can_miss])
}

#' Compute eventual hitting probabilities for a target set.
#' @noRd
hit_prob_set <- function(P, to) {
  probabilities <- hit_prob_boundary(P, to)
  probabilities[to] <- as.numeric(P[to, , drop = FALSE] %*% probabilities)
  probabilities
}

#' Solve hitting probabilities with success and competing boundaries.
#' @noRd
hit_prob_boundary <- function(P, to, before = character()) {
  origins <- hit_origins(P, to, before)
  probabilities <- setNames(numeric(nrow(P)), rownames(P))
  probabilities[c(to, origins$sure)] <- 1
  uncertain <- setdiff(origins$possible, origins$sure)
  if (length(uncertain)) {
    enter <- rowSums(P[uncertain, c(to, origins$sure), drop = FALSE])
    probabilities[uncertain] <- pmin(1, pmax(0,
      solve_exit_validated(P, uncertain, enter)
    ))
  }
  probabilities
}

#' Probability of Reaching One Set Before Another
#'
#' @inheritParams hitting
#' @param to A nonempty character vector of target state names.
#' @param before A nonempty character vector of competing state names,
#'   disjoint from `to`.
#' @details Hitting times include time zero. The result is one when
#'   starting in `to` and zero when starting in `before`. A trajectory
#'   that reaches neither set contributes zero. The first-step equations
#'   are solved on the states where the probability is between zero and
#'   one, after classifying reachability to the two boundaries.
#' @return A named numeric vector in starting state order.
#' @inherit hitting references
#' @seealso [hit_prob()], [abs_prob()]
#' @examples
#' P <- StochMat(matrix(c(0, 0.4, 0.6, 0, 1, 0, 0, 0, 1), 3,
#'                      byrow = TRUE))
#' hit_before(P, to = "2", before = "3")
#' @export
hit_before <- function(x, to, before, from = NULL) {
  P <- mc_matrix(x)
  states <- rownames(P)
  to <- select_mc_states(to, states, "to", allow_null = FALSE)
  before <- select_mc_states(before, states, "before", allow_null = FALSE)
  from <- select_mc_states(from, states, "from")
  if (any(to %in% before)) {
    stop("`to` and `before` must be disjoint.", call. = FALSE)
  }
  hit_prob_boundary(P, to, before)[from]
}

#' Compute mean hitting times, allowing infinite times for noncertain events.
#' @noRd
hit_mean_set <- function(P, to) {
  sure <- hit_origins(P, to)$sure
  result <- setNames(rep(Inf, nrow(P)), rownames(P))
  result[to] <- 0
  if (length(sure)) {
    result[sure] <- solve_exit_validated(P, sure, rep(1, length(sure)))
  }
  result
}

#' Validate and select requested state labels from an available set.
#' @noRd
select_mc_states <- function(states, available, arg, allow_null = TRUE) {
  if (is.null(states) && allow_null) return(available)
  states <- normalize_state_values(states, arg)
  if (!is.character(states) || !is.null(dim(states)) || !length(states) ||
      anyNA(states) || anyDuplicated(states) || !all(states %in% available)) {
    stop(sprintf("'%s' must contain distinct, valid state names.", arg),
         call. = FALSE)
  }
  unname(states)
}

# Matrix powers by squaring, also usable for substochastic blocks.
#' Cache matrix powers of two up to the requested exponent.
#' @noRd
matrix_squares <- function(P, k, stochastic = FALSE) {
  powers <- list()
  while (k >= 1) {
    powers[[length(powers) + 1L]] <- P
    k <- k %/% 2
    if (k >= 1) {
      P <- P %*% P
      if (stochastic) P <- P / rowSums(P)
    }
  }
  powers
}

#' Apply a cached matrix power to a row or column operand.
#' @noRd
apply_matrix_power <- function(powers, k, value, row = FALSE) {
  for (power in powers) {
    half <- k %/% 2
    if (k - 2 * half == 1) {
      if (is.null(value)) {
        value <- power
      } else {
        value <- if (row) value %*% power else power %*% value
      }
    }
    k <- half
    if (k == 0) break
  }
  value
}

# Applies the sum of P^0 through P^(n - 1) to a vector or matrix.
#' Apply a finite sum of matrix powers without constructing each power.
#' @noRd
sum_matrix_powers <- function(P, n, value) {
  result <- 0 * value
  while (n >= 1) {
    if (n %% 2 == 1) result <- value + P %*% result
    n <- n %/% 2
    if (n >= 1) {
      value <- value + P %*% value
      P <- P %*% P
    }
  }
  result
}

#' Expected State Visits
#'
#' @inheritParams hitting
#' @param time A single nonnegative integer horizon less than
#'   .Machine$integer.max, or Inf for all future steps.
#' @details Counts visits at times 1 through time, excluding time zero.
#' At infinite horizons, the expected count is infinite for reachable
#' recurrent destinations. Counts for transient destinations are computed
#' from the linear system for expected visits before absorption.
#' @return A numeric matrix with starting states in rows and destinations in
#'   columns. NULL selectors include all states.
#' @references
#' Norris, J. R. (1997). \emph{Markov Chains}. Cambridge University Press,
#' Sections 1.1 and 1.5. \doi{10.1017/CBO9780511810633}.
#'
#' Kemeny, J. G., and Snell, J. L. (1960). \emph{Finite Markov Chains}.
#' D. Van Nostrand, Princeton, NJ, Section 3.2 (expected visits before absorption).
#' \url{https://link.springer.com/book/9780387901923} (1976 reprint).
#' @examples
#' P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE))
#' visits_mean(P, time = 5)
#' @export
visits_mean <- function(x, time = Inf, from = NULL, to = NULL) {
  P <- mc_matrix(x)
  states <- rownames(P)
  from <- select_mc_states(from, states, "from")
  to <- select_mc_states(to, states, "to")
  result <- matrix(0, length(states), length(to), dimnames = list(states, to))
  if (!identical(time, Inf)) {
    validate_rel_time(time, scalar = TRUE)
    result[] <- sum_matrix_powers(P, time, P[, to, drop = FALSE])
    return(result[from, , drop = FALSE])
  }
  transient <- transient_names(P)
  selected <- intersect(to, transient)
  if (length(selected)) {
    result[transient, selected] <-
      solve_exit_validated(P, transient, P[transient, selected, drop = FALSE])
  }
  for (target in setdiff(to, transient)) {
    reachable <- graph_reach(t(P > 0), match(target, states))
    result[reachable, target] <- Inf
  }
  result[from, , drop = FALSE]
}

#' Expected Cumulative State Reward
#'
#' @inheritParams hitting
#' @param time A single nonnegative integer horizon less than
#'   .Machine$integer.max.
#' @param rewards A finite numeric vector with one reward per state. An unnamed
#'   vector follows state order. A named vector must name each state once.
#' @details The cumulative reward includes time zero through time, so
#' time = 0 returns the reward of the starting state. For a state reward
#' vector \eqn{r}, the expected cumulative reward through step \eqn{t} is
#' \eqn{\sum_{k=0}^t P^k r}.
#' @return A named numeric vector of cumulative expectations indexed by
#'   starting state.
#' @references
#' Howard, R. A. (1960). \emph{Dynamic Programming and Markov Processes}.
#' Technology Press of the Massachusetts Institute of Technology and
#' John Wiley & Sons, Chapter 2 (finite-horizon Markov rewards).
#' \url{https://books.google.com/books?id=uWamtgEACAAJ}.
#' @examples
#' P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE))
#' reward_mean(P, time = 5, rewards = c(0, 1))
#' @export
reward_mean <- function(x, time, rewards, from = NULL) {
  P <- mc_matrix(x)
  validate_rel_time(time, scalar = TRUE)
  states <- rownames(P)
  from <- select_mc_states(from, states, "from")
  if (!is_plain_numeric(rewards) || !is.null(dim(rewards)) ||
      length(rewards) != nrow(P) || any(!is.finite(rewards))) {
    stop("'rewards' must contain one finite number per state.", call. = FALSE)
  }
  if (!is.null(names(rewards))) {
    select_mc_states(names(rewards), states, "rewards")
    rewards <- rewards[states]
  }
  result <- sum_matrix_powers(P, time + 1, rewards)
  setNames(as.numeric(result), states)[from]
}

