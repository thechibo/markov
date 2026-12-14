# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Maintainability                                                           ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

#' Maintainability of a Markov Chain
#'
#' @description
#' Compute the probability that a finite-state Markov chain has reached an
#' operational state by the requested time, including time zero.
#' @inheritParams dssc
#'
#' @details
#' Let \eqn{D} be the set of non-operational states and
#' \eqn{T_U = \inf\{t \geq 0 : X_t \notin D\}}. Maintainability is
#' \deqn{M(t) = \Pr(T_U \leq t) = 1 - Q(t),}
#' where \eqn{Q(t)} is the down-state survival curve, as in Proposition 10
#' of Gavrilopoulos, Trevezas, and Votsi (2026). The calculation accumulates
#' first-recovery probabilities in an absorbing state. Transitions into that
#' state use the entries from down to up in the full transition matrix,
#' preserving small recovery probabilities when down-state survival rounds
#' to one. Matrix powers by squaring advance between requested times.
#'
#' The initial distribution is not renormalized. Consequently,
#' \eqn{M(0) = \sum_{i \notin D} a_i}: paths starting operational have
#' recovery time zero. To obtain maintainability conditional on starting
#' down, supply an initial distribution supported on `down`. Paths that
#' recover and subsequently fail still contribute to maintainability.
#'
#' @return A numeric vector of the same length and order as `time` containing
#'   the maintainability probabilities.
#' @inherit vcov_rel references
#' @seealso [dssc()], [mttr()], [vcov_main()], [vcov_main_sl()]
#' @examples
#' P <- matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE)
#' x <- MarkovChain(c(0, 1), P)
#' main(x, time = 0:3, down = 2L)
#' vcov_main(x, time = 3L, down = 2L)
#' @export
main <- function(x, time, down) {
  x <- validate_MarkovChain(x)
  validate_rel_time(time)
  states <- get_histories(x$P)
  down <- validate_avail_up(down, states)
  up <- setdiff(states, down)
  if (!length(down)) return(rep(1, length(time)))
  if (!length(up)) return(numeric(length(time)))

  # The final state accumulates all paths that have recovered by this time.
  exit <- rowSums(x$P[down, up, drop = FALSE])
  transition <- rbind(cbind(x$P[down, down, drop = FALSE], exit),
                      c(rep(0, length(down)), 1))
  current <- c(as.numeric(x$a[down]), sum(x$a[up]))
  recovered <- length(current)

  steps <- sort(unique(time))
  gaps <- diff(c(0, steps))
  powers <- matrix_squares(transition, max(gaps), stochastic = TRUE)
  result <- numeric(length(steps))
  for (i in seq_along(steps)) {
    current <- apply_matrix_power(powers, gaps[i], current, row = TRUE)
    result[i] <- current[recovered]
  }
  pmin(1, result[match(time, steps)])
}

#' Asymptotic Variance of Maintainability
#'
#' @description
#' Compute the pointwise asymptotic variance of the plug-in maintainability
#' estimator for an irreducible finite-state Markov chain, treating the
#' initial distribution as fixed.
#' @inheritParams vcov_dssc
#'
#' @details
#' Since \eqn{\widehat M(t) - M(t) = -(\widehat Q(t) - Q(t))}, the
#' asymptotic variance of maintainability equals that of down-state survival.
#' Proposition 10 of Gavrilopoulos, Trevezas, and Votsi (2026) states this
#' sign change after Equation (54). The variance is obtained from Equation
#' (52) with the down-state block substituted for the operational block.
#' This function calls [vcov_dssc()] without changing its result. The
#' full-chain stationary distribution is used and the variance at time zero
#' is zero.
#'
#' @return A numeric scalar containing the variance in the \eqn{\sqrt{n}}
#'   limit of the maintainability estimator. Divide by the number of observed
#'   transitions \eqn{n} to approximate the variance of the estimator itself.
#'   This is a pointwise variance, not a joint covariance across times.
#' @inherit vcov_rel references
#' @seealso [main()], [vcov_dssc()], [vcov_main_sl()]
#' @inherit main examples
#' @export
vcov_main <- function(x, time, down) {
  vcov_dssc(x, time = time, down = down)
}

#' Component-wise Reference for Maintainability Variance
#'
#' @description
#' Compute the pointwise asymptotic variance of maintainability using the
#' component-wise covariance expansion of Sadek and Limnios (2002).
#' The full Markov chain must be irreducible.
#' @inheritParams vcov_dssc
#'
#' @details
#' This function calls [vcov_dssc_sl()] because subtracting down-state
#' survival from one leaves its variance unchanged. The underlying reference
#' applies Theorem 6 (p. 1850) of Sadek and Limnios (2002) to the down-state
#' block, including every unordered pairwise covariance as documented in
#' [vcov_rel_sl()]. The initial distribution is fixed and is not renormalized
#' on `down`. Time zero has variance zero. The reference constructs a dense
#' component covariance and is intended for small down-state blocks.
#'
#' @inherit vcov_main return
#' @inherit rel references
#' @seealso [main()], [vcov_main()], [vcov_dssc_sl()]
#' @inherit main examples
#' @keywords internal
vcov_main_sl <- function(x, time, down) {
  vcov_dssc_sl(x, time = time, down = down)
}

#' Asymptotic Confidence Intervals for Maintainability
#'
#' Compute two-sided, pointwise normal-approximation confidence intervals using [main()]
#' and [vcov_main()].
#' @param x A fitted chain returned by [fit()].
#' @inheritParams main
#' @inheritParams ci_rel
#' @inheritSection ci_rel Normal approximation
#' @details
#' The asymptotic normality result is Proposition 10 of Gavrilopoulos, Trevezas, and Votsi (2026).
#' The domain restrictions of [vcov_main()] apply when `vcov = NULL`.
#' @section Custom covariance:
#' A function is called as `vcov(x, time, down)` with the full time vector.
#' @return A data frame with numeric columns `estimate`, `std.error`,
#'   `lower`, and `upper`, giving the point estimate, estimated standard
#'   error, and confidence limits.
#'   There is one row per requested time, preserving order and duplicates.
#' @inherit ci_rel references
#' @seealso [main()], [vcov_main()], [ci_rel()]
#' @examples
#' observed <- rep(c("a", "a", "b", "b", "a"), 50L)
#' x <- fit(observed, init = c(a = 0.4, b = 0.6))
#' ci_main(x, time = 1:3, down = 1L)
#' @export
ci_main <- function(x, time, down, level = 0.95, vcov = NULL) {
  n <- ci_sample_size(x, level)
  estimate <- main(x, time, down)
  variance <- ci_variances(vcov, length(estimate), {
    times <- unique(time)
    by_time <- vapply(times, function(t) vcov_main(x, t, down),
                      numeric(1), USE.NAMES = FALSE)
    by_time[match(time, times)]
  }, x, time, down)
  norm_ci(estimate, variance, n, level)
}
