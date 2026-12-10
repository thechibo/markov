#' Mean Up Time, Mean Down Time, and Mean Time Between Failures
#'
#' @description
#' Compute the stationary mean duration of a complete operational spell,
#' a complete failed spell, or a full cycle from one failure to the next,
#' respectively.
#'
#' @param x An irreducible finite-state `MarkovChain`.
#' @param up Integer-valued numeric vector of state positions or character
#'   vector of state names giving the operational states. Select a nonempty
#'   proper subset. Duplicates are ignored and missing values are invalid.
#'   In a higher-order chain, positions and names refer to histories.
#'
#' @details
#' Let \eqn{\pi} be the stationary distribution, \eqn{U} the up states,
#' and \eqn{D} the remaining states. Stationary flow into and out of
#' \eqn{U} is equal. With \eqn{q = \sum_{i\in U,j\in D}\pi_i P_{ij}},
#' the three means are
#' \deqn{\mathrm{MUT} = \frac{\pi(U)}{q},\qquad
#'       \mathrm{MDT} = \frac{\pi(D)}{q},\qquad
#'       \mathrm{MTBF} = \frac{1}{q} = \mathrm{MUT} + \mathrm{MDT}.}
#' These are the discrete-time Markov specializations of Proposition 5.6
#' and the cycle definition in Section 5.1.5 of Barbu and Limnios (2008).
#' For a spell, the computation first conditions the stationary distribution
#' on the spell's state set and then takes the reciprocal of the mean exit
#' probability from that set. The chain's initial distribution does not enter
#' these means. Periodic chains are supported. A spell mean requires positive
#' representable stationary mass on its state set and signals an error if
#' that mass underflows to zero.
#'
#' @return A numeric scalar giving the mean duration in discrete-time steps.
#' Returns `Inf` if the mean exceeds the range of double-precision numbers.
#'
#' @references
#' Barbu, V. S., and Limnios, N. (2008). Reliability Theory for Discrete-Time
#' Semi-Markov Systems. In \emph{Semi-Markov Chains and Hidden Semi-Markov
#' Models toward Applications}, pp. 101--130. Lecture Notes in Statistics,
#' vol. 191. Springer, New York. \doi{10.1007/978-0-387-73173-5_5}.
#'
#' @seealso [mttf()], [mttr()], [savail()]
#'
#' @examples
#' P <- matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE,
#'             dimnames = list(c("up", "down"), c("up", "down")))
#' x <- MarkovChain(c(up = 1, down = 0), P)
#' mut(x, up = "up")
#' mdt(x, up = "up")
#' mtbf(x, up = "up")
#'
#' @export
mut <- function(x, up) {
  stationary_spell_mean(x, up, "up")
}

#' @rdname mut
#' @export
mdt <- function(x, up) {
  stationary_spell_mean(x, up, "down")
}

#' @rdname mut
#' @export
mtbf <- function(x, up) {
  stationary_spell_mean(x, up, "cycle")
}

#' Compute a stationary spell or cycle mean from its exit probability.
#' @noRd
stationary_spell_mean <- function(x, up, measure) {
  x <- validate_MarkovChain(x)
  states <- get_histories(x$P)
  up <- validate_avail_up(up, states)
  if (!length(up) || length(up) == length(states)) {
    stop("`up` must select a nonempty proper subset of the states.", call. = FALSE)
  }
  stationary <- stationary_for_covariance(x$P, inference = FALSE)
  selected <- states %in% up
  if (measure == "down") selected <- !selected
  weights <- stationary[selected]
  if (measure != "cycle") {
    mass <- sum(weights)
    if (mass == 0) {
      stop("The stationary mass of the selected spell underflows to zero.", call. = FALSE)
    }
    weights <- weights / mass
  }
  exit <- rowSums(x$P[selected, !selected, drop = FALSE])
  1 / sum(weights * exit)
}
