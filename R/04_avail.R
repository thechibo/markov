# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Availability                                                              ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

#' Availability of a Markov Chain
#'
#' @description
#' Compute the discrete-time availability function of a system whose
#' degradation/repair dynamics are modeled by a finite-state Markov chain.
#' Availability at time \eqn{t} is defined as
#' \deqn{
#'   A(t) = \Pr\{ X_t \in \mathcal{U} \}
#' }
#' where \eqn{X_t} is the state of the chain at time \eqn{t} and
#' \eqn{\mathcal{U}} is the set of \emph{up} (operational) states.
#'
#' @param x A `MarkovChain`, `StochMat`, or square transition matrix.
#' @param time A nonempty positive integer vector giving the discrete time points
#'   \eqn{t} at which availability \eqn{A(t)} is evaluated.
#' @param up Integer-valued numeric vector of state positions or character
#'   vector of state names giving the operational states. Missing values are
#'   not allowed. Duplicates are ignored. Empty and full state sets are valid.
#'   In a higher-order chain, positions and names refer to histories.
#' @param initial A probability vector, required when `x` is a transition
#'   matrix. Unnamed values follow the row order of `x`. Named values are
#'   matched by state name. A `MarkovChain` supplies its initial distribution.
#'
#' @details
#' For each time \eqn{t}, the function computes
#' \deqn{
#'   A(t) = a P^t \mathbf{1}_{\mathcal{U}},
#' }
#' where \eqn{a} is the initial distribution, \eqn{P} is the transition
#' matrix, and \eqn{\mathbf{1}_{\mathcal{U}}} is the indicator vector of the
#' operational states.
#'
#' Duplicate values in `up` are ignored.
#' The state probability vector advances by matrix squaring across gaps
#' and by a single matrix-vector product at consecutive times.
#'
#' @return
#' A numeric vector of the same length as `time`, where the \eqn{j}-th element
#' is the probability that the system is available (in an up state) at
#' `time[j]`.
#'
#' @seealso [MarkovChain()], [state_prob()], [vcov_avail()]
#'
#' @examples
#' P <- matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE)
#' x <- MarkovChain(c(0.4, 0.6), P)
#' avail(x, time = 1:3, up = 1L)
#' vcov_avail(x, time = 3L, up = 1L)
#'
#' @export
avail <- function(x, time, up, initial = NULL) {
  if (is.matrix(x)) return(matrix_operational_curve(x, time, up, initial, FALSE))
  if (!is.null(initial)) {
    stop("For avail(), supply `initial` only when `x` is a transition matrix.", call. = FALSE)
  }
  x <- validate_MarkovChain(x)
  validate_avail_time(time, scalar = FALSE)
  states <- get_histories(x$P)
  up <- validate_avail_up(up, states)
  avail_validated(x, time, up, states)
}

#' Compute availability from validated inputs and operational-state labels.
#' @noRd
avail_validated <- function(x, time, up, states) {
  if (!length(up)) return(numeric(length(time)))
  if (length(up) == length(states)) return(rep(1, length(time)))

  indicator <- as.numeric(states %in% up)
  transition_expectations(x$P, time, x$a, indicator, stochastic = TRUE)
}

#' Variance of availability
#'
#' @description
#' Compute the pointwise asymptotic variance of the plug-in availability
#' estimator for an irreducible finite-state Markov chain, treating the
#' initial distribution as fixed.
#'
#' @param x An object of class \code{MarkovChain}.
#' @param time A single positive integer giving the time at which the
#' asymptotic variance is evaluated.
#' @inheritParams avail
#'
#' @details
#' This function evaluates the diagonal entry of Equation (29) for the
#' requested time, using the operational-state indicator specified in
#' Proposition 9 of Gavrilopoulos, Trevezas, and Votsi (2026). It uses
#' the derivative of the matrix power computed from [Ppower()]. Each row of
#' the derivative is centered before applying its multinomial covariance
#' factor. The variance is zero for an empty or full operational set.
#'
#' @return
#' A numeric scalar containing the variance in the \eqn{\sqrt{m}} limit
#' of the availability estimator, where \eqn{m} is the sample size.
#' Divide by \eqn{m} to approximate the variance of the estimator itself.
#' This is a pointwise variance, not a joint covariance across times.
#'
#' @references
#' Gavrilopoulos, G., Trevezas, S., and Votsi, I. (2026).
#' \emph{Matrix asymptotic calculus for plug-in maximum likelihood estimators in finite Markov chains}.
#' arXiv preprint arXiv:2607.17161. \url{https://arxiv.org/abs/2607.17161}.
#'
#' @seealso [avail()], [vcov_p()], [vcov_pk()]
#'
#' @inherit avail examples
#' @export
vcov_avail <- function(x, time, up) {
  x <- validate_MarkovChain(x)
  validate_avail_time(time)
  states <- get_histories(x$P)
  up <- validate_avail_up(up, states)
  data <- avail_variance_data(x)
  vcov_avail_validated(x, time, up, states, data)
}

#' Prepare covariance factors or a subclass-specific covariance for availability.
#' @noRd
avail_variance_data <- function(x) {
  if (identical(class(x), c("MarkovChain", "list")) &&
      identical(class(x$P), c("StochMat", "matrix"))) {
    P <- x$P
    stationary <- stationary_for_covariance(P)
    return(list(weight = sqrt(P) / sqrt(stationary),
                anchor = cbind(seq_len(nrow(P)), max.col(P, ties.method = "first"))))
  }
  list(covariance = vcov_p(x))
}

#' Contract the availability derivative with the prepared covariance.
#' @noRd
vcov_avail_validated <- function(x, time, up, states, data) {
  size <- length(states)
  if (!length(up) || length(up) == size) return(0)

  indicator <- states %in% up
  # Availability and its complement have the same variance.
  if (length(up) > size / 2) indicator <- !indicator
  powers <- Ppower(x$P, 0:(time - 1L))
  gradient <- matrix(0, size, size)
  for (i in seq_len(time)) {
    left <- as.numeric(x$a %*% powers[[i]])
    right <- as.numeric(powers[[time - i + 1L]] %*% indicator)
    gradient <- gradient + tcrossprod(left, right)
  }

  if (!is.null(data$covariance)) {
    derivative <- matrix(as.vector(t(gradient)), nrow = 1L)
    return(as.numeric(derivative %*% data$covariance %*% t(derivative)))
  }
  shifted <- gradient - gradient[data$anchor]
  centered <- shifted - rowSums(shifted * x$P)
  sum((centered * data$weight)^2)
}

#' Component-wise Reference for Availability Variance
#'
#' @description Computes the pointwise asymptotic variance using the
#' component-wise covariance expansion of Sadek and Limnios (2002).
#' @inheritParams vcov_avail
#' @details Theorem 5 (p. 1850) takes the variance of the sum of
#' \eqn{a_i f_{ij}^{t}} over all initial states \eqn{i} and operational
#' destination states \eqn{j}. The implementation adds the weighted diagonal
#' variances and twice every unordered pairwise covariance. The covariance
#' entries are computed by [vcov_pk_sl()] using Theorem 4 (p. 1847).
#' If the complementary set has fewer states, its variance is used.
#' Unlike [vcov_avail()], this reference does not construct a Kronecker
#' derivative. Arbitrary operational-state labels replace the paper's
#' convention that the first \eqn{r} states are operational.
#' @return A numeric scalar containing the pointwise asymptotic variance.
#' @references
#' Sadek, A., and Limnios, N. (2002).
#' \emph{Asymptotic properties for maximum likelihood estimators for reliability and failure rates of Markov chains}.
#' Communications in Statistics - Theory and Methods, 31(10), 1837--1861.
#' \doi{10.1081/STA-120014916}.
#' See Theorem 5 (p. 1850) for availability and Theorem 4 (p. 1847)
#' for the covariance of transition powers.
#' @keywords internal
vcov_avail_sl <- function(x, time, up) {
  x <- validate_MarkovChain(x)
  validate_avail_time(time)
  states <- get_histories(x$P)
  up <- validate_avail_up(up, states)

  S <- vcov_pk_sl(x, time)
  k <- length(states)
  if (length(up) > k / 2) up <- setdiff(states, up)
  destinations <- match(up, states)
  coordinates <- as.vector(t(outer((seq_len(k) - 1L) * k,
                                   destinations, "+")))
  weights <- rep(as.numeric(x$a), each = length(destinations))

  # Theorem 5: diagonal variances plus twice each unordered covariance.
  variance <- sum(weights^2 * diag(S)[coordinates])
  for (j in seq_along(coordinates)) {
    if (j > 1L) {
      previous <- seq_len(j - 1L)
      variance <- variance + 2 * weights[j] * sum(
        weights[previous] * S[coordinates[j], coordinates[previous]]
      )
    }
  }
  as.numeric(variance)
}

#' Check positive availability times, optionally requiring one horizon.
#' @noRd
validate_avail_time <- function(time, scalar = TRUE) {
  if (length(time) == 0L || (scalar && length(time) != 1L) || !is.null(dim(time)) ||
      !is_positive_integer(time)) {
    message <- if (scalar) "a single positive integer" else "a nonempty positive integer vector"
    stop(paste0("`time` must be ", message, "."), call. = FALSE)
  }
  invisible(NULL)
}

# Availability uses a set: duplicates are ignored, and empty/full sets are valid.
#' Resolve operational state positions or names in transition matrix order.
#' @noRd
validate_avail_up <- function(up, state_names) {
  up <- normalize_state_values(up, "up")
  if (!is.null(dim(up)) || !(is.numeric(up) || is.character(up)) || anyNA(up)) {
    stop("`up` must be a vector of state names or integer indices.",
         call. = FALSE)
  }
  up <- resolve_operational_states(up, state_names)
  state_names[state_names %in% up]
}

#' Resolve validated names or indices without removing duplicate states.
#' @noRd
resolve_operational_states <- function(up, state_names) {
  if (is.numeric(up)) {
    if (any(!is.finite(up)) || any(up != floor(up)) ||
        any(up < 1 | up > length(state_names))) {
      stop("`up` indices must be integers between 1 and the number of states.",
           call. = FALSE)
    }
    up <- state_names[up]
  } else if (!all(up %in% state_names)) {
    stop("`up` contains unknown state names.", call. = FALSE)
  }
  up
}

#' Asymptotic Confidence Intervals for Availability
#'
#' Compute two-sided, pointwise normal-approximation confidence intervals using [avail()]
#' and [vcov_avail()].
#' @inheritParams avail
#' @param x An object of class `MarkovChain`.
#' @inheritParams ci_rel
#' @inheritSection ci_rel Normal approximation
#' @details
#' The asymptotic normality result is Proposition 9 of Gavrilopoulos, Trevezas, and Votsi (2026).
#' The domain restrictions of [vcov_avail()] apply when `vcov = NULL`.
#' @section Custom covariance:
#' A function is called as `vcov(x, time, up)` with the full time vector.
#' @return A data frame with numeric columns `estimate`, `std.error`,
#'   `lower`, and `upper`, giving the point estimate, estimated standard
#'   error, and confidence limits.
#'   There is one row per requested time, preserving order and duplicates.
#' @inherit ci_rel references
#' @seealso [avail()], [vcov_avail()], [ci_rel()]
#' @examples
#' P <- matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE)
#' x <- MarkovChain(c(0.4, 0.6), P)
#' ci_avail(x, time = 1:3, up = 1L, n = 1000)
#' @export
ci_avail <- function(x, time, up, n, level = 0.95, vcov = NULL) {
  validate_ci_parameters(n, level)
  x <- validate_MarkovChain(x)
  validate_avail_time(time, scalar = FALSE)
  states <- get_histories(x$P)
  operational <- validate_avail_up(up, states)
  estimate <- avail_validated(x, time, operational, states)
  variance <- ci_variances(vcov, length(estimate), {
    data <- avail_variance_data(x)
    times <- unique(time)
    by_time <- vapply(times, function(t) {
      vcov_avail_validated(x, t, operational, states, data)
    }, numeric(1), USE.NAMES = FALSE)
    by_time[match(time, times)]
  }, x, time, up)
  norm_ci(estimate, variance, n, level)
}
