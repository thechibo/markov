# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Availability                                                              ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

#' Instantaneous Availability of a Markov Chain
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
#' @param time A nonempty vector of integer-valued times between zero and
#'   `.Machine$integer.max`, inclusive. The order and duplicates are preserved.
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
#' At time zero the result is the initial probability of the operational set.
#' The state probability vector advances by matrix squaring across gaps
#' and by a single matrix-vector product at consecutive times.
#'
#' @return
#' A numeric vector of the same length as `time`, where the \eqn{j}-th element
#' is the probability that the system is available (in an up state) at
#' `time[j]`.
#'
#' @inherit vcov_avail references
#' @seealso [MarkovChain()], [state_prob()], [vcov_avail()]
#'
#' @examples
#' P <- matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE)
#' x <- MarkovChain(c(0.4, 0.6), P)
#' avail(x, time = 0:3, up = 1L)
#'
#' @export
avail <- function(x, time, up, initial = NULL) {
  if (is.matrix(x)) return(matrix_operational_curve(x, time, up, initial, FALSE))
  if (!is.null(initial)) {
    stop("For avail(), supply `initial` only when `x` is a transition matrix.", call. = FALSE)
  }
  x <- validate_MarkovChain(x)
  validate_avail_time(time)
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

#' Asymptotic Covariance of Instantaneous Availability
#'
#' @description
#' Compute the joint asymptotic covariance of the plug-in availability
#' estimator for an irreducible finite-state Markov chain, treating the
#' initial distribution as fixed.
#'
#' @param x An irreducible `MarkovChain`. The default covariance applies to
#'   the unrestricted transition estimator from a fully observed trajectory.
#' @inheritParams avail
#'
#' @details
#' Equation (29) and Proposition 9 of Gavrilopoulos, Trevezas, and Votsi
#' (2026) give the entry at times \eqn{t} and \eqn{s} as
#' \eqn{D_t\Sigma_{\mathbf p}D_s^{\mathsf T}}, where \eqn{D_t} is the
#' row-wise derivative of \eqn{a P^t e_U}. The matrix implementation
#' contracts the power derivative with the initial and operational vectors.
#' For the default transition covariance, each derivative is centered
#' within each transition row before applying its multinomial factor.
#' Time zero and empty or full operational sets have zero covariance.
#' Repeated times are evaluated once.
#'
#' @return
#' A symmetric numeric matrix with one row and column per requested time,
#' in the supplied order, including duplicates. A single time returns a
#' numeric scalar variance. The result is on the \eqn{\sqrt{n}} limit scale.
#' Divide by the number of observed transitions \eqn{n} to approximate the
#' covariance of the estimator itself.
#'
#' @references
#' Gavrilopoulos, G., Trevezas, S., and Votsi, I. (2026).
#' \emph{Matrix asymptotic calculus for plug-in maximum likelihood estimators in finite Markov chains}.
#' arXiv preprint arXiv:2607.17161v2. \url{https://arxiv.org/abs/2607.17161v2}.
#'
#' @seealso [avail()], [vcov_avail_sl()], [vcov_p()], [vcov_pk()]
#'
#' @examples
#' P <- matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE)
#' x <- MarkovChain(c(0.4, 0.6), P)
#' vcov_avail(x, time = 0:3, up = 1L)
#' vcov_avail_sl(x, time = 0:3, up = 1L)
#' @export
vcov_avail <- function(x, time, up) {
  x <- validate_MarkovChain(x)
  validate_avail_time(time)
  states <- get_histories(x$P)
  up <- validate_avail_up(up, states)
  vcov_avail_validated(x, time, up, states)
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

#' Compute joint or marginal covariance from validated availability inputs.
#' @noRd
vcov_avail_validated <- function(x, time, up, states,
                                 componentwise = FALSE, joint = length(time) > 1L) {
  data <- avail_variance_data(x)
  size <- length(states)
  if (!length(up) || length(up) == size || !any(time > 0L)) {
    if (joint) return(matrix(0, length(time), length(time)))
    return(numeric(length(time)))
  }

  times <- unique(time)
  derivative <- availability_derivative(x, times, states %in% up, componentwise)
  lookup <- match(time, times)

  if (!is.null(data$covariance)) {
    weighted <- as.matrix(derivative %*% data$covariance)
    if (!joint) return(rowSums(weighted * derivative)[lookup])
    covariance <- tcrossprod(weighted, derivative)
    covariance <- covariance / 2 + t(covariance) / 2
  } else {
    for (i in seq_along(times)) {
      gradient <- matrix(derivative[i, ], size, size, byrow = TRUE)
      shifted <- gradient - gradient[data$anchor]
      centered <- shifted - rowSums(shifted * x$P)
      derivative[i, ] <- as.vector(t(centered * data$weight))
    }
    if (!joint) return(rowSums(derivative^2)[lookup])
    covariance <- tcrossprod(derivative)
  }
  covariance[lookup, lookup, drop = FALSE]
}

#' Differentiate availability in origin-then-destination order.
#' @noRd
availability_derivative <- function(x, times, indicator, componentwise) {
  size <- length(indicator)
  # Complementing all ordinates changes the sign of each derivative.
  if (sum(indicator) > size / 2) indicator <- !indicator
  powers <- Ppower(x$P, seq_len(max(times)) - 1L)
  left <- vapply(powers, function(power) as.numeric(x$a %*% power), numeric(size))
  right <- vapply(powers, function(power) as.numeric(power %*% indicator), numeric(size))
  derivative <- matrix(0, length(times), size^2)
  for (i in which(times > 0L)) {
    forward <- seq_len(times[i])
    backward <- rev(forward)
    if (componentwise) {
      for (u in seq_len(size)) {
        for (v in seq_len(size)) {
          derivative[i, (u - 1L) * size + v] <- sum(left[u, forward] * right[v, backward])
        }
      }
    } else {
      gradient <- tcrossprod(left[, forward, drop = FALSE], right[, backward, drop = FALSE])
      derivative[i, ] <- as.vector(t(gradient))
    }
  }
  derivative
}

#' Component-wise Reference for Instantaneous Availability Covariance
#'
#' @description Compute asymptotic covariances from the component-wise
#' transition-power derivatives of Sadek and Limnios (2002).
#' @inheritParams vcov_avail
#' @details Theorem 4 (p. 1847) differentiates each entry of \eqn{P^t}.
#' Theorem 5 (p. 1850) applies these derivatives to the weighted sum of
#' operational transition probabilities at a single time. This function
#' extends that calculation across times by contracting the two component-wise
#' derivatives with the same one-step transition covariance. The initial and
#' operational weights are summed before forming the covariance, avoiding
#' a separate covariance matrix for all entries of each transition power.
#' @inherit vcov_avail return examples
#' @references
#' Sadek, A., and Limnios, N. (2002).
#' \emph{Asymptotic properties for maximum likelihood estimators for reliability and failure rates of Markov chains}.
#' Communications in Statistics - Theory and Methods, 31(10), 1837--1861.
#' \doi{10.1081/STA-120014916}.
#' See Theorem 5 (p. 1850) for availability and Theorem 4 (p. 1847)
#' for the covariance of transition powers.
#' @seealso [avail()], [vcov_avail()]
#' @export
vcov_avail_sl <- function(x, time, up) {
  x <- validate_MarkovChain(x)
  validate_avail_time(time)
  states <- get_histories(x$P)
  up <- validate_avail_up(up, states)

  vcov_avail_validated(x, time, up, states, componentwise = TRUE)
}

#' Check nonnegative availability times.
#' @noRd
validate_avail_time <- function(time) {
  if (!is_plain_numeric(time) || !is.null(dim(time)) || !length(time) ||
      any(!is.finite(time)) || any(time < 0 | time > .Machine$integer.max | time != floor(time))) {
    stop("`time` must be a nonempty vector of nonnegative integers at most .Machine$integer.max.",
         call. = FALSE)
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
  validate_avail_time(time)
  states <- get_histories(x$P)
  operational <- validate_avail_up(up, states)
  estimate <- avail_validated(x, time, operational, states)
  variance <- ci_variances(vcov, length(estimate),
                           vcov_avail_validated(x, time, operational, states, joint = FALSE),
                           x, time, up)
  norm_ci(estimate, variance, n, level)
}
