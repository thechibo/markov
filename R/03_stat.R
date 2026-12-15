# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Stationary Distribution                                                   ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

#' @title Stationary Distribution of a Markov Chain
#'
#' @description
#' Computes stationary distribution(s) of a finite-state, time-homogeneous
#' Markov chain.
#'
#' @param x A square transition matrix, a `StochMat`, or a `MarkovChain`.
#' @param ... Additional arguments passed to methods. Currently unused.
#'
#' @details
#' For a transition matrix \eqn{P}, a stationary distribution \eqn{\pi}
#' satisfies \deqn{\pi^\top P = \pi^\top,\qquad \sum_i \pi_i = 1,\ \pi_i \ge 0.}
#' For a `MarkovChain`, both components are validated and the stationary
#' distribution depends only on the transition matrix.
#' A plain matrix is checked using the same probability and state-name rules
#' as [StochMat()]. Supply the matrix directly when only the transition
#' probabilities are available.
#'
#' If the chain has a single closed communicating class, the stationary
#' distribution is unique (though the chain may be periodic). If there are
#' multiple closed communicating classes, stationary distributions are not
#' unique. Every stationary distribution is a convex combination of the extremal
#' ones, each supported on one closed class.
#'
#' The Grassmann, Taksar and Heyman (1985) algorithm, also known as GTH,
#' computes the stationary probabilities within each closed class using
#' off-diagonal transitions.
#'
#' This function returns:
#' \itemize{
#'   \item a single `StochVec` if the stationary distribution is unique;
#'   \item otherwise a list of `StochVec` objects, containing extremal
#'   stationary distributions of the corresponding recurrent classes.
#' }
#' @section Numerical underflow:
#' The solver retries the GTH calculation in log space when it detects
#' a risk of underflow in intermediate arithmetic. It converts the final
#' probabilities back to double precision. True probabilities below the
#' representable range can still round to zero, which can lead to nonfinite
#' covariance estimates from [vcov_p()].
#'
#' In this example, the stationary weight of state 3 is `p / (1 + p)`.
#' The log-space retry preserves this probability even when the intermediate
#' product of two probabilities of size `p` would round to zero.
#'
#' ```r
#' p <- 1e-200
#' rare <- StochMat(rbind(c(1 - p, p, 0), c(1 - p, 0, p), c(0, p, 1 - p)))
#' stat(rare)[3L]
#' ```
#'
#' @return
#' A `StochVec` (unique recurrent class), or a list of `StochVec` objects.
#'
#' @references
#' Grassmann, W. K., Taksar, M. I., and Heyman, D. P. (1985).
#' Regenerative Analysis and Steady State Distributions for Markov Chains.
#' \emph{Operations Research}, 33(5), 1107--1116.
#' \doi{10.1287/opre.33.5.1107}.
#'
#' Norris, J. R. (1997). \emph{Markov Chains}. Cambridge University Press,
#' Section 1.7 (invariant distributions). \doi{10.1017/CBO9780511810633}.
#'
#' @seealso [ci_stat()], [MarkovChain()], [sim()], [fit()]
#'
#' @inherit MarkovChain examples
#'
#' @export
stat <- function(x, ...) {
  UseMethod("stat", x)
}

#' @export
stat.MarkovChain <- function(x, ...) {
  x <- validate_MarkovChain(x)
  method <- validated_stochmat_method(x$P, stat_validated, stat)
  method(x$P, ...)
}

#' @export
stat.StochMat <- function(x, ...) {
  stat_validated(validate_StochMat(x), ...)
}

#' @export
stat.matrix <- function(x, ...) {
  dims <- dim(x)
  labels <- dimnames(x)
  states <- labels[[1L]]
  if (!is.double(x) || is.object(x) || dims[1L] == 0L || dims[1L] != dims[2L] ||
      !is.null(attr(x, "order", exact = TRUE)) || is.null(states) ||
      !identical(states, labels[[2L]]) || anyNA(states) || any(states == "") ||
      anyDuplicated(states) || any(!is.finite(x)) || any(x < 0) ||
      any(abs(rowSums(x) - 1) > .Machine$double.eps / 2)) {
    return(stat_validated(StochMat(x), ...))
  }

  ids <- .Call(C_class_ids, x)
  class_ids <- unique(ids)
  if (length(class_ids) != 1L) {
    return(stat_from_class_ids(new_StochMat(x), ids, class_ids))
  }

  pi <- stationary_gth_checked(x)
  pi <- pi / sum(pi)
  structure(pi, names = states, class = c("StochVec", "numeric"))
}

#' Compute the extremal stationary distributions of a validated matrix.
#' @noRd
stat_validated <- function(x, ...) {
  ids <- mc_class_ids(x)
  stat_from_class_ids(x, ids, unique(ids))
}

# Find one extremal stationary distribution per closed class.
#' Use computed class IDs to return the stationary distribution or list of extremals.
#' @noRd
stat_from_class_ids <- function(x, ids, class_ids) {
  if (length(class_ids) == 1L) {
    states <- get_histories(x)
    return(stat_on_closed_class(x, states, states))
  }
  closed_classes <- mc_class_members(x, ids)[class_ids > 0L]
  extremals <- lapply(closed_classes, function(states) {
    stat_on_closed_class(x, states)
  })

  # Unique iff exactly one closed class
  if (length(closed_classes) == 1L) {
    return(extremals[[1L]])
  }

  extremals
}

#' @title Asymptotic Variance-Covariance Matrix of the stationary distribution MLE
#'
#' @description
#' Computes the asymptotic variance-covariance matrix of the maximum likelihood
#' estimator (MLE) of the stationary distribution of an irreducible,
#' finite-state Markov chain.
#'
#' @param x A `MarkovChain` or `StochMat` object. Must be irreducible.
#' @param ... Additional arguments passed to methods.
#'
#' @details
#' Let \eqn{P} be the transition matrix of an irreducible finite-state Markov
#' chain with stationary distribution \eqn{\pi}. If \eqn{\hat P} is the MLE of
#' \eqn{P} based on a long trajectory, then the induced estimator
#' \eqn{\hat\pi = \pi(\hat P)} satisfies
#' \deqn{\sqrt{n}(\hat\pi - \pi) \xrightarrow{d} \mathcal{N}(0, \Sigma_\pi).}
#'
#' The implementation applies the matrix delta method using a Kronecker product:
#' \deqn{\Sigma_\pi = M\,\Gamma\,M^\top,}
#' where \eqn{\Gamma} is the asymptotic covariance matrix for the row-wise
#' vectorized transition estimator \eqn{\mathrm{vec}(\hat P^\top)} returned by
#' [vcov_p()]. With \eqn{\pi} written as a row vector,
#' \eqn{M = \pi \otimes G}, where \eqn{G} maps a zero-sum perturbation
#' \eqn{b} to the stationary derivative \eqn{z} satisfying
#' \deqn{(I-P^\top)z=b, \qquad \mathbf{1}^\top z=0.}
#' The calculation omits the balance equation for the most probable
#' stationary state and solves the remaining system with [solve_exit()].
#' It then projects the solution onto the zero-sum constraint. The exit
#' solver uses the explicit transition probabilities into the omitted state
#' to preserve small transitions at bottlenecks. Each transition row's
#' covariance contribution is evaluated as a centered weighted cross-product.
#'
#' @return A numeric \eqn{s \times s} matrix, where \eqn{s} is the number of
#' states, giving the asymptotic covariance matrix \eqn{\Sigma_\pi}.
#'
#' @references
#' Gavrilopoulos, G., Trevezas, S., and Votsi, I. (2026).
#' \emph{Matrix asymptotic calculus for plug-in maximum likelihood estimators in finite Markov chains}.
#' arXiv preprint arXiv:2607.17161v2. \url{https://arxiv.org/abs/2607.17161v2}.
#' See Proposition 7 for the stationary differential and covariance.
#'
#' @seealso [ci_stat()], [stat()], [vcov_p()], [is_irreducible()]
#'
#' @examples
#' P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE))
#' Sigma <- vcov_stat(P)
#' dim(Sigma) # One stationary probability per state
#'
#' @export
vcov_stat <- function(x, ...) {
  UseMethod("vcov_stat", x)
}

#' @rdname vcov_stat
#' @export
vcov_stat.MarkovChain <- function(x, ...) {
  x <- validate_MarkovChain(x)
  method <- validated_stochmat_method(x$P, vcov_stat_validated, vcov_stat)
  method(x$P, ...)
}

#' @rdname vcov_stat
#' @export
vcov_stat.StochMat <- function(x, ...) {
  vcov_stat_validated(validate_StochMat(x), ...)
}

#' Compute the stationary covariance for a validated stochastic matrix.
#' @noRd
vcov_stat_validated <- function(x, ...) {
  stationary_covariance(x, stationary_for_covariance(x))
}

#' Propagate transition uncertainty through the constrained stationarity equations.
#' @noRd
stationary_covariance <- function(x, pi_vec) {
  s <- length(pi_vec)
  if (s == 1L) return(matrix(0, 1L, 1L))

  # Solve with the anchor component fixed at zero, then subtract the
  # stationary direction to enforce the zero-sum constraint.
  other <- seq_len(s) != which.max(pi_vec)
  states <- get_histories(x)[other]
  G <- matrix(0, s, s)
  G[other, other] <- t(solve_exit_validated(x, states, diag(s - 1L)))
  G <- G - tcrossprod(as.numeric(pi_vec), colSums(G))
  if (identical(class(x), c("StochMat", "matrix")) && is.double(x) &&
      all(pi_vec > 0) && all(is.finite(G))) {
    return(tcrossprod(.Call(C_stationary_factor, x, pi_vec, G)))
  }
  M <- fastmatrix::kronecker.prod(matrix(pi_vec, nrow = 1L), G)

  # Center each multinomial block before applying its covariance weights.
  for (i in seq_len(s)) {
    columns <- (i - 1L) * s + seq_len(s)
    p <- x[i, ]
    block <- M[, columns, drop = FALSE]
    shifted <- block - block[, which.max(p)]
    centered <- shifted - as.numeric(shifted %*% p)
    M[, columns] <- sweep(centered, 2L, sqrt(p) / sqrt(pi_vec[i]), "*")
  }
  tcrossprod(M)
}

#' @rdname vcov_stat
#' @export
vcov_stat.default <- function(x, ...) {
  invalid_chain_input()
}

#' Confidence Intervals for Stationary Probabilities
#'
#' Compute two-sided, pointwise normal-approximation confidence intervals
#' for the stationary probabilities of a fitted finite-state Markov chain.
#'
#' @inheritParams ci_rel
#' @param vcov Optional variance override. Supply one finite nonnegative
#'   variance per state in the order of the output rows, a finite symmetric
#'   covariance matrix in the same order, or a function returning either form.
#'   The calculation uses only the diagonal of a matrix. Supply the variances
#'   on the \eqn{\sqrt{n}} asymptotic scale. To use a finite-sample covariance
#'   estimate, multiply it by [stats::nobs()] of the fitted chain. The default
#'   `NULL` uses the package variances.
#' @param x A fitted chain returned by [fit()]. The chain must have a unique stationary
#'   distribution. The package covariance also requires irreducibility.
#' @details The estimates come from [stat()]. Default standard errors use
#'   the diagonal of [vcov_stat()] divided by the number of observed
#'   transitions. For a higher-order chain, the probabilities and intervals
#'   refer to its histories.
#' @section Custom covariance:
#' A function is called as `vcov(x)`. Use the state or history order of [stat()].
#' @inheritSection ci_p Pointwise coverage
#' @return A data frame with `state`, `estimate`, `std.error`, `lower`, and
#'   `upper`. Rows follow the state or history order of [stat()].
#' @inherit vcov_stat references
#' @seealso [stat()], [vcov_stat()], [ci_state_prob()], [boot_mc()]
#' @examples
#' model <- fit(rep(c("a", "a", "b", "b", "a"), 50L))
#' ci_stat(model)
#' @export
ci_stat <- function(x, level = 0.95, vcov = NULL) {
  n <- ci_sample_size(x, level)
  if (!is.null(vcov)) {
    estimate <- stat(x)
    if (is.list(estimate)) {
      stop("Stationary intervals require a unique stationary distribution.", call. = FALSE)
    }
    variance <- ci_variances(vcov, length(estimate), NULL, x)
  } else if (is_standard_markov_chain(x) &&
             identical(class(x$P), c("StochMat", "matrix"))) {
    P <- mc_matrix(x)
    estimate <- stationary_for_covariance(P)
    variance <- diag(stationary_covariance(P, estimate))
  } else {
    variance <- diag(vcov_stat(x))
    estimate <- stat(x)
  }
  data.frame(state = names(estimate), norm_ci(estimate, variance, n, level))
}
