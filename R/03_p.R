# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Transition Probability Matrix                                             ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

#' @title Row-Wise Asymptotic Covariance Block of Transition Probabilities
#'
#' @description
#' Computes the \eqn{m \times m} covariance block
#' \deqn{
#'   \Lambda_i = \operatorname{diag}(p_{i\bullet}) -
#'   p_{i\bullet}p_{i\bullet}^{\mathsf T},
#' }
#' associated with row \eqn{i} of a finite-state Markov chain transition
#' matrix \eqn{P}. Here,
#' \eqn{p_{i\bullet} = (p_{i1}, \ldots, p_{im})^{\mathsf T}} is the vector of
#' transition probabilities from state \eqn{i}.
#'
#' @param p Numeric probability row vector \eqn{p_{i\bullet}}. Should be
#'   non-negative and sum to 1 (row of a row-stochastic transition matrix).
#' @param stationary Stationary probability of the origin state. The default
#'   of one returns the unscaled multinomial covariance.
#'
#' @details
#' This matrix is the covariance matrix of a single multinomial trial with
#' category-probability vector \eqn{p_{i\bullet}} when `stationary = 1`.
#' For a positive stationary probability \eqn{\pi_i}, it returns
#' \eqn{\Lambda_i / \pi_i}, the \eqn{i}-th diagonal block of the asymptotic
#' covariance matrix of the empirical transition-probability MLE.
#' A stationary probability that underflows to zero gives nonfinite entries.
#'
#' The \eqn{(j,k)} entry before stationary scaling is
#' \deqn{
#'   \Lambda_i(j,k)
#'   =
#'   p_{ij}\left(\delta_{jk} - p_{ik}\right),
#'   \qquad j,k = 1,\ldots,m,
#' }
#' where \eqn{\delta_{jk}} is the Kronecker delta.
#'
#' @return A numeric matrix of dimension \eqn{s \times s}, where
#' \eqn{s = \mathrm{length}(p)} is the number of states.
#'
#' @inherit vcov_p references
#' @seealso [vcov_p()]
#'
#' @keywords internal
lambda_block <- function(p, stationary = 1) {
  p <- as.numeric(p)
  # Scale before multiplying so rare products can survive division by pi.
  if (stationary > 0) p <- p / sqrt(stationary)
  block <- -tcrossprod(p)
  diag(block) <- 0
  diag(block) <- -rowSums(block)
  if (stationary <= 0) block / stationary else block
}

#' @title Asymptotic Covariance of Transition Probabilities
#'
#' @description
#' Computes the asymptotic covariance of the row-wise vectorized estimator
#' of the transition matrix \eqn{P^k} for an irreducible finite-state Markov chain.
#'
#' @param x A `MarkovChain` or `StochMat` object representing an
#'   \eqn{s \times s} row-stochastic transition matrix. The Markov chain must
#'   be irreducible.
#' @param k A single positive integer giving the number of transition steps.
#'   Defaults to `1L`.
#' @param ... Additional arguments passed to methods.
#'
#' @details
#' Let \eqn{\widehat{\mathbf P}(n)} be the empirical transition matrix
#' estimated from a trajectory of length \eqn{n}, and let
#' \eqn{\widehat{\mathbf p}(n)} be its row-wise vectorization. Under
#' irreducibility, the empirical transition matrix is strongly consistent and
#' asymptotically normal:
#' \deqn{
#'   \sqrt{n}
#'   \left\{
#'     \widehat{\mathbf p}(n) - \mathbf p
#'   \right\}
#'   \xrightarrow[n\to\infty]{d}
#'   \mathbf W_{\mathbf p},
#'   \qquad
#'   \mathbf W_{\mathbf p}
#'   \sim
#'   \mathcal N_{s^2}
#'   \left(
#'     \mathbf 0_{s^2},
#'     \Sigma_{\mathbf p}
#'   \right).
#' }
#'
#' For `k = 1`, this function calculates \eqn{\Sigma_{\mathbf p}}. Specifically,
#' if \eqn{\boldsymbol{\pi} = (\pi_1,\ldots,\pi_s)^{\mathsf T}} is the unique
#' stationary distribution, then the asymptotic covariance matrix is
#' \deqn{
#'   \Sigma_{\mathbf p}
#'   =
#'   \begin{pmatrix}
#'     \pi_1^{-1}\Lambda_1 & 0                         & \cdots & 0 \\
#'     0                   & \pi_2^{-1}\Lambda_2       & \cdots & 0 \\
#'     \vdots              & \vdots                    & \ddots & \vdots \\
#'     0                   & 0                         & \cdots &
#'       \pi_s^{-1}\Lambda_s
#'   \end{pmatrix},
#' }
#'
#' where
#' \deqn{
#'   \Lambda_i
#'   =
#'   \operatorname{diag}(p_{i\bullet})
#'   -
#'   p_{i\bullet}p_{i\bullet}^{\mathsf T}, \qquad i = 1,\ldots,s.
#' }
#'
#' For a fixed \eqn{k > 1}, the covariance of the row-wise vectorized plug-in
#' estimator on the same \eqn{\sqrt{n}} scale is
#' \deqn{M_k \Sigma_{\mathbf p} M_k^{\mathsf T}, \qquad
#'   M_k = \sum_{i=0}^{k-1} P^i \otimes (P^{k-1-i})^{\mathsf T},}
#' where \eqn{\otimes} denotes the Kronecker product. The calculation
#' propagates factors of the one-step covariance blocks through \eqn{M_k}.
#' For fitted chains, the package covariance requires a complete,
#' unrestricted fit and uses the long-trajectory asymptotic approximation.
#' @section Numerical underflow:
#' Each row's covariance block is divided by its stationary probability.
#' A stationary probability below the representable range can round to
#' zero even after the log-space retry in [stat()]. Dividing by a zero or
#' very small stationary probability can produce nonfinite covariance entries.
#'
#' @return
#' A numeric covariance matrix of dimension \eqn{s^2 \times s^2}, where
#' \eqn{s} is the number of states. Entries follow origin order, then
#' destination order within each origin. The matrix is block diagonal for
#' `k = 1`.
#'
#' @references
#' Anderson, T. W., and Goodman, L. A. (1957). Statistical inference about
#' Markov chains. \emph{The Annals of Mathematical Statistics}, 28(1), 89--110.
#' \doi{10.1214/aoms/1177707039}. See Section 5 for one long trajectory.
#'
#' Gavrilopoulos, G., Trevezas, S., and Votsi, I. (2026).
#' \emph{Matrix asymptotic calculus for plug-in maximum likelihood estimators in finite Markov chains}.
#' arXiv preprint arXiv:2607.17161v2. \url{https://arxiv.org/abs/2607.17161v2}.
#' See Theorem 1 for the row-wise transition covariance and Proposition 4
#' for the matrix differential and Kronecker representation.
#'
#' Sadek, A., and Limnios, N. (2002).
#' \emph{Asymptotic properties for maximum likelihood estimators for reliability and failure rates of Markov chains}.
#' Communications in Statistics - Theory and Methods, 31(10), 1837--1861.
#' \doi{10.1081/STA-120014916}.
#' See Proposition 1 (p. 1846) for the asymptotic covariance matrix of the
#' transition probabilities and Theorem 4 (p. 1847) for transition powers.
#'
#' @examples
#' P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE))
#' Sigma <- vcov_p(P)
#' dim(Sigma) # Four transition probabilities in row-wise order
#' vcov_p(P, k = 2L)
#' @seealso [ci_p()], [Ppower()]
#'
#' @export
vcov_p <- function(x, k = 1L, ...) {
  UseMethod("vcov_p", x)
}

#' @rdname vcov_p
#' @export
vcov_p.MarkovChain <- function(x, k = 1L, ...) {
  x <- validate_MarkovChain(x)
  method <- validated_stochmat_method(x$P, vcov_p_validated, vcov_p)
  if (missing(k)) return(method(x$P, ...))
  method(x$P, k = k, ...)
}

#' @rdname vcov_p
#' @export
vcov_p.StochMat <- function(x, k = 1L, ...) {
  vcov_p_validated(validate_StochMat(x), k = k, ...)
}

#' Compute the transition covariance for a validated matrix.
#' @noRd
vcov_p_validated <- function(x, k = 1L, ...) {
  k <- validate_pk_steps(k)
  stationary <- stationary_for_covariance(x)
  if (k > 1L) return(transition_power_covariance(x, k, stationary))
  if (identical(class(x), c("StochMat", "matrix")) && is.double(x)) {
    return(.Call(C_transition_covariance, x, stationary))
  }
  s <- nstates(x)
  covariance <- matrix(0, s^2, s^2)
  for (i in seq_len(s)) {
    indices <- (i - 1L) * s + seq_len(s)
    covariance[indices, indices] <- lambda_block(x[i, ], stationary[i])
  }
  covariance
}


#' @rdname vcov_p
#' @export
vcov_p.default <- function(x, k = 1L, ...) {
  invalid_chain_input()
}

#' Obtain stationary weights and enforce the inference domain when requested.
#' @noRd
stationary_for_covariance <- function(x, inference = TRUE) {
  if (inference && isTRUE(attr(x, "missing_fit", exact = TRUE))) {
    stop("The complete-data covariance methods require a fit without missing observations.",
         call. = FALSE)
  }
  if (inference && !is.null(attr(x, "constraint_df", exact = TRUE))) {
    stop("The existing asymptotic covariance methods require an unrestricted fit.",
         call. = FALSE)
  }
  if (!is_irreducible_validated(x)) {
    stop("The Markov Chain must be irreducible.", call. = FALSE)
  }
  stat_on_closed_class(x, get_histories(x))
}

#' Assemble the row-wise transition covariance as sparse diagonal blocks.
#' @noRd
transition_covariance_sparse <- function(x, stationary = stationary_for_covariance(x)) {
  blocks <- lapply(seq_len(nstates(x)), function(i) {
    lambda_block(x[i, ], stationary[i])
  })
  Matrix::bdiag(blocks)
}

#' Confidence Intervals for Transition Probabilities
#'
#' Compute a two-sided, pointwise normal-approximation confidence interval
#' for each entry of the fitted transition matrix raised to the power `k`.
#'
#' @param x A fitted chain returned by [fit()]. The package covariance
#'   requires an irreducible chain.
#' @inheritParams vcov_p
#' @inheritParams ci_rel
#' @param vcov Optional variance override. Supply one finite nonnegative
#'   variance per transition, a finite symmetric covariance matrix, or a
#'   function returning either form. Entries follow the order of the output
#'   rows. The calculation uses only the diagonal of a matrix. Supply the
#'   variances on the \eqn{\sqrt{n}} asymptotic scale. To use a finite-sample
#'   covariance estimate, multiply it by [stats::nobs()] of the fitted chain.
#'   The default `NULL` uses the package variances.
#'
#' @details
#' The default intervals use the diagonal of the row-wise asymptotic covariance
#' matrix from [vcov_p()]. Theorem 1, Equation (2), of Gavrilopoulos,
#' Trevezas, and Votsi (2026) gives the one-step variances, and Proposition 4,
#' Equation (26), gives the transition-power covariance. The standard errors
#' divide the square roots of the variances by \eqn{\sqrt{n}} before applying
#' the normal quantile in Remark 3.
#' The count \eqn{n} is [stats::nobs()] of the fitted chain. With incomplete
#' data it counts observed endpoint pairs.
#' The default covariance requires a complete, unrestricted fit and uses
#' the long-path asymptotic approximation. Use a covariance appropriate to
#' the sampling design or estimator when these assumptions do not apply.
#'
#' @section Custom covariance:
#' A function is called as `vcov(x)` when `k` is omitted and as `vcov(x, k)`
#' when `k` is supplied. Supply variances or covariance entries in origin
#' order, then destination order within each origin.
#'
#' @section Pointwise coverage:
#' The confidence level applies to each entry separately. Bounds may extend
#' outside \eqn{[0,1]}. A zero estimated variance gives a collapsed interval.
#' Nominal asymptotic coverage requires a positive limiting variance.
#'
#' @return A data frame with one row per transition, ordered by origin state
#'   and then by destination state in matrix order. Character columns
#'   `from` and `to` identify the states. Numeric columns `estimate`,
#'   `std.error`, `lower`, and `upper` give the plug-in probability,
#'   its estimated standard error, and its confidence limits.
#' @inherit ci_rel references
#' @seealso [vcov_p()], [Ppower()]
#'
#' @examples
#' model <- fit(rep(c("a", "a", "b", "b", "a"), 50L))
#' ci_p(model)
#' ci_p(model, k = 3L)
#' ci_p(model, vcov = vcov_p(model))
#' @export
ci_p <- function(x, k = 1L, level = 0.95, vcov = NULL) {
  n <- ci_sample_size(x, level)
  P <- mc_matrix(x)
  steps <- validate_pk_steps(k)
  use_marginals <- is.null(vcov) && identical(class(P), c("StochMat", "matrix")) &&
    is_standard_markov_chain(x)
  powers <- if (use_marginals && steps > 1L) Ppower(P, 0:steps)
  estimate <- if (steps == 1L) {
    P
  } else if (is.null(powers)) {
    Ppower(P, steps)[[1L]]
  } else {
    powers[[length(powers)]]
  }
  if (!is.null(vcov)) {
    variance <- if (missing(k)) ci_variances(vcov, length(estimate), NULL, x) else
      ci_variances(vcov, length(estimate), NULL, x, k)
    return(transition_ci(estimate, variance, n, level))
  }

  variance <- if (use_marginals) {
    pk_variances(P, steps, powers, stationary_for_covariance(P))
  } else if (missing(k)) {
    diag(vcov_p(x))
  } else {
    diag(vcov_p(x, k = k))
  }
  if (steps > 1L) {
    # Remove covariance roundoff at structural zeros and deterministic rows.
    deterministic <- estimate <= 0
    deterministic[rowSums(estimate > 0) == 1L, ] <- TRUE
    variance[as.vector(t(deterministic))] <- 0
  }
  transition_ci(estimate, variance, n, level)
}

#' Label normal intervals for row-wise transition probability estimates.
#' @noRd
transition_ci <- function(P, variance, n, level) {
  intervals <- norm_ci(as.vector(t(P)), variance, n, level)
  data.frame(from = rep(rownames(P), each = ncol(P)),
             to = rep(colnames(P), times = nrow(P)), intervals)
}
