# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# k-step Transition Matrix                                                  ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

#' Propagate the one-step covariance through a validated transition power.
#' @noRd
transition_power_covariance <- function(x, k, stationary) {
  s <- nstates(x)
  powers <- Ppower(x, 0:(k - 1L))
  if (all(stationary > 0) && identical(class(x), c("StochMat", "matrix")) && is.double(x)) {
    return(tcrossprod(.Call(C_power_covariance, x, stationary, powers, FALSE)))
  }
  right_powers <- lapply(rev(powers), t)

  if (any(stationary <= 0)) {
    # Preserve the nonfinite covariance from the explicit formula if a
    # stationary probability is too small to represent in double precision.
    Gamma <- transition_covariance_sparse(x, stationary)
    Mk <- matrix(0, s^2, s^2)
    for (j in seq_len(k)) {
      Mk <- Mk + fastmatrix::kronecker.prod(powers[[j]], right_powers[[j]])
    }
    return(tcrossprod(as.matrix(Mk %*% Gamma), Mk))
  }

  support <- lapply(seq_len(s), function(i) which(x[i, ] > 0))
  counts <- lengths(support)
  active <- which(counts > 1L)
  factor <- matrix(0, s^2, sum(counts[active]))
  offset <- 0L
  for (i in active) {
    destinations <- support[[i]]
    columns <- offset + seq_along(destinations)
    factor[, columns] <- pk_factor_block(powers, right_powers, i, destinations,
                                         x[i, destinations], stationary[i])
    offset <- offset + counts[i]
  }
  tcrossprod(factor)
}

#' Check and coerce a positive scalar transition horizon.
#' @noRd
validate_pk_steps <- function(k) {
  if (length(k) != 1L || !is.null(dim(k)) || !is_positive_integer(k)) {
    stop("`k` must be a single positive integer.", call. = FALSE)
  }
  as.integer(k)
}

#' Compute marginal transition power variances without forming the full covariance.
#' @noRd
pk_variances <- function(P, k, powers, stationary) {
  s <- nrow(P)
  if (k == 1L) {
    return(as.vector(vapply(seq_len(s), function(i) {
      diag(lambda_block(P[i, ], stationary[i]))
    }, numeric(s))))
  }

  if (all(stationary > 0) && identical(class(P), c("StochMat", "matrix")) && is.double(P)) {
    return(.Call(C_power_covariance, P, stationary, powers[seq_len(k)], TRUE))
  }
  right_powers <- lapply(powers[seq.int(k, 1L)], t)
  variance <- numeric(s^2)
  for (i in seq_len(s)) {
    destinations <- which(P[i, ] > 0)
    if (length(destinations) < 2L) next
    weighted <- pk_factor_block(powers, right_powers, i, destinations,
                                P[i, destinations], stationary[i])
    variance <- variance + rowSums(weighted^2)
  }
  variance
}

# Propagate one multinomial covariance factor using the corresponding columns
# of the row-wise Kronecker derivative in Proposition 4.
#' Propagate one multinomial row factor through the transition power derivative.
#' @noRd
pk_factor_block <- function(powers, right_powers, row, destinations, p, stationary) {
  gradient <- matrix(0, nrow(powers[[1L]])^2, length(destinations))
  for (j in seq_along(right_powers)) {
    left <- powers[[j]][, row, drop = FALSE]
    right <- right_powers[[j]][, destinations, drop = FALSE]
    gradient <- gradient + fastmatrix::kronecker.prod(left, right)
  }
  # Shift by the most likely destination before centering to retain rare effects.
  shifted <- gradient - gradient[, which.max(p)]
  centered <- shifted - as.numeric(shifted %*% p)
  sweep(centered, 2L, sqrt(p) / sqrt(stationary), "*")
}

#' @title Reference Implementation of the k-Step Asymptotic Covariance Matrix
#'
#' @description
#' Computes the asymptotic variance-covariance matrix of the row-wise
#' vectorized estimator of the \eqn{k}-step transition matrix \eqn{P^k} for an
#' irreducible finite-state Markov chain.
#'
#' @param x A `MarkovChain` or `StochMat` object representing an
#'   \eqn{s \times s} transition matrix \eqn{P}. The associated Markov chain
#'   must be irreducible.
#' @param k A positive integer specifying the transition step. Thus,
#'   \eqn{k = 1} corresponds to the one-step transition matrix, \eqn{k = 2}
#'   to the two-step transition matrix, and so forth.
#'
#' @details
#' Unlike [vcov_p()], which uses a matrix and Kronecker-product
#' implementation, this function follows the corresponding scalar or
#' component-wise expressions. It is used for internal testing only.
#'
#' @return A dense numeric matrix of dimension \eqn{s^2 \times s^2}
#'   containing the asymptotic variance-covariance matrix
#'   \eqn{\Sigma_{\mathbf p(k)}}, where \eqn{s} is the number of states.
#'
#' @references
#' Sadek, A., and Limnios, N. (2002).
#' \emph{Asymptotic properties for maximum likelihood estimators for reliability and failure rates of Markov chains}.
#' Communications in Statistics - Theory and Methods, 31(10), 1837--1861.
#' \doi{10.1081/STA-120014916}.
#' See Theorem 4 (p. 1847) for the component-wise covariance construction.
#'
#' @seealso [vcov_p()]
#'
#' @examples
#' P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE))
#' all.equal(markov:::vcov_pk_sl(P, k = 2L), vcov_p(P, k = 2L))
#'
#' @keywords internal
vcov_pk_sl <- function(x, k) {
  k <- validate_pk_steps(k)
  if (inherits(x, "MarkovChain")) {
    x <- validate_MarkovChain(x)$P
  } else {
    if (!inherits(x, "StochMat")) {
      invalid_chain_input()
    }
    x <- validate_StochMat(x)
  }
  method <- validated_stochmat_method(x, vcov_p_validated, vcov_p)
  Gamma <- method(x)

  if (k == 1) {
    return(Gamma)
  } else {

    # Preliminaries
    s <- nstates(x)
    Mk <- matrix(0, nrow = s ^ 2, ncol = s ^ 2)
    Pk <- Ppower(x, seq_len(k - 1L))

    for (i in 1:s) {
      for (j in 1:s) {
        for (u in 1:s) {
          for (v in 1:s) {
            n <- (i - 1) * s + j
            l <- (u - 1) * s + v
            Mk[n, l] <- 1 * (j == v) * Pk[[k - 1]][i, u] +
              1 * (i == u) * Pk[[k - 1]][v, j]
            if (k > 2L) {
              a <- 0
              for (m in 2:(k - 1)) {
                a <- a + Pk[[k - m]][i, u] * Pk[[m - 1]][v, j]
              }
              Mk[n, l] <- Mk[n, l] + a
            }
          }
        }
      }
    }

    return(Mk %*% Gamma %*% t(Mk))
  }
}
