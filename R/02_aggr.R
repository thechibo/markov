#' Aggregate Markov Chain States
#'
#' Combine a partition of the state space into a smaller Markov chain.
#'
#' @inheritParams hitting
#' @param groups A named list of nonempty character vectors of state names.
#'   Group names must be unique and nonempty. Every state must occur once.
#'   For a higher-order chain, partition its histories.
#' @param force A single logical value. If TRUE, allow approximate aggregation.
#' @param tol A single finite nonnegative absolute tolerance for comparing
#'   transition probabilities into groups.
#' @details A partition is exactly lumpable when every pair of states in
#'   a group has equal total transition probability into every destination
#'   group. aggr() checks this condition to within tol. The reduced
#'   transition probabilities average the within-group rows. For approximate
#'   aggregation they are weighted by the stationary probabilities within
#'   each group. With multiple closed classes, the stationary weights use
#'   their equally weighted stationary distributions. Groups with zero
#'   stationary mass use uniform weights.
#' @section Numerical tolerance:
#' The default `tol = sqrt(.Machine$double.eps)` is about `1.5e-8`. Groups
#' can pass the lumpability check even if their members differ on rare
#' transitions. If such differences matter, choose `tol` below the smallest
#' difference in group transition probabilities you want to detect.
#' With `tol = 0`, even differences from floating-point rounding can fail
#' the check.
#' @return aggr() returns a [StochMat()] for a StochMat input or a
#'   first-order [MarkovChain()] with the initial probabilities summed over each group
#'   for a MarkovChain input.
#' @references
#' Kemeny, J. G., and Snell, J. L. (1960). \emph{Finite Markov Chains}.
#' D. Van Nostrand, Princeton, NJ, Theorem 6.3.2 (exact lumpability).
#' \url{https://link.springer.com/book/9780387901923} (1976 reprint).
#' @examples
#' P <- StochMat(matrix(c(0.2, 0.3, 0.5,
#'                        0.4, 0.1, 0.5,
#'                        0.1, 0.2, 0.7), 3, byrow = TRUE))
#' aggr(P, list(A = c("1", "2"), B = "3"))
#'
#' # The probabilities of moving to group B are 0 from state 1 and p from state 2.
#' p <- 1e-18
#' rare <- StochMat(rbind(c(1 - p, p, 0), c(0, 1 - p, p), c(p, 0, 1 - p)))
#' groups <- list(A = c("1", "2"), B = "3")
#' aggr(rare, groups)
#' tryCatch(aggr(rare, groups, tol = p / 2), error = conditionMessage)
#' @export
aggr <- function(x, groups, force = FALSE, tol = sqrt(.Machine$double.eps)) {
  has_initial <- inherits(x, "MarkovChain")
  if (has_initial) x <- validate_MarkovChain(x)
  P <- if (has_initial) x$P else mc_matrix(x)
  if (!is.logical(force) || length(force) != 1L ||
      !is.null(dim(force)) || is.na(force)) {
    stop("'force' must be TRUE or FALSE.", call. = FALSE)
  }
  validate_aggr_groups(groups, rownames(P))
  validate_mc_tolerance(tol)
  # Each block total is a sum of nonnegative entries of a validated stochastic row.
  totals <- block_totals(P, groups)
  lumpable <- equal_group_rows(totals, groups, tol)
  if (!lumpable && !force) {
    stop("The partition is not lumpable. Use 'force = TRUE' to approximate.",
         call. = FALSE)
  }

  weights <- setNames(rep(1, nrow(P)), rownames(P))
  if (!lumpable) {
    stationary <- stat_validated(P)
    weights[] <- if (is.list(stationary)) Reduce("+", stationary) else stationary
  }
  reduced <- t(vapply(groups, function(states) {
    block <- totals[states, , drop = FALSE]
    weight <- weights[states]
    if (!any(weight > 0)) return(colMeans(block))
    as.numeric((weight / sum(weight)) %*% block)
  }, numeric(length(groups))))
  # vapply simplifies to a vector for a partition with just one group.
  dimnames(reduced) <- list(names(groups), names(groups))
  if (has_initial) {
    initial <- vapply(groups, function(states) sum(x$a[states]), numeric(1))
    return(MarkovChain(initial, reduced))
  }
  StochMat(reduced)
}

#' Check that named groups partition the available states exactly once.
#' @noRd
validate_aggr_groups <- function(groups, states) {
  labels <- names(groups)
  if (!is.list(groups) || !is.null(dim(groups)) || !length(groups) ||
      is.null(labels) || anyNA(labels) || any(!nzchar(labels)) ||
      anyDuplicated(labels)) {
    stop("'groups' must be a nonempty list with distinct group names.",
         call. = FALSE)
  }
  members <- lapply(groups, select_mc_states, available = states,
                    arg = "groups", allow_null = FALSE)
  members <- unlist(members, use.names = FALSE)
  if (anyDuplicated(members) || length(members) != length(states)) {
    stop("'groups' must partition the state space exactly.", call. = FALSE)
  }
  invisible(NULL)
}

#' Sum each transition row over the destination groups.
#' @noRd
block_totals <- function(P, groups) {
  totals <- vapply(groups, function(states) {
    rowSums(P[, states, drop = FALSE])
  }, numeric(nrow(P)))
  matrix(totals, nrow(P), length(groups),
         dimnames = list(rownames(P), names(groups)))
}

#' Check whether within-group rows agree on all group probabilities within tolerance.
#' @noRd
equal_group_rows <- function(totals, groups, tol) {
  all(vapply(groups, function(states) {
    block <- totals[states, , drop = FALSE]
    all(apply(block, 2L, function(column) diff(range(column))) <= tol)
  }, logical(1)))
}

