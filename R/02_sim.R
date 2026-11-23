# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Simulate Markov Chain Trajectories                                       ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

#' @title Simulate Markov Chain Trajectories
#'
#' @description Generate one or more independent sample paths from a
#' finite-state, time-homogeneous Markov chain.
#'
#' @param m A positive integer giving the number of observations in every
#'   trajectory, or a vector giving one length per trajectory. Each length
#'   includes the entire starting history and must be at least the order of `x`.
#' @param x A `MarkovChain` object.
#' @param n A single positive integer giving the number of trajectories.
#'   When omitted, infer it from the lengths of `m` and `initial`.
#'   Each supplied vector must have length one or match `n`.
#' @param initial A state name (order one) or encoded history name such as
#'   `"a-b"` (order two). Supply one name for all trajectories or one per
#'   trajectory in path order. By default, draw each start from `x$a`.
#'
#' @details
#' For a higher-order chain, simulation writes the starting history in full.
#' Each transition samples the next history from the current row of `x$P`
#' and appends its final label. Simulating multiple paths with a fixed
#' random seed gives the same draws as successive single-path calls with
#' that seed.
#'
#' @return
#' If `n = 1`, an ordered factor of length `m` with one level per original
#' state in first-appearance order across the chain's histories. For multiple
#' paths of equal length, a character matrix with one path per row. For paths
#' of unequal lengths, a list of character vectors in request order. Both
#' formats contain the original state labels and can be passed to [fit()].
#'
#' @seealso [MarkovChain()], [fit()], [stat()], [logLik.MarkovChain]
#'
#' @export
#'
#' @examples
#' P <- matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE)
#' x <- MarkovChain(a = c(0.5, 0.5), P = P)
#' set.seed(1)
#' sim(m = 5, x = x)
#' paths <- sim(m = 20, x = x, n = 10)
#' fit(paths)
#'
#' histories <- c("a-b", "b-a")
#' P2 <- matrix(c(0, 1, 1, 0), 2, dimnames = list(histories, histories))
#' x2 <- MarkovChain(c("a-b" = 1, "b-a" = 0), P2, order = 2L)
#' sim(5, x2, initial = "b-a")
#' paths <- sim(c(4, 6), x2, initial = c("a-b", "b-a"))
#' logLik(x2, paths, by_path = TRUE)
sim <- function(m, x, n = 1, initial = NULL) {
  if (!length(m) || !is.null(dim(m)) || is.complex(m) ||
      !is_positive_integer(m)) {
    stop("`m` must contain positive integers.", call. = FALSE)
  }
  if (missing(n)) n <- max(length(m), length(initial))
  if (length(n) != 1L || !is.null(dim(n)) || is.complex(n) ||
      !is_positive_integer(n)) {
    stop("`n` must be a single positive integer.", call. = FALSE)
  }
  m <- as.integer(m)
  n <- as.integer(n)
  x <- validate_MarkovChain(x)
  order <- attr(x, "order", exact = TRUE)
  if (any(m < order)) {
    stop(sprintf("Each length in `m` must be at least the chain order (%d).", order),
         call. = FALSE)
  }
  if (!length(m) %in% c(1L, n)) {
    stop("`m` must have length one or `n`.", call. = FALSE)
  }
  labels <- get_histories(x$P)
  histories <- chain_state_components(x)
  last_labels <- vapply(histories, function(history) history[[order]],
                        character(1))
  if (!is.null(initial) &&
      (!is.character(initial) || !is.null(dim(initial)) ||
       !all(initial %in% labels))) {
    stop("`initial` must contain valid state or history names in `x`.",
         call. = FALSE)
  }
  if (!is.null(initial) && !length(initial) %in% c(1L, n)) {
    stop("`initial` must have length one or `n`.", call. = FALSE)
  }
  lengths <- rep_len(m, n)
  starts <- rep_len(match(initial, labels), n)

  draw_path <- function(i) {
    current <- starts[i]
    if (is.na(current)) {
      current <- sample.int(length(labels), size = 1L, prob = x$a)
    }
    m <- lengths[i]
    path <- character(m)
    path[seq_len(order)] <- histories[[current]]
    if (m > order) {
      for (time in seq.int(order + 1L, m)) {
        current <- sample.int(length(labels), size = 1L, prob = x$P[current, ])
        path[time] <- last_labels[current]
      }
    }
    path
  }

  if (n == 1L) {
    states <- unique(unlist(histories, use.names = FALSE))
    return(ordered(draw_path(1L), levels = states))
  }

  if (any(lengths != lengths[1L])) return(lapply(seq_len(n), draw_path))
  paths <- vapply(seq_len(n), draw_path, character(lengths[1L]))
  matrix(paths, nrow = n, ncol = lengths[1L], byrow = TRUE)
}
