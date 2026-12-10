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
#'   When omitted, infer it from `m` and any character vector in `initial`.
#'   Each of those vectors must have length one or match `n`.
#' @param initial The starting state or distribution. By default (`NULL`),
#'   draw each start from `x$a`. Supply a character state name (order one)
#'   or encoded history name such as `"a-b"` (order two) for a fixed start,
#'   or one name per trajectory. A numeric probability vector specifies a
#'   common distribution from which each trajectory draws its own start.
#'   Supply one probability per state or history in [get_histories()] order,
#'   or name every probability with its state or history to allow any order.
#'   Probabilities must be finite, nonnegative, and sum to one within `1e-12`.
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
#' @srrstats {G2.0} Simulation checks scalar versus per-path lengths against
#'   the requested number of trajectories.
#' @srrstats {G2.1} Simulation checks integer-valued lengths and validates the
#'   MarkovChain and initial distribution before drawing.
#' @srrstats {G2.2} Simulation rejects matrix inputs for path lengths and path
#'   count.
#' @srrstats {G2.4a} Validated whole-number path counts and lengths are
#'   converted to integer before native simulation.
#' @srrstats {TS4.0} sim() returns an ordered factor, matrix or list of paths,
#'   depending on the request.
#' @srrstats {TS4.0b} A single simulated series is an ordered factor whose
#'   levels give the chain's original state labels.
#' @seealso [MarkovChain()], [fit()], [stat()], [logLik.MarkovChain]
#' @references
#' Norris, J. R. (1997). \emph{Markov Chains}. Cambridge University Press,
#' Section 1.1 (initial and conditional transition laws).
#' \doi{10.1017/CBO9780511810633}.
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
#' sim(5, x, n = 3, initial = c("2" = 0.75, "1" = 0.25))
#' sim(5, x, initial = rep(1 / nstates(x), nstates(x)))
#' sim(5, x, initial = stat(x))  # When the stationary distribution is unique.
#'
#' histories <- c("a-b", "b-a")
#' P2 <- matrix(c(0, 1, 1, 0), 2, dimnames = list(histories, histories))
#' x2 <- MarkovChain(c("a-b" = 1, "b-a" = 0), P2, order = 2L)
#' sim(5, x2, initial = "b-a")
#' sim(5, x2, initial = c("b-a" = 0.8, "a-b" = 0.2))
#' paths <- sim(c(4, 6), x2, initial = c("a-b", "b-a"))
#' logLik(x2, paths, by_path = TRUE)
sim <- function(m, x, n = 1, initial = NULL) {
  if (!length(m) || !is.null(dim(m)) || is.complex(m) ||
      !is_positive_integer(m)) {
    stop("`m` must contain positive integers.", call. = FALSE)
  }
  if (has_temporal_state_class(initial)) initial <- normalize_state_values(initial, "initial")
  if (missing(n)) {
    n <- if (is.character(initial)) max(length(m), length(initial)) else length(m)
  }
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
  start_prob <- x$a
  fixed <- integer()
  if (is.numeric(initial) || is.complex(initial)) {
    start_prob <- sim_start_prob(initial, labels)
  } else if (!is.null(initial)) {
    if (!is.character(initial) || !is.null(dim(initial)) || !all(initial %in% labels)) {
      stop("`initial` must contain valid state or history names in `x`, or be a probability vector.",
           call. = FALSE)
    }
    if (!length(initial) %in% c(1L, n)) {
      stop("`initial` must have length one or `n`.", call. = FALSE)
    }
    fixed <- match(initial, labels)
  }
  lengths <- rep_len(m, n)
  starts <- rep_len(fixed, n)

  native <- identical(class(x$P), c("StochMat", "matrix")) &&
    is.double(x$P) && is.double(start_prob)
  if (native) {
    history_lengths <- if (order == 1L) lengths else lengths - (order - 1L)
    paths <- .Call(C_sim_paths, x$P, history_lengths, starts, start_prob)
  }
  if (native && order == 1L) {
    if (n == 1L) {
      return(structure(paths[[1L]], levels = as.character(labels),
                       class = c("ordered", "factor")))
    }
    if (any(lengths != lengths[1L])) {
      return(lapply(paths, function(indices) labels[indices]))
    }
    return(matrix(labels[unlist(paths, use.names = FALSE)],
                  nrow = n, ncol = lengths[1L], byrow = TRUE))
  }

  histories <- chain_state_components(x)
  last_labels <- vapply(histories, function(history) history[[order]],
                        character(1))
  if (native) {
    draw_path <- function(i) {
      indices <- paths[[i]]
      c(histories[[indices[1L]]], last_labels[indices[-1L]])
    }
  } else {
    draw_path <- function(i) {
      current <- starts[i]
      if (is.na(current)) {
        current <- sample.int(length(labels), size = 1L, prob = start_prob)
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
  }

  if (n == 1L) {
    states <- unique(unlist(histories, use.names = FALSE))
    return(ordered(draw_path(1L), levels = states))
  }

  if (any(lengths != lengths[1L])) return(lapply(seq_len(n), draw_path))
  decoded <- vapply(seq_len(n), draw_path, character(lengths[1L]))
  matrix(decoded, nrow = n, ncol = lengths[1L], byrow = TRUE)
}

#' Validate and align initial probabilities to the simulation histories.
#' @noRd
sim_start_prob <- function(initial, labels) {
  if (!is_probability_numeric(initial) || !is.null(dim(initial)) ||
      length(initial) != length(labels)) {
    stop("`initial` must be a numeric vector with one probability per state or history.",
         call. = FALSE)
  }
  if (is.null(names(initial))) return(StochVec(setNames(initial, labels)))
  if (!setequal(names(initial), labels)) {
    stop("Names of `initial` must match the state or history names in `x`.", call. = FALSE)
  }
  StochVec(initial[labels])
}
