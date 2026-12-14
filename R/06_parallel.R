#' Simulate and Estimate Markov Chain Functionals
#'
#' Simulate independent trajectories, fit a Markov chain to each trajectory,
#' and apply a function to each fit.
#'
#' @param x A `MarkovChain` object.
#' @param fun A function accepting a [FittedMarkovChain][is.FittedMarkovChain()] as argument `x`.
#' @param k A single positive integer giving the number of trajectories.
#' @param m An integer greater than the chain order giving the number of
#'   original observations per trajectory.
#' @param ... Additional arguments passed to `fun`.
#' @param n_workers A single positive integer giving the maximum number of
#'   local PSOCK workers. Set to one for sequential execution.
#'
#' @details
#' Each fit estimates the transition matrix with [fit()] at the order of
#' `x` and retains its initial distribution. A trajectory must cover all
#' states or histories in `x`. At higher orders every history must also
#' have an observed departure.
#'
#' Use [set.seed()] before calling this function for reproducible simulations
#' with a fixed worker count. Workers use the calling session's library paths.
#' For parallel execution, `fun` and its arguments must be usable in a fresh
#' R session with the package installed.
#'
#' @return The results of `fun` combined with [c()] in simulation order. For
#'   example, if each call returns a numeric vector of length `p`, the combined
#'   result has length `p * k`, with one consecutive block per trajectory.
#'   For one trajectory, the result of `fun` is returned directly.
#' @references
#' Anderson, T. W., and Goodman, L. A. (1957). Statistical inference about
#' Markov chains. \emph{The Annals of Mathematical Statistics}, 28(1), 89--110.
#' \doi{10.1214/aoms/1177707039}.
#'
#' Norris, J. R. (1997). \emph{Markov Chains}. Cambridge University Press,
#' Section 1.1 (initial and conditional transition laws).
#' \doi{10.1017/CBO9780511810633}.
#' @seealso [sim()], [fit()]
#' @export
#' @examples
#' P <- matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE)
#' x <- MarkovChain(c(1, 0), P)
#' set.seed(1)
#' fit_parallel(x, mttf, k = 4, m = 200, up = 1, n_workers = 1)
fit_parallel <- function(x, fun, k = 1e3, m = 500, ..., n_workers = 2L) {
  x <- validate_MarkovChain(x)
  fun <- match.fun(fun)
  check_integer <- function(value, name, minimum = 1L) {
    if (length(value) != 1L || !is.null(dim(value)) ||
        !is_positive_integer(value) || value < minimum) {
      stop(sprintf("`%s` must be a single integer >= %d.", name, minimum),
           call. = FALSE)
    }
  }
  check_integer(k, "k")
  check_integer(m, "m", minimum = attr(x, "order", exact = TRUE) + 1L)
  check_integer(n_workers, "n_workers")

  iterations <- seq_len(k)
  n_workers <- min(n_workers, k)
  args <- list(...)
  if (n_workers == 1L) {
    results <- lapply(iterations, estimate_trajectory, chain = x, m = m,
                      callback = fun, args = args)
  } else {
    cluster <- parallel::makeCluster(n_workers, type = "PSOCK")
    on.exit(parallel::stopCluster(cluster), add = TRUE)
    # Resolve .libPaths() on each worker so it updates that worker's library paths.
    parallel::clusterCall(cluster, eval, call(".libPaths", .libPaths()),
                          envir = baseenv())
    seed <- sample.int(.Machine$integer.max, 1L)
    parallel::clusterSetRNGStream(cluster, iseed = seed)
    results <- parallel::parLapply(cluster, iterations, estimate_trajectory,
                                   chain = x, m = m, callback = fun, args = args)
  }
  if (k == 1L) results[[1L]] else do.call(c, results)
}

#' Simulate, refit, and evaluate a functional for one parallel iteration.
#' @noRd
estimate_trajectory <- function(i, chain, m, callback, args) {
  order <- attr(chain, "order", exact = TRUE)
  fitted <- fit(sim(m, chain), order = order)
  states <- get_histories(chain$P)
  if (!all(states %in% get_histories(fitted$P))) {
    stop(sprintf("Trajectory %d omitted at least one state.", i), call. = FALSE)
  }
  model <- MarkovChain(a = chain$a, P = fitted$P[states, states, drop = FALSE],
                       order = order)
  for (name in c("ordered_state_levels", "ordered_state_direction")) {
    attr(model, name) <- attr(chain, name, exact = TRUE)
  }
  model <- new_fitted_markov_chain(model, fitted$data, stats::nobs(fitted))
  do.call(callback, c(list(x = model), args))
}
