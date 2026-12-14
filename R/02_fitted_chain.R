#' Fitted Discrete-Time Markov Chains
#'
#' [fit()] returns a `FittedMarkovChain`, a subclass of [MarkovChain()].
#'
#' @param x An object to test for membership in the fitted chain class.
#' @param object A `FittedMarkovChain` returned by [fit()].
#' @param ... Unused.
#' @details A fitted chain has components `a` (initial probabilities),
#'   `P` (transition probabilities), and `data` (the original input to
#'   [fit()]). The retained input preserves path boundaries, indices, and
#'   missing observations. The data are included when the fitted object is
#'   saved or shared. Construct a plain [MarkovChain()] from the fitted
#'   probabilities and order to share the chain without the training paths.
#'
#'   For complete observations, the number of likelihood contributions is the
#'   total number of within-path transitions after conditioning on the initial
#'   history of each path. At order \eqn{r}, a path of length \eqn{L} contributes
#'   \eqn{L - r}. For incomplete observations, each pair of successive
#'   observed endpoints in a path counts once, regardless of its step gap.
#'   [ci_p()] and related interval functions use this count. It
#'   does not change the assumptions of the covariance estimator.
#' @return `is.FittedMarkovChain()` returns a single logical value.
#'   [stats::nobs()] returns the number of likelihood contributions as a
#'   scalar.
#' @seealso [fit()], [MarkovChain()], [logLik.MarkovChain()], [ci_p()]
#' @aliases FittedMarkovChain
#' @examples
#' recorded <- path("a", "a", "b", "b", "a", step = 0:4)
#' model <- fit(recorded)
#' is.FittedMarkovChain(model)
#' model$data$step
#' nobs(model)
#' ci_p(model)
#' @export
is.FittedMarkovChain <- function(x) {
  inherits(x, "FittedMarkovChain") && is.MarkovChain(x)
}

#' @rdname is.FittedMarkovChain
#' @importFrom stats nobs
#' @export
nobs.FittedMarkovChain <- function(object, ...) {
  attr(object, "nobs", exact = TRUE)
}

#' Store training data and the conditional likelihood size with a chain.
#' @noRd
new_fitted_markov_chain <- function(model, data, nobs) {
  model$data <- data
  attr(model, "nobs") <- nobs
  class(model) <- c("FittedMarkovChain", class(model))
  model
}

#' Resolve retained paths when an operation defaults to the training data.
#' @noRd
fitted_chain_data <- function(x, caller) {
  if (!inherits(x, "FittedMarkovChain")) {
    stop(sprintf("Supply observed trajectories in `paths` for %s().", caller),
         call. = FALSE)
  }
  x[["data"]]
}
