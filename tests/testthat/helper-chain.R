chain_parameters <- function(x) x[c("a", "P")]

# Attach a fixed training count to a known matrix for numerical tests that
# isolate interval arithmetic from the estimation of the transition law.
ci_fixture <- function(x, count) {
  if (!inherits(x, "MarkovChain")) {
    order <- attr(x, "order", exact = TRUE)
    x <- StochMat(x)
    a <- setNames(rep(1 / nrow(x), nrow(x)), rownames(x))
    x <- MarkovChain(a, x, order = if (is.null(order)) 1L else order)
  }
  new_fitted_markov_chain(x, rep(names(x$a)[1L], count + attr(x, "order")), count)
}
