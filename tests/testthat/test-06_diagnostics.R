expect_markov_error <- function(expr, expected) {
  condition <- expect_error(force(expr))
  expect_identical(conditionMessage(condition), expected)
}

test_that("path and chain validators identify the invalid input", {
  expect_markov_error(new_MarkovChainList(1), "`x` must be a list of valid MarkovChain objects.")
  expect_markov_error(validate_MarkovChainList(1), "`x` must be a list of valid MarkovChain objects.")
  expect_markov_error(paths(path("a", "b"), step = 1:2),
                      "`step` can only be supplied with a matrix.")
  expect_markov_error(paths(c("a", "b")),
                      "Supply a matrix, indexed paths, univariate ts series, or aligned collections.")
  malformed <- structure(list("a", "b"), class = "MarkovPath", step = 1:2)
  expect_markov_error(fit(malformed), "`as.path()` must return a path with a nonempty state vector.")
  expect_markov_error(test_const(path("a", "b", "a")),
                      "`x` must have at least two paths and three observation times.")
})

test_that("ill-scaled constraints and solver failures have distinct errors", {
  fixed <- matrix(NA_real_, 1, 2)
  relations <- list(c(constant = 1e308, p = 1), c(constant = -1e308, p = 1))
  expect_markov_error(constraint_equations(fixed, relations),
                      "The relations exceed the supported numerical range.")

  system <- list(A = matrix(c(1, 1), 1), b = 1)
  solution <- c(0, 0)
  testthat::local_mocked_bindings(nloptr = function(...) list(solution = solution),
                                  .package = "nloptr")
  expect_markov_error(maximize_linked_likelihood(system, c(0.5, 0.5), c(3, 1)),
                      "The constrained likelihood optimizer did not find a feasible solution.")
  solution <- c(0.5, 0.5)
  expect_markov_error(maximize_linked_likelihood(system, c(0.5, 0.5), c(3, 1)),
                      "The constrained likelihood optimizer did not converge.")

  testthat::local_mocked_bindings(simplex = function(...) list(solved = 0L),
                                  .package = "boot")
  system <- list(A = matrix(c(1, 0, 1), 1), b = 1)
  expect_markov_error(constraint_linear_program(system, c(1, 0, 0)),
                      "Could not solve the linear constraints to numerical accuracy.")
})

test_that("solver guardrails explain a failed stationary or exit calculation", {
  testthat::local_mocked_bindings(gth_stationary = function(P) c(1, 0), .package = "markov")
  P <- matrix(c(0.8, 0.3, 0.2, 0.7), 2)
  expect_markov_error(stationary_gth_checked(P), "Could not compute a valid stationary distribution.")
  expect_markov_error(exit_elimination(matrix(0, 1, 1), 0, 1),
                      "Exit probabilities are below numerical precision.")
})

test_that("shared and operation-specific diagnostics distinguish their causes", {
  x <- MarkovChain(c(1, 0), diag(2))
  expect_markov_error(period(x), "The chain must be irreducible to compute its period.")
  expect_markov_error(is_reversible(x), "The chain must be irreducible to test reversibility.")
  expect_markov_error(logLik(x), "Supply observed trajectories in `paths` for logLik().")
  expect_markov_error(AIC(x), "Supply observed trajectories in `paths` for AIC().")
  expect_markov_error(BIC(x), "Supply observed trajectories in `paths` for BIC().")
  expect_markov_error(avail(x, 1, 1L, initial = c(1, 0)),
                      "For avail(), supply `initial` only when `x` is a transition matrix.")
  expect_markov_error(rel(x, 1, 1L, initial = c(1, 0)),
                      "For rel(), supply `initial` only when `x` is a transition matrix.")
  expect_markov_error(StochVec(c(NA_real_, 1)), "All values must be finite and non-missing.")
  expect_markov_error(StochMat(matrix(c(1, 0, 0, Inf), 2)),
                      "All stochastic matrix entries must be finite and non-missing.")
})

test_that("warnings and messages describe the fit returned to the user", {
  warning <- expect_warning(absorbing <- fit(c("a", "b")), "as absorbing states")
  expect_identical(conditionMessage(warning),
                   "Treating states with no observed departures in `x` as absorbing states: b")
  expect_equal(absorbing$P["b", ], c(a = 0, b = 1))

  notice <- expect_message(incomplete <- fit(c("a", NA, "a")), "observed-data likelihood")
  expect_identical(conditionMessage(notice),
                   "Missing observations detected. Using the observed-data likelihood.\n")
  expect_equal(as.numeric(incomplete$P), 1)

  warning <- expect_warning(
    ambiguous <- suppressMessages(fit(list(c("a", NA, "a"), c("b", NA, "b")))),
    "effectively the same observed-data likelihood"
  )
  expect_identical(conditionMessage(warning),
                   "Distinct transition matrices have effectively the same observed-data likelihood.")
  expect_equal(unname(diag(ambiguous$P %*% ambiguous$P)), c(1, 1))
})

test_that("native guardrails distinguish malformed inputs and numerical failures", {
  P <- matrix(c(0.8, 0.3, 0.2, 0.7), 2)
  stationary <- c(0.6, 0.4)
  expect_markov_error(.Call(C_class_ids, matrix(1L)),
                      "Communicating class computation requires a nonempty square double matrix.")
  expect_markov_error(.Call(C_gth, matrix(1L)),
                      "Stationary distribution computation requires a nonempty square double matrix.")
  expect_markov_error(.Call(C_gth, diag(2)),
                      "Could not compute a valid stationary distribution: no finite elimination rate.")
  expect_markov_error(.Call(C_gth, matrix(c(1, 1, 0, 0), 2)),
                      "Could not compute a valid stationary distribution: no finite state weight.")
  expect_markov_error(.Call(C_transition_covariance, P, 0.5), "Invalid covariance inputs.")
  expect_markov_error(.Call(C_stationary_factor, P, stationary, 1),
                      "Invalid stationary covariance derivative.")
  expect_markov_error(.Call(C_power_covariance, P, stationary, list(), FALSE),
                      "Expected a list of transition powers.")
  expect_markov_error(.Call(C_power_covariance, P, stationary, list(1), FALSE),
                      "Invalid transition power.")
  expect_markov_error(.Call(C_group_pairs, 1:2, 1), "Expected equally long integer vectors of pair IDs.")
  expect_markov_error(.Call(C_exit_system, P, 1), "Invalid exit-system inputs.")
  expect_markov_error(.Call(C_exit_system, P, c(1L, 1L)), "Invalid exit-system states.")
  expect_markov_error(matrix(1:2, 1) %^% 2L,
                      "`x` must be a nonempty square numeric matrix for native exponentiation.")
  expect_markov_error(matrix(c(1, 0, 0, Inf), 2) %^% 2L,
                      "The transition-power matrix contains a nonfinite entry.")
})
