test_that("fitted chains preserve indexed inputs and count within-path transitions", {
  first <- path("a", "a", "b", "b", "a", step = 0:4)
  second <- path("b", "a", "b", step = 7:9)
  observations <- list(first = first, second = second)
  model <- fit(observations)

  expect_s3_class(model, "FittedMarkovChain")
  expect_true(is.MarkovChain(model))
  expect_true(is.FittedMarkovChain(model))
  expect_identical(model$data, observations)
  expect_identical(nobs(model), 6L)
  expect_output(methods::show(model), "Likelihood contributions: 6")
  expect_identical(stats::logLik(model), stats::logLik(model, observations))
  expect_identical(stats::logLik(model, by_path = TRUE),
                   stats::logLik(model, observations, by_path = TRUE))
  expect_identical(stats::AIC(model), stats::AIC(model, paths = observations))
  expect_identical(stats::BIC(model), stats::BIC(model, paths = observations))
  expect_error(stats::BIC(model, fit(first)), "identical training data")

  sequence <- rep(c("a", "a", "b", "b"), 5L)
  short <- sequence[1:2]
  higher <- fit(list(sequence, short), order = 2L)
  expect_identical(nobs(higher), length(sequence) - 2L)
  expect_equal(attr(stats::logLik(higher), "nobs"), nobs(higher))
  low <- fit(list(sequence, short))
  expect_identical(AIC(low, higher), AIC(low, higher, paths = low$data))
})

test_that("intervals use only the fitted training count", {
  input <- rep(c("a", "a", "b", "b"), 5L)
  model <- fit(input)
  count <- length(input) - 1L
  expect_equal(ci_p(model, k = 2L)$std.error, sqrt(diag(vcov_p(model, 2L)) / count))
  expect_equal(ci_stat(model)$std.error, sqrt(diag(vcov_stat(model)) / count))
  expect_equal(ci_avail(model, time = 2L, up = "a")$std.error,
               sqrt(vcov_avail(model, time = 2L, up = "a") / count))
  expect_equal(ci_p(model, vcov = rep(4, 4L))$std.error, rep(2 / sqrt(count), 4))
  expect_error(ci_p(model, n = 4L), "unused argument")
  expect_error(ci_p(model$P), "require a FittedMarkovChain")

  expect_true(is.matrix(predict(model, "a")))
  expect_equal(predict(model, "a", interval = TRUE),
               ci_state_prob(model, time = 1L, initial = "a"))
  expect_error(predict(model, "a", interval = TRUE, n = 4L), "Unused argument")
  expect_error(predict(model, n = 4L), "Unused argument")
  expect_error(predict(model, "a", interval = NA), "`interval` must be", fixed = TRUE)

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_equal(plot_fit(model), plot_fit(model, input))
  expect_equal(plot_fit(model, interval = TRUE),
               plot_fit(model, input, interval = TRUE))
  expect_error(plot_fit(model, interval = TRUE, n = 4L), "Unused argument")
})

test_that("missing and constrained fits retain their covariance requirements", {
  input <- path("a", "a", "b", "b", "a", "b", step = c(1:2, 5:8))
  model <- suppressMessages(fit(input))
  expect_identical(model$data, input)
  expect_identical(nobs(model), 5L)
  expect_equal(attr(stats::logLik(model), "nobs"), 5L)
  expect_error(ci_p(model), "complete-data covariance")
  expect_equal(ci_p(model, vcov = rep(1, 4L))$std.error, rep(1 / sqrt(5), 4L))

  constraints <- rbind(a = c(a = NA, b = "p"), b = c(a = "p", b = NA))
  restricted <- fit(c("a", "a", "b", "b", "a"), constraints = constraints)
  expect_identical(nobs(restricted), 4L)
  expect_error(ci_p(restricted), "unrestricted fit")
  expect_equal(ci_p(restricted, vcov = rep(1, 4L))$std.error, rep(0.5, 4L))

  fixed <- rbind(a = c(a = "1", b = "0"), b = c(a = "0", b = "1"))
  no_transitions <- fit(list("a"), constraints = fixed)
  expect_identical(nobs(no_transitions), 0L)
  expect_error(ci_p(no_transitions), "positive training transition count")
})
