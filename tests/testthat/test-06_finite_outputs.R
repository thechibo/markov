test_that("matrix summaries reject missing entries before calculating a range", {
  for (bad in c(NA_real_, NaN, Inf, -Inf)) {
    P <- matrix(c(1, 0, 0, bad), 2)
    expect_error(StochMat(P), "All stochastic matrix entries must be finite and non-missing.",
                 fixed = TRUE)
  }
  P <- StochMat(diag(2))
  P[1, 1] <- NA_real_
  expect_error(stat(P), "All stochastic matrix entries must be finite and non-missing.",
               fixed = TRUE)
})

test_that("bootstrap summaries use only finite draws and flag insufficient data", {
  result <- list(t0 = c(2, 4, NA_real_),
                 t = cbind(c(1, 3, NA, NaN, Inf, -Inf),
                           c(4, rep(NA_real_, 5)), rep(NA_real_, 6)))
  labels <- data.frame(statistic = c("well estimated", "one draw", "no draws"))
  summary <- boot_mc_intervals(result, labels, c("percentile", "normal"), 0.9, NULL)
  expect_equal(summary$boot_mean, c(2, 2, 4, 4, NA, NA))
  expect_equal(summary$std.error, c(sqrt(2), sqrt(2), rep(NA_real_, 4L)))
  expect_equal(summary$lower[1:2], c(1.1, 2 - qnorm(0.95) * sqrt(2)))
  expect_equal(summary$upper[1:2], c(2.9, 2 + qnorm(0.95) * sqrt(2)))
  expect_true(all(is.na(summary$lower[3:6])))
  expect_true(all(is.na(summary$upper[3:6])))
})

test_that("estimation and finite-state operations return finite numerical values", {
  observations <- rep(c("a", "a", "b", "b", "a", "b"), 20)
  x <- fit(observations)
  P <- x$P
  absorbing <- StochMat(matrix(c(0.7, 0, 0.3, 1), 2))
  outputs <- list(
    initial = x$a, transition = x$P, counts = trans_counts(observations),
    likelihood = as.numeric(logLik(x, observations)),
    aic = AIC(x, paths = observations), bic = BIC(x, paths = observations),
    order_scores = as.matrix(select_order(observations, max_order = 1L)$scores),
    aggregation = aggr(P, list(all = c("a", "b"))),
    eigen = unlist(Pdecomp(P)), powers = unlist(Ppower(P, 0:4)),
    stationary = stat(x), stationary_class = stat_on_class(P, c("a", "b")),
    period = period(x), mixing = mix_time(x), recurrence = rec_mean(x),
    accessible = is_accessible(x, "a", "b"),
    before = hit_before(x, to = "a", before = "b"),
    hitting_probability = hit_prob(x, to = "a"),
    hitting_time = hit_mean(x, to = "b"),
    first_hit = hit_at(x, time = 3L, to = "b"),
    visits = visits_mean(x, time = 3L), reward = reward_mean(x, 3L, c(1, 2)),
    absorption_probability = abs_prob(absorbing), absorption_time = abs_mean(absorbing),
    exit_system = solve_exit(P, "a"), edges = trans_edges(x)$prob,
    occupancy = state_prob(x, c(0L, 3L)), forecast = predict(x, "a")
  )
  for (name in names(outputs)) {
    expect_true(length(outputs[[name]]) > 0L && all(is.finite(outputs[[name]])),
                info = name)
  }
})

test_that("well-defined reliability and inference results contain finite values", {
  observations <- rep(c("a", "a", "b", "b", "a", "b"), 20)
  x <- fit(observations)
  P <- x$P
  by_time <- c("avail", "bmpf", "dssc", "dtiht", "ftp", "main", "rel", "rgf")
  outputs <- lapply(by_time, function(name) {
    estimate <- get(name)(x, 2L, "a")
    variance <- get(paste0("vcov_", name))(x, 2L, "a")
    c(estimate, variance)
  })
  names(outputs) <- by_time
  outputs <- c(outputs, list(
    stationary_availability = savail(x, "a"), availability_variance = vcov_savail(x, "a"),
    mttf = mttf(x, "a"), mttr = mttr(x, "a"),
    mttf_variance = var_mttf(x, "a"), mttr_variance = var_mttr(x, "a"),
    transition_covariance = vcov_p(x), power_covariance = vcov_p(x, 3L),
    stationary_covariance = vcov_stat(x),
    transition_intervals = ci_p(ci_fixture(P, 100))$std.error,
    power_intervals = ci_p(ci_fixture(P, 100), 3L)$std.error,
    stationary_intervals = ci_stat(ci_fixture(P, 100))$std.error
  ))
  for (name in names(outputs)) {
    expect_true(length(outputs[[name]]) > 0L && all(is.finite(outputs[[name]])),
                info = name)
  }

  balanced <- as.matrix(expand.grid(rep(list(c("a", "b")), 3L),
                                    stringsAsFactors = FALSE))
  balanced <- balanced[rep(seq_len(nrow(balanced)), each = 20L), ]
  set.seed(241)
  tests <- list(test_prob(observations, c("a", "b"), 0.5),
                test_const(balanced),
                test_homog(list(balanced, balanced)),
                test_order(balanced),
                test_sojourn(observations, "a", R = 10L))
  for (result in tests) {
    expect_true(all(is.finite(c(result$statistic, result$parameter, result$p.value))))
  }

  result <- boot_mc(observations, R = 10L, type = c("normal", "basic", "percentile"))
  numerical <- vapply(result$summary, is.numeric, logical(1))
  expect_true(all(is.finite(result$boot$t)))
  expect_true(all(is.finite(as.matrix(result$summary[, numerical]))))
})
