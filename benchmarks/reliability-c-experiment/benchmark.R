args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript benchmark.R /path/to/reliability.dll")
dll <- dyn.load(args[1L])
symbol <- getNativeSymbolInfo("reliability_variance", PACKAGE = dll)

library(markov)
internals <- asNamespace("markov")
vcov_rel_c <- function(x, time, up, components = FALSE) {
  x <- internals$validate_MarkovChain(x)
  internals$validate_rel_time(time, scalar = TRUE)
  states <- internals$get_histories(x$P)
  up <- internals$validate_avail_up(up, states)
  stationary <- internals$stationary_for_covariance(x$P)
  .Call(symbol, x$P, as.numeric(x$a), as.numeric(stationary),
        match(up, states), as.integer(time), components)
}

make_chain <- function(p, a) {
  states <- sprintf("s%03d", seq_len(nrow(p)))
  dimnames(p) <- list(states, states)
  MarkovChain(setNames(a, states), p)
}

machine <- make_chain(matrix(c(.35, .45, .20, .40, .25, .35, .35, .20, .45),
                             3L, byrow = TRUE), c(.5, .3, .2))
exchangeable <- make_chain(.90 * diag(7L) + .10 / 7, rep(1 / 7, 7L))
set.seed(18273)
dense_p <- matrix(sample(1:7, 16L^2, replace = TRUE), 16L) / 256
diag(dense_p) <- 0
diag(dense_p) <- 1 - rowSums(dense_p)
dense <- make_chain(dense_p, rev(seq_len(16L)) / sum(seq_len(16L)))

i <- seq_len(16L)
ring_p <- diag(.5, 16L)
ring_p[cbind(i, i %% 16L + 1L)] <- .375
ring_p[cbind(i, (i - 2L) %% 16L + 1L)] <- .125
ring <- make_chain(ring_p, rep(1 / 16, 16L))
up_sets <- list(seq_len(2L), seq_len(5L), seq_len(12L), c(1:5, 8:10))
chains <- list(machine, exchangeable, dense, ring)
labels <- c("Repairable machine", "Dense 7-state", "Dense 16-state", "Sparse 16-state ring")

# Complex-step differentiation of survival, with a balance solve and
# pairwise variance of the gradient under each multinomial row.
complex_variance <- function(x, time, up) {
  p <- matrix(as.numeric(x$P), nrow(x$P))
  n <- nrow(p)
  balance <- t(p) - diag(n)
  balance[n, ] <- 1
  stationary <- solve(balance, c(rep(0, n - 1L), 1))
  q <- p[up, up, drop = FALSE]
  gradient <- matrix(0, n, n)
  epsilon <- 1e-20
  for (i in seq_along(up)) {
    for (j in seq_along(up)) {
      perturbed <- q
      perturbed[i, j] <- perturbed[i, j] + epsilon * 1i
      survival <- as.numeric(x$a[up])
      for (h in seq_len(time)) survival <- survival %*% perturbed
      gradient[up[i], up[j]] <- Im(sum(survival)) / epsilon
    }
  }
  sum(vapply(up, function(i) {
    differences <- outer(gradient[i, ], gradient[i, ], "-")
    sum(outer(p[i, ], p[i, ]) * differences^2) / (2 * stationary[i])
  }, numeric(1)))
}

check_variances <- function(values, expected, label, rtol = 1e-10, atol = 0) {
  if (!all(is.finite(values)) || any(values < 0) ||
      any(abs(values - expected) > atol + rtol * abs(expected))) {
    stop(label, " failed. Expected ", format(expected, digits = 16),
         " and received ", paste(format(values, digits = 16), collapse = ", "))
  }
}

variants <- function(x, time, up) {
  list(
    gtv_r = function() vcov_rel(x, time, up),
    gtv_c = function() vcov_rel_c(x, time, up),
    sl_r = function() markov:::vcov_rel_sl(x, time, up),
    sl_c = function() vcov_rel_c(x, time, up, components = TRUE)
  )
}

for (case in list(list(0L, 1:2), list(3L, integer()), list(3L, 1:3))) {
  check_variances(vapply(variants(machine, case[[1L]], case[[2L]]), function(f) f(), 0.0),
                  0, "Degenerate variance")
}
one_step <- complex_variance(machine, 1L, c(1L, 3L))
check_variances(
  vapply(variants(machine, 1L, c("s003", "s001", "s003")), function(f) f(), 0.0),
  one_step, "One-step variance with reordered, repeated named states"
)

near <- make_chain(matrix(c(1 - 1e-9, 1e-9, 2e-9, 1 - 2e-9), 2L, byrow = TRUE),
                   c(.4, .6))
near_expected <- (.4 * 32L * (1 - 1e-9)^31)^2 * (1 - 1e-9) * 1e-9 / (2 / 3)
check_variances(vapply(variants(near, 32L, 1L), function(f) f(), 0.0),
                near_expected, "Nearly reducible two-state chain")

repetitions <- 40L
methods <- c("Matrix R", "Matrix C", "Componentwise R", "Componentwise C")
set.seed(68419)
results <- list()
raw <- list()
for (i in seq_along(chains)) {
  for (time in c(3L, 12L)) {
    x <- chains[[i]]
    up <- up_sets[[i]]
    calls <- variants(x, time, up)
    values <- vapply(calls, function(f) f(), 0.0)
    expected <- complex_variance(x, time, up)
    check_variances(values, expected, paste(labels[i], time))
    # The checked calls above also warm up the four implementations.
    expressions <- setNames(lapply(names(calls), function(id) {
      substitute(calls[[key]](), list(key = id))
    }), methods)
    gc()
    measured <- microbenchmark::microbenchmark(list = expressions, times = repetitions)
    stopifnot(all(table(measured$expr) == repetitions), all(measured$time > 0))
    times <- split(measured$time / 1e6, measured$expr)[methods]
    stats <- t(vapply(times, quantile, numeric(3), probs = c(.25, .5, .75)))
    results[[length(results) + 1L]] <- data.frame(
      chain = labels[i], states = nrow(x$P), operational = length(up), step = time,
      method = methods, median_ms = stats[, 2L], p25_ms = stats[, 1L],
      p75_ms = stats[, 3L], variance = unname(values),
      reference = expected, row.names = NULL
    )
    raw[[length(raw) + 1L]] <- data.frame(
      chain = labels[i], step = time, method = measured$expr,
      elapsed_ns = measured$time
    )
    cat("Completed", labels[i], "at step", time, "\n")
  }
}
results <- do.call(rbind, results)
stopifnot(nrow(results) == 32L)
write.csv(results, "timings.csv", row.names = FALSE)
write.csv(do.call(rbind, raw), "raw-timings.csv", row.names = FALSE)
writeLines(c(sprintf("Run time (UTC): %s", format(Sys.time(), tz = "UTC", usetz = TRUE)),
             sprintf("Processor: %s", Sys.getenv("PROCESSOR_IDENTIFIER")),
             sprintf("Repetitions per method and case: %d", repetitions),
             sprintf("microbenchmark: %s", packageVersion("microbenchmark")),
             capture.output(sessionInfo())), "session.txt")
print(results[c("chain", "step", "method", "median_ms")], row.names = FALSE)
