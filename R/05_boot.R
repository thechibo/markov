#' Bootstrap Confidence Intervals for a Markov Chain
#'
#' Estimate uncertainty in transition probabilities or other statistics of a
#' finite, time-homogeneous Markov chain using [boot::boot()].
#'
#' @param x One observed trajectory, a matrix with one independent trajectory
#'   per row, or a list of independent trajectories of possibly unequal
#'   lengths, as in [fit()].
#' @param statistic `NULL` to estimate every transition probability, or a
#'   deterministic function of one fitted `MarkovChain` returning a numeric
#'   vector of fixed length. A named result must use unique, nonempty names;
#'   replicate vectors are aligned to the names from the original fit.
#'   Return `NA` for an undefined component. Errors in the function propagate.
#' @param R A single integer of at least two giving the number of replicates.
#' @param sim Resampling method: `"parametric"` (default), `"multinomial"`,
#'   or `"ordinary"`.
#' @param initial Starting rule for parametric resampling. `"realized"`
#'   (default) reuses the observed starting state or history of each path.
#'   `"uniform"` draws uniformly over the fitted states or histories, and
#'   `"stationary"` draws from the unique stationary distribution of the fit.
#'   A numeric probability vector supplies a common distribution, in fitted
#'   history order or named with all fitted histories, as in [sim()]. Omit
#'   this argument for `"multinomial"` and `"ordinary"`.
#' @param type One or more interval methods: `"percentile"` (default),
#'   `"basic"`, or `"normal"`.
#' @param level A single confidence level strictly between zero and one.
#' @param vcov Optional variance override for `type = "normal"`. Supply a
#'   vector of variances, a covariance matrix, or a function called as
#'   `vcov(boot)`, where `boot` is the resampling result returned in the
#'   `boot` component. Use
#'   the order of `boot$t0` and the estimator's variance scale. Normal
#'   bootstrap intervals use the square root without dividing by the
#'   number of transitions or replicates. The default `NULL` uses the
#'   empirical bootstrap standard error.
#' @param order A single positive integer giving the fixed Markov order.
#' @param states Optional common alphabet, as in [fit()].
#' @param parallel,ncpus Parallel mode (`"no"`, `"multicore"`, or `"snow"`)
#'   and positive integer worker count passed to [boot::boot()]. Defaults to
#'   sequential execution. Use [set.seed()] before calling for reproducibility.
#' @param constraints Optional named character matrix of transition constraints,
#'   as in [fit()]. The original fit and every replicate use the same matrix.
#'
#' @details Counts are pooled across paths with path boundaries preserved.
#'   All replicates use the same order and state or history labels as the
#'   original fit. Without constraints, the estimate divides each transition
#'   count by the number of departures from its state or history.
#'
#'   - `"parametric"` simulates one replacement path for each observed path
#'     from the original-data fit, using the original lengths and the chosen
#'     starting rule, then refits the chain. This is the plug-in procedure
#'     studied by Kulperger and Prakasa Rao (1989) and Fuh (1989, Section 2.3).
#'   - `"multinomial"` fixes the original number of departures from each
#'     history and independently redraws destination counts from that row's
#'     fitted multinomial distribution (Basawa et al., 1990).
#'   - `"ordinary"` samples whole paths with replacement, then refits on the
#'     pooled within-path counts. It requires at least two independent,
#'     exchangeable paths and resamples their starts and lengths together.
#'     This applies Efron's ordinary bootstrap at the trajectory level.
#'
#'   For custom statistics, the fitted chain's initial distribution is the
#'   empirical distribution of the starts in the corresponding dataset.
#'   The multinomial method uses the original empirical initial distribution.
#'   For unrestricted fits, parametric resampling and custom statistics require
#'   every fitted state or history to have at least one original departure.
#'   In a replicate with an unrestricted fit, a row with no departures is `NA`.
#'   The default statistic
#'   retains the estimates in the other rows. A custom statistic receives
#'   only complete fits, with `NA` recorded for every component if any row
#'   cannot be fitted. Intervals use finite replicates and require at least
#'   two per component and a finite original-data estimate. A warning reports
#'   the number of replicates with any non-finite component. No smoothing is
#'   applied, so a fitted zero cannot
#'   generate a positive count under model-based resampling.
#'
#'   With `constraints`, the parametric and multinomial methods sample from
#'   the constrained transition matrix. All three methods refit using the same
#'   constraints. A row with no departures is estimable if the constraints and
#'   other observations identify it. A replicate with multiple maximizers
#'   contributes `NA` for every component. Numerical solver errors propagate.
#'   Binding constraints at the true parameter can change the sampling law,
#'   so the usual bootstrap interval coverage need not hold on a boundary.
#'
#'   With \eqn{\alpha=1-\mathrm{level}} and bootstrap quantiles \eqn{q_L,q_U}
#'   at \eqn{\alpha/2} and \eqn{1-\alpha/2}, the percentile interval is
#'   \eqn{[q_L,q_U]}, and the basic interval is
#'   \eqn{[2\hat\theta-q_U,2\hat\theta-q_L]}. Quantiles use R's type 7.
#'   The normal interval is centered on the bootstrap mean and uses the
#'   normal critical value times the bootstrap standard deviation. The
#'   reported point estimate is always the original-data estimate. Intervals
#'   are pointwise and approximate. Basic and normal bounds are reported on
#'   their calculated scale and can extend beyond the parameter space.
#'
#' @return A list with `summary`, a data frame giving the statistic label
#'   (or `from` and `to`), interval `type`, `estimate`, `boot_mean`,
#'   `std.error`, `lower`, and `upper` for each component and
#'   interval type. `boot` is the underlying [boot::boot()] result with
#'   the original statistic in `t0` and one row per replicate in `t`.
#'   `sim` records the Markov resampling method, and `level` the confidence
#'   level. The Markov summaries implement the interval formulas above.
#' @references
#' Efron, B. (1979). Bootstrap methods: Another look at the jackknife.
#' \emph{The Annals of Statistics}, 7(1), 1--26. \doi{10.1214/aos/1176344552}.
#'
#' Kulperger, R. J., and Prakasa Rao, B. L. S. (1989). Bootstrapping a finite
#' state Markov chain. \emph{Sankhya, Series A}, 51(2), 178--191.
#' \url{https://www.jstor.org/stable/25050735}.
#'
#' Fuh, C.-D. (1989). \emph{The Bootstrap Method for Markov Chains}.
#' PhD dissertation, Iowa State University, 9038.
#' \doi{10.31274/RTD-180813-11210}.
#'
#' Basawa, I. V., Green, T. A., McCormick, W. P., and Taylor, R. L. (1990).
#' Asymptotic bootstrap validity for finite Markov chains.
#' \emph{Communications in Statistics: Theory and Methods}, 19(4), 1493--1510.
#' \doi{10.1080/03610929008830275}.
#'
#' Andreou, P. (2023). \emph{The Bootstrap Method for Discrete-Time Markov
#' Chains and Applications}. MSc thesis, National and Kapodistrian University
#' of Athens, Section 3.1. \url{https://pergamos.lib.uoa.gr/uoa/dl/object/3332508/file.pdf}.
#'
#' Canty, A., and Ripley, B. (2025). \emph{boot: Bootstrap Functions}.
#' R package. \doi{10.32614/CRAN.package.boot}.
#'
#' Davison, A. C., and Hinkley, D. V. (1997).
#' \emph{Bootstrap Methods and Their Application}. Cambridge University Press,
#' Chapter 5. \doi{10.1017/CBO9780511802843}.
#' @seealso [fit()], [sim()], [trans_counts()], [ci_p()], [ci_stat()],
#'   [ci_state_prob()], [boot::boot.ci()]
#' @examples
#' x <- rep(c("a", "a", "b", "a", "b", "b"), 25)
#' set.seed(34)
#' boot_mc(x, R = 30, initial = c(a = 0.25, b = 0.75))$summary
#' boot_mc(x, R = 30, sim = "multinomial", type = c("basic", "normal"))$summary
#'
#' paths <- sim(c(120L, 135L, 150L), fit(x))
#' boot_mc(paths, statistic = function(mc) c(p_ab = mc$P["a", "b"]),
#'         R = 30, sim = "ordinary")$summary
#'
#' constraints <- rbind(a = c(a = NA, b = "p"), b = c(a = "p", b = NA))
#' boot_mc(x, R = 20, constraints = constraints)$summary
#' @export
boot_mc <- function(x, statistic = NULL, R = 999L,
                    sim = c("parametric", "multinomial", "ordinary"),
                    initial = "realized", type = "percentile", level = 0.95,
                    order = 1L, states = NULL,
                    parallel = c("no", "multicore", "snow"), ncpus = 1L,
                    constraints = NULL, vcov = NULL) {
  sim <- match.arg(sim)
  type <- unique(match.arg(type, c("percentile", "basic", "normal"), several.ok = TRUE))
  parallel <- match.arg(parallel)
  if (!is.null(vcov) && !"normal" %in% type) {
    stop('`vcov` requires `type = "normal"` for bootstrap intervals.', call. = FALSE)
  }
  order <- validate_chain_order(order)
  if (length(R) != 1L || !is.null(dim(R)) || is.complex(R) ||
      !is_positive_integer(R) || R < 2L) {
    stop("`R` must be a single integer of at least two.", call. = FALSE)
  }
  if (length(ncpus) != 1L || !is.null(dim(ncpus)) || is.complex(ncpus) ||
      !is_positive_integer(ncpus)) {
    stop("`ncpus` must be a single positive integer.", call. = FALSE)
  }
  if (!is_plain_numeric(level) || length(level) != 1L ||
      !is.null(dim(level)) || !is.finite(level) || level <= 0 || level >= 1) {
    stop("`level` must be a single number strictly between zero and one.", call. = FALSE)
  }
  if (sim != "parametric" && !missing(initial)) {
    stop("`initial` applies only to parametric resampling.", call. = FALSE)
  }
  if (!is.null(statistic)) statistic <- match.fun(statistic)

  if (!is.null(constraints)) {
    validate_constraint_matrix(constraints)
    if (is.null(states)) states <- colnames(constraints)
  }
  paths <- transition_paths(x, states, order)
  spec <- if (!is.null(constraints)) transition_constraint_spec(paths, states, order, constraints)
  histories <- if (is.null(spec)) paths$states else spec$histories
  indices <- boot_mc_indices(paths, histories)
  if (is.null(spec) && !length(indices$edge)) {
    stop("At least one observed transition is required.", call. = FALSE)
  }
  if (sim == "ordinary" && length(indices$start) < 2L) {
    stop("Ordinary resampling requires at least two independent paths.", call. = FALSE)
  }
  data <- boot_mc_counts(indices$edge, indices$start, histories)
  if (is.null(spec)) {
    P <- boot_mc_matrix(data)
    model <- NULL
    if (sim == "parametric" || !is.null(statistic)) {
      if (anyNA(P)) {
        stop("Every fitted state or history needs an observed departure for parametric resampling or a custom statistic.",
             call. = FALSE)
      }
      model <- boot_mc_model(data, P, order)
    }
  } else {
    model <- boot_mc_constrained_model(data, order, spec)
    P <- model$P
  }

  if (!is.null(spec) || !is.null(statistic)) {
    refit <- boot_mc_refitter(data, model, order, spec)
  }
  if (is.null(statistic)) {
    evaluate <- if (is.null(spec)) {
      function(d) as.vector(t(boot_mc_matrix(d)))
    } else {
      function(d) {
        fitted <- refit(d)
        if (is.null(fitted)) return(rep(NA_real_, length(P)))
        as.vector(t(fitted$P))
      }
    }
    labels <- data.frame(from = rep(histories, each = length(histories)),
                         to = rep(histories, times = length(histories)))
    component_names <- make.unique(paste(labels$from, labels$to, sep = " -> "))
  } else {
    evaluate <- boot_mc_statistic(statistic, data, model, refit)
    component_names <- names(evaluate(data))
    labels <- data.frame(statistic = component_names)
  }

  if (sim == "ordinary") {
    ids <- seq_along(indices$start)
    edges <- split(indices$edge, factor(rep.int(ids, paths$widths - 1L), levels = ids))
    by_path <- function(unit, i) {
      units <- unit[i]
      evaluate(boot_mc_counts(unlist(edges[units], use.names = FALSE),
                              indices$start[units], histories))
    }
    result <- boot::boot(ids, by_path, R, sim = "ordinary", parallel = parallel, ncpus = ncpus)
  } else {
    if (sim == "parametric") {
      starts <- boot_mc_starts(initial, model, histories[indices$start])
      settings <- list(model = model, initial = starts, sizes = paths$widths + (order - 1L),
                       order = order, histories = histories)
      generator <- boot_mc_simulate
    } else {
      settings <- P
      generator <- boot_mc_multinomial
    }
    result <- boot::boot(data, evaluate, R, sim = "parametric", ran.gen = generator,
                         mle = settings, parallel = parallel, ncpus = ncpus)
  }
  names(result$t0) <- colnames(result$t) <- component_names
  incomplete <- sum(rowSums(!is.finite(result$t)) > 0L)
  if (incomplete > 0L) {
    warning(sprintf("%d of %d bootstrap replicates had at least one unestimable component.",
                    incomplete, R), call. = FALSE)
  }
  variance <- ci_variances(vcov, length(result$t0), NULL, result)
  list(summary = boot_mc_intervals(result, labels, type, level, variance), boot = result,
       sim = sim, level = level)
}

#' Index observed transitions and starts in the bootstrap history order.
#' @noRd
boot_mc_indices <- function(paths, histories) {
  ids <- match(paths$states, histories)[paths$ids]
  list(edge = ids[paths$from] + length(histories) * (ids[paths$to] - 1),
       start = ids[paths$first])
}

#' Tabulate bootstrap transitions and append starting-history counts.
#' @noRd
boot_mc_counts <- function(edge, start, histories) {
  k <- length(histories)
  # The last column records starting-history counts for the empirical initial law.
  matrix(c(tabulate(edge, k * k), tabulate(start, k)), nrow = k,
         dimnames = list(histories, make.unique(c(histories, ".initial"))))
}

#' Normalize bootstrap counts, leaving rows with no departures undefined.
#' @noRd
boot_mc_matrix <- function(data) {
  counts <- data[, seq_len(nrow(data)), drop = FALSE]
  totals <- rowSums(counts)
  counts / replace(totals, totals == 0, NA_real_)
}

#' Construct the bootstrap chain with empirical initial probabilities.
#' @noRd
boot_mc_model <- function(data, P, order) {
  starts <- data[, ncol(data)]
  initial <- setNames(starts / sum(starts), rownames(data))
  MarkovChain(initial, P, order = order)
}

#' Refit a bootstrap chain subject to its original constraints.
#' @noRd
boot_mc_constrained_model <- function(data, order, spec) {
  counts <- data[, seq_len(nrow(data)), drop = FALSE]
  estimated <- fit_constrained_transitions(counts, spec)
  set_constraint_df(boot_mc_model(data, estimated$P, order), estimated$df)
}

#' Prepare the replicate refit, treating unidentified models as missing.
#' @noRd
boot_mc_refitter <- function(data, model, order, spec) {
  if (is.null(spec)) {
    return(function(d) {
      P <- boot_mc_matrix(d)
      if (anyNA(P)) return(NULL)
      boot_mc_model(d, P, order)
    })
  }
  function(d) {
    if (identical(d, data)) return(model)
    tryCatch(boot_mc_constrained_model(d, order, spec),
             markov_unidentified_fit = function(e) NULL)
  }
}

#' Resolve fixed starts or a starting distribution for parametric resampling.
#' @noRd
boot_mc_starts <- function(initial, model, realized) {
  histories <- get_histories(model)
  if (is.numeric(initial) || is.complex(initial)) return(align_initial_prob(initial, histories))
  rule <- match.arg(initial, c("realized", "uniform", "stationary"))
  if (rule == "realized") return(realized)
  if (rule == "uniform") return(rep(1 / length(histories), length(histories)))
  stationary <- stat(model)
  if (is.list(stationary)) {
    stop("A unique stationary distribution is required for `initial = \"stationary\"`.",
         call. = FALSE)
  }
  stationary
}

#' Simulate complete bootstrap trajectories and retabulate transitions and starts.
#' @noRd
boot_mc_simulate <- function(data, settings) {
  generated <- sim(settings$sizes, settings$model, initial = settings$initial)
  paths <- transition_paths(generated, NULL, settings$order)
  indices <- boot_mc_indices(paths, settings$histories)
  boot_mc_counts(indices$edge, indices$start, settings$histories)
}

#' Resample each transition row with its departure total fixed.
#' @noRd
boot_mc_multinomial <- function(data, P) {
  k <- nrow(P)
  departures <- rowSums(data[, seq_len(k), drop = FALSE])
  for (i in which(departures > 0)) {
    data[i, seq_len(k)] <- stats::rmultinom(1L, departures[i], P[i, ])[, 1L]
  }
  data
}

#' Validate and align statistic components across the original and replicate fits.
#' @noRd
boot_mc_statistic <- function(statistic, data, model, refit) {
  check_result <- function(value) {
    if (!is.numeric(value) || is.complex(value) || !is.null(dim(value)) || !length(value)) {
      stop("`statistic` must return a nonempty numeric vector.", call. = FALSE)
    }
  }
  original <- statistic(model)
  check_result(original)
  labels <- names(original)
  if (!is.null(labels) && (anyNA(labels) || any(!nzchar(labels)) || anyDuplicated(labels))) {
    stop("`statistic` must return unique, nonempty names when named.", call. = FALSE)
  }
  component_names <- if (is.null(labels)) as.character(seq_along(original)) else labels
  names(original) <- component_names
  function(d) {
    if (identical(d, data)) return(original)
    model <- refit(d)
    if (is.null(model)) return(setNames(rep(NA_real_, length(original)), component_names))
    value <- statistic(model)
    check_result(value)
    if (length(value) != length(original) || !setequal(names(value), labels)) {
      stop("`statistic` must return the same components for every fit.", call. = FALSE)
    }
    if (!is.null(labels)) value <- value[labels]
    setNames(value, component_names)
  }
}

#' Summarize finite bootstrap draws and compute the requested intervals.
#' @noRd
boot_mc_intervals <- function(result, labels, type, level, variance) {
  alpha <- (1 - level) / 2
  critical <- stats::qnorm(alpha, lower.tail = FALSE)
  needs_quantiles <- any(type != "normal")
  intervals <- lapply(seq_along(result$t0), function(i) {
    estimate <- result$t0[[i]]
    draws <- result$t[, i]
    draws <- draws[is.finite(draws)]
    n <- length(draws)
    average <- if (n) mean(draws) else NA_real_
    se <- if (n >= 2L) stats::sd(draws) else NA_real_
    normal_se <- if (is.null(variance)) se else sqrt(variance[i])
    quantiles <- if (n >= 2L && needs_quantiles) {
      stats::quantile(draws, c(alpha, 1 - alpha), names = FALSE)
    }
    limits <- lapply(type, function(method) {
      if (n < 2L || !is.finite(estimate)) return(rep(NA_real_, 2L))
      switch(method, percentile = quantiles, basic = 2 * estimate - rev(quantiles),
             normal = average + c(-1, 1) * critical * normal_se)
    })
    bounds <- do.call(rbind, limits)
    data.frame(labels[rep.int(i, length(type)), , drop = FALSE], type = type,
               estimate = estimate, boot_mean = average,
               std.error = ifelse(type == "normal", normal_se, se),
               lower = bounds[, 1L], upper = bounds[, 2L],
               row.names = NULL)
  })
  do.call(rbind, intervals)
}
