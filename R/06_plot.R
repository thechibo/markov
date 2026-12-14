#' List Transitions in a Markov Chain
#'
#' @inheritParams hitting
#' @param min_prob A single finite probability between zero and one, inclusive.
#'   Include only positive transitions with probability at least this value.
#' @return A data frame with character columns `from` and `to` and a
#'   numeric column `prob`. Transitions follow origin and destination
#'   order in the matrix.
#' @references
#' Norris, J. R. (1997). \emph{Markov Chains}. Cambridge University Press,
#' Section 1.2 (directed graph of positive transitions).
#' \doi{10.1017/CBO9780511810633}.
#' @seealso [plot.MarkovChain()]
#' @examples
#' P <- StochMat(matrix(c(0.8, 0.2, 0, 1), 2, byrow = TRUE))
#' trans_edges(P)
#' @export
trans_edges <- function(x, min_prob = 0) {
  transition_edges(mc_matrix(x), min_prob)
}

#' Extract labeled transitions that meet the displayed probability threshold.
#' @noRd
transition_edges <- function(P, min_prob) {
  if (!is_plain_numeric(min_prob) || length(min_prob) != 1L ||
      !is.null(dim(min_prob)) || !is.finite(min_prob) ||
      min_prob < 0 || min_prob > 1) {
    stop("`min_prob` must be a number in [0, 1].", call. = FALSE)
  }
  indices <- which(t(P > 0 & P >= min_prob), arr.ind = TRUE)
  data.frame(from = rownames(P)[indices[, 2L]],
             to = colnames(P)[indices[, 1L]],
             prob = as.numeric(P[cbind(indices[, 2L], indices[, 1L])]))
}

#' Plot a Markov Chain Transition Graph
#'
#' @inheritParams trans_edges
#' @param labels A single logical value indicating whether to label arrows
#'   with transition probabilities.
#' @param main Optional plot title. Defaults to no title.
#' @param xlab,ylab Axis labels.
#' @param ... Additional arguments to [graphics::plot.default()], such as
#'   `cex.main` or `xlim`.
#' @details All states are shown in a circular layout. Arrows represent
#'   the selected transitions, including self-transitions. Arrow width
#'   increases with transition probability. State names appear beside the
#'   circles, and probability labels are offset from the arrows.
#' @return Invisibly returns the plotted transition data frame.
#' @inherit trans_edges references
#' @seealso [trans_edges()], [plot_fit()]
#' @examples
#' P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE))
#' plot(P, main = "Transition Graph")
#' @importFrom graphics plot
#' @export
#' @srrstats {TS5.0} plot.MarkovChain() and plot.StochMat() supply default
#'   transition graph methods.
plot.MarkovChain <- function(x, min_prob = 0, labels = TRUE, main = NULL, ...,
                             xlab = "", ylab = "") {
  plot_mc_graph(x, min_prob, labels, main, ..., xlab = xlab, ylab = ylab)
}

#' @rdname plot.MarkovChain
#' @export
plot.StochMat <- function(x, min_prob = 0, labels = TRUE, main = NULL, ...,
                          xlab = "", ylab = "") {
  plot_mc_graph(x, min_prob, labels, main, ..., xlab = xlab, ylab = ylab)
}

#' Draw a transition graph for a validated model or matrix.
#' @noRd
plot_mc_graph <- function(x, min_prob, labels, main, ...,
                          xlab = "", ylab = "", xlim = c(-1.65, 1.65), ylim = xlim,
                          asp = 1, axes = FALSE, cex.main = 0.95) {
  P <- mc_matrix(x)
  edges <- transition_edges(P, min_prob)
  if (!is.logical(labels) || length(labels) != 1L ||
      !is.null(dim(labels)) || is.na(labels)) {
    stop("`labels` must be TRUE or FALSE.", call. = FALSE)
  }
  states <- rownames(P)
  n <- length(states)
  angle <- pi / 2 - 2 * pi * (seq_len(n) - 1) / n
  radial <- cbind(cos(angle), sin(angle))
  positions <- if (n == 1L) 0 * radial else radial
  radius <- min(0.10, 1.5 / n)
  loop_radius <- 1.8 * radius
  origins <- match(edges$from, states)
  destinations <- match(edges$to, states)
  graphics::plot.default(positions[, 1L], positions[, 2L], type = "n",
                          asp = asp, axes = axes, xlab = xlab, ylab = ylab,
                          xlim = xlim, ylim = ylim, main = main, cex.main = cex.main, ...)
  label_gap <- 0.04
  if (labels) {
    probabilities <- as.character(signif(edges$prob, 3L))
    prob_cex <- 0.70
    prob_width <- graphics::strwidth(probabilities, cex = prob_cex)
    prob_height <- graphics::strheight(probabilities, cex = prob_cex)
  }
  t <- seq(0, 1, length.out = 25L)
  midpoint <- (length(t) + 1L) %/% 2L
  for (edge in seq_len(nrow(edges))) {
    i <- origins[edge]
    j <- destinations[edge]
    start <- positions[i, ]
    end <- positions[j, ]
    if (i == j) {
      loop <- angle[i] + seq(-pi + 0.45, pi - 0.45, length.out = length(t))
      center <- start + 2.5 * radius * radial[i, ]
      line <- cbind(cos(loop), sin(loop)) * loop_radius
      line <- sweep(line, 2L, center, "+")
      side <- radial[i, ]
    } else {
      delta <- end - start
      direction <- delta / sqrt(sum(delta^2))
      side <- c(-direction[2L], direction[1L])
      center <- (start + end) / 2 + 0.15 * side
      start <- start + radius * direction
      end <- end - radius * direction
      line <- outer((1 - t)^2, start) + outer(2 * t * (1 - t), center) +
        outer(t^2, end)
    }
    width <- 0.8 + 2 * edges$prob[edge]
    graphics::lines(line, col = "#465567", lwd = width)
    graphics::arrows(line[23L, 1L], line[23L, 2L], line[25L, 1L],
                     line[25L, 2L], length = 0.08, col = "#465567", lwd = width)
    if (labels) {
      # Leave room for the full text box in the direction away from the arc.
      half_size <- sum(abs(side) * c(prob_width[edge], prob_height[edge])) / 2
      label <- line[midpoint, ] + (label_gap + half_size) * side
      graphics::text(label[1L], label[2L], probabilities[edge],
                     cex = prob_cex, adj = c(0.5, 0.5))
    }
  }
  graphics::symbols(positions[, 1L], positions[, 2L], circles = rep(radius, n),
                    inches = FALSE, add = TRUE, bg = "#E3EFFB", fg = "#304862")
  # Clear both the circle and the tangent span of any visible self-loop.
  tangent <- cbind(radial[, 2L], -radial[, 1L])
  state_clearance <- rep(radius, n)
  state_clearance[origins[origins == destinations]] <- loop_radius
  state_cex <- 0.80
  state_box <- cbind(graphics::strwidth(states, cex = state_cex),
                     graphics::strheight(states, cex = state_cex))
  state_offset <- state_clearance + label_gap +
    rowSums(abs(tangent) * state_box) / 2
  state_position <- positions + sweep(tangent, 1L, state_offset, "*")
  graphics::text(state_position[, 1L], state_position[, 2L], states,
                 cex = state_cex, adj = c(0.5, 0.5))
  invisible(edges)
}

#' Plot Observed and Fitted State Occupancy
#'
#' @inheritParams hitting
#' @param paths Observed paths in the formats accepted by [fit()]. Each path
#'   must have at least as many observations as the model order, and its
#'   starting state or history must be present in the model. The default for
#'   a [FittedMarkovChain][is.FittedMarkovChain()] is its retained training data.
#' @inheritParams plot.MarkovChain
#' @param ... Additional arguments to [graphics::matplot()], such as `ylim`.
#' @param level Confidence level strictly between zero and one. Defaults to `0.95`.
#' @param interval A single logical value. Set to `TRUE` to draw confidence
#'   intervals for the fitted probabilities using the training count from a
#'   fitted chain.
#' @inheritParams ci_p
#' @section Custom covariance:
#' When confidence intervals are requested, use the variance scale in [ci_state_prob()].
#' A function is called as `vcov(x, paths, time)` with the original input
#' paths and the plotted time steps. Supply variances or covariance entries
#' in time order, then state order within each step.
#' @details At each step, compare the observed proportions with fitted
#'   probabilities averaged over paths still observed at that step.
#'   Each fitted probability is conditional on the first \eqn{k}
#'   observations of its path, where \eqn{k} is the order of the model.
#'   Time zero is the \eqn{k}th observation, and time one is the next
#'   observation. For a higher-order chain, fitted probabilities for an
#'   original state sum the probabilities of histories ending in that
#'   state, as in [state_prob()]. The comparison uses a common transition
#'   matrix. A `StochMat` with higher-order metadata uses the same rules.
#'
#'   When requested, additional confidence intervals for fitted
#'   probabilities use the normal approximation in [ci_state_prob()]. At each
#'   step, the empirical distribution of starting states or histories among
#'   paths still observed is treated as fixed. The calculation propagates
#'   uncertainty in the shared transition matrix, including covariance between
#'   forecasts for different starts. For positive horizons, the package
#'   variance requires an
#'   unrestricted fit to a long trajectory from an irreducible chain.
#'   The intervals are pointwise and can extend outside the probability range.
#' @return Invisibly returns a list with `time` (step numbers), `observed`
#'   and `fitted` (time-by-original-state matrices with columns in
#'   [get_state_names()] order), and `n` (path counts per step).
#'   When requested, `interval` contains `std.error`, `lower`, and `upper`
#'   matrices in the same layout as `fitted`.
#' @examples
#' paths <- list(c("a", "b", "a"), c("b", "b"))
#' plot_fit(fit(paths), main = "Observed and Fitted Occupancy")
#'
#' training <- rep(c("a", "a", "b", "b", "a", "b"), 50)
#' plot_fit(fit(training), paths, interval = TRUE)
#'
#' paths <- list(rep(c("a", "a", "b", "b"), 3),
#'               rep(c("b", "b", "a", "a"), 2))
#' plot_fit(fit(paths, order = 2), paths)
#' @srrstats {TS5.1} plot_fit() labels its horizontal axis Step and documents
#'   the position of time zero.
#' @srrstats {TS5.2} Observed and fitted occupancy are plotted against step on
#'   the horizontal axis.
#' @srrstats {TS5.3} The step-number axis uses one observation interval as its
#'   unit.
#' @srrstats {TS5.7} The occupancy diagnostic displays observed proportions and
#'   fitted probabilities together by default.
#' @srrstats {TS5.8} The default occupancy diagnostic distinguishes both series
#'   with symbols, line types and a legend.
#' @seealso [fit()], [state_prob()], [ci_state_prob()], [plot_predict()]
#' @export
plot_fit <- function(x, paths, main = NULL,
                     xlab = "Step", ylab = "State probability", ...,
                     level = 0.95, vcov = NULL, interval = FALSE) {
  if ("n" %in% names(sys.call())) {
    stop("Unused argument `n`; intervals use the fitted chain's training count.",
         call. = FALSE)
  }
  if (missing(paths)) paths <- fitted_chain_data(x, "plot_fit")
  if ("predictive" %in% names(sys.call())) {
    stop("Use plot_predict() for forecasts with confidence intervals.", call. = FALSE)
  }
  validate_ci_request(interval)
  n <- if (interval) ci_sample_size(x, level)
  if (!interval && !is.null(vcov)) {
    stop("Set `interval = TRUE` to use `vcov` in occupancy plots.",
         call. = FALSE)
  }
  if (is.function(vcov)) {
    estimator <- vcov
    vcov <- function(time) estimator(x, paths, time)
  }
  P <- mc_matrix(x)
  encoded <- observed_paths(paths, get_state_names(P))
  comparison <- occupancy_comparison(P, encoded, n, level, vcov)
  draw_occupancy_comparison(comparison, main, xlab, ylab, ...)
  invisible(comparison)
}

#' Plot State Probability Forecasts from a Fitted Path
#'
#' @param x A fitted chain returned by [fit()] with retained training paths.
#' @param n A single positive integer giving the number of steps to forecast.
#' @param path A retained path's positive integer position or unique name.
#'   Required when the fit contains more than one path.
#' @inheritParams plot.MarkovChain
#' @param ylim Numeric axis limits of length two. Defaults to `c(0, 1)`.
#' @param ... Additional arguments to [graphics::plot.default()], such as
#'   `xlim` or `cex.axis`.
#' @param level Confidence level strictly between zero and one. Defaults to `0.95`.
#' @param vcov Optional variance override using the scale and output order
#'   of [ci_state_prob()]. A function receives the fitted chain, forecast
#'   horizons, named starting probability vector, and `"state"` as in
#'   [predict.MarkovChain()].
#'
#' @details The horizontal axis uses the original integer observation steps.
#'   Plain vectors and matrix rows start at step one. The first forecast
#'   is one step after the last nonmissing observation. The final model-order
#'   history must consist of consecutive, observed steps, as in
#'   [predict.MarkovChain()].
#'
#'   Forecast lines show conditional state probabilities with pointwise
#'   confidence ribbons. The ribbons
#'   reflect uncertainty in the estimated probabilities, as in
#'   [ci_state_prob()]. They use the training transition count and inherit the
#'   covariance assumptions of that function. The return value retains the
#'   original interval bounds.
#' @return Invisibly returns the interval data frame from [predict.MarkovChain()]
#'   for horizons one through `n`, with a `step` column on the original index.
#' @inherit predict.MarkovChain references
#' @srrstats {TS5.6} The plot shows pointwise confidence limits for the
#'   forecast probabilities by default.
#' @seealso [plot_fit()], [predict.MarkovChain()], [ci_state_prob()]
#' @examples
#' training <- path(rep(c("a", "a", "b", "b", "a"), 10), step = 0:49)
#' plot_predict(fit(training), n = 5L, main = "State Probability Forecast")
#' @export
plot_predict <- function(x, n, ..., path = NULL, level = 0.95, vcov = NULL,
                         main = NULL, xlab = "Step", ylab = "Probability", ylim = c(0, 1)) {
  if (missing(n) || length(n) != 1L || !is_positive_integer(n) ||
      n >= .Machine$integer.max) {
    stop("`n` must be a single positive integer less than .Machine$integer.max.",
         call. = FALSE)
  }
  if (!inherits(x, "FittedMarkovChain") || is.null(x[["data"]])) {
    stop("`x` must be a fitted chain with retained training paths.", call. = FALSE)
  }
  trajectory <- forecast_training_path(fitted_chain_data(x, "plot_predict"), path)
  validate_path_index(trajectory)
  known <- which(!is.na(trajectory$states))
  if (!length(known)) stop("The selected path has no observed states.", call. = FALSE)
  last <- known[length(known)]
  origin <- as.double(trajectory$step[last])
  if (origin + n >= 2^53) stop("The forecast exceeds the supported step range.", call. = FALSE)
  order <- attr(x, "order", exact = TRUE)
  if (last < order) stop("The selected path is too short for the model order.", call. = FALSE)
  recent <- trajectory[seq.int(last - order + 1L, last)]
  forecast <- predict(x, recent, time = seq_len(n), interval = TRUE, level = level, vcov = vcov)
  forecast$step <- origin + forecast$time

  labels <- get_state_names(x)
  plotted <- forecast
  plotted$time <- plotted$step
  draw_probability_curves(plotted, plotted$state, stats::setNames(labels, labels),
                          ..., main = main, xlab = xlab, ylab = ylab,
                          ylim = ylim, integer_steps = TRUE, legend_right = TRUE)
  invisible(forecast)
}

#' Select one retained trajectory and preserve its observation steps.
#' @noRd
forecast_training_path <- function(data, path) {
  if (is_path_panel(data) && !is.matrix(data)) data <- as.list(data)
  panel <- is_path_panel(data)
  indexed <- is_indexed_path(data)
  matrix_paths <- !panel && !indexed && is.matrix(data)
  list_paths <- !panel && !indexed && is.list(data)
  count <- if (panel || matrix_paths) nrow(data) else if (list_paths) length(data) else 1L
  if (is.null(path)) {
    if (count != 1L) stop("Select a retained trajectory with `path`.", call. = FALSE)
    path <- 1L
  }
  if (is.character(path) && is.null(dim(path)) && length(path) == 1L && !is.na(path)) {
    path_names <- if (panel || matrix_paths) rownames(data) else if (list_paths) names(data)
    if (nzchar(path)) {
      matches <- which(path_names == path)
      if (length(matches) == 1L) path <- matches
    }
  }
  if (length(path) != 1L || !is_positive_integer(path) || path > count) {
    stop("`path` must identify a retained trajectory by position or unique name.", call. = FALSE)
  }
  selected <- if (panel || list_paths) data[[path]] else if (matrix_paths) data[path, ] else data
  coerce_trajectory(selected)
}

draw_occupancy_comparison <- function(comparison, main, xlab, ylab, ...,
                                      cex.main = 0.95, cex.lab = 0.85, cex.axis = 0.85) {
  states <- colnames(comparison$observed)
  nstates <- length(states)
  colors <- grDevices::hcl.colors(nstates, "Dark 3")
  series <- cbind(comparison$observed, comparison$fitted)
  types <- c("o", "o")
  legend <- c("Observed", "Fitted")
  legend_lines <- c(1L, 2L)
  legend_symbols <- c(16L, 1L)
  series_lines <- legend_lines
  if (!is.null(comparison$interval)) {
    series <- cbind(series, comparison$interval$lower, comparison$interval$upper)
    types <- c(types, "l", "l")
    legend <- c(legend, "Pointwise CI")
    legend_lines <- c(legend_lines, 4L)
    legend_symbols <- c(legend_symbols, NA_integer_)
    series_lines <- c(series_lines, 4L, 4L)
  }
  margins <- reserve_right_legend(c(states, legend, "State"), cex.axis)
  on.exit(graphics::par(margins))
  graphics::matplot(comparison$time, series,
                    type = rep(types, each = nstates), col = colors,
                    lty = rep(series_lines, each = nstates),
                    pch = rep(c(16L, 1L), each = nstates),
                    main = main, xlab = xlab, ylab = ylab,
                    cex.main = cex.main, cex.lab = cex.lab, cex.axis = cex.axis, ...)
  draw_right_legend("topright", legend = states, col = colors, lty = 1,
                    bty = "n", title = "State", cex = cex.axis)
  draw_right_legend("bottomright", legend = legend,
                    lty = legend_lines, pch = legend_symbols, bty = "n", cex = cex.axis)
}

#' Compute observed and model-averaged occupancy along independent paths.
#' @noRd
occupancy_comparison <- function(P, paths, n_transitions, level, vcov) {
  widths <- paths$widths
  ids <- paths$ids
  states <- paths$states
  start <- ids[paths$first]
  order <- attr(P, "order", exact = TRUE)
  group <- NULL
  if (!is.null(order) && order > 1L) {
    validate_history_widths(widths, order)
    histories <- history_labels_at(states[ids], paths$first, order)
    start <- match(histories, get_histories(P))
    if (anyNA(start)) {
      missing <- unique(histories[is.na(start)])
      stop("Starting histories absent from the model: ",
           paste(sQuote(missing), collapse = ", "), ".", call. = FALSE)
    }
    widths <- widths - (order - 1L)
    first <- paths$first + (order - 1L)
    ids <- ids[rep.int(first - 1L, widths) + sequence(widths)]
    group <- history_end_groups(P, states, order)
    columns <- sort(unique(group))
  }

  horizon <- max(widths)
  nstates <- length(states)
  time <- seq_len(horizon) - 1L
  origins <- sort(unique(start))
  n <- rev(cumsum(rev(tabulate(widths, horizon))))
  observed <- matrix(tabulate(sequence(widths) + (ids - 1) * horizon, horizon * nstates),
                     horizon, nstates, dimnames = list(time, states)) / n

  # Count path endings by follow-up step and starting state or history.
  ending <- matrix(tabulate(widths + (match(start, origins) - 1) * horizon,
                           horizon * length(origins)), horizon)
  active <- colSums(ending)
  conditional <- outer(origins, seq_len(nrow(P)), "==") * 1
  fitted <- matrix(0, horizon, nstates, dimnames = dimnames(observed))
  compute_variance <- !is.null(n_transitions) && is.null(vcov)
  if (compute_variance) {
    variance <- fitted
    origin_index <- match(seq_len(nrow(P)), origins, nomatch = 0L)
    destination_group <- if (is.null(group)) seq_len(nrow(P)) else group
    variance_at <- occupancy_variance_forecaster(P, horizon - 1L, destination_group)
  }
  for (step in seq_len(horizon)) {
    weights <- active / n[step]
    probabilities <- as.numeric(weights %*% conditional)
    if (is.null(group)) {
      fitted[step, ] <- probabilities
    } else {
      fitted[step, columns] <- rowsum(probabilities, group)[, 1L]
    }
    if (compute_variance && step > 1L) {
      initial <- c(0, weights)[origin_index + 1L]
      variance[step, ] <- variance_at(time[step], initial, fitted[step, ])
    }
    if (step < horizon) {
      active <- active - ending[step, ]
      conditional <- conditional %*% P
      conditional <- conditional / rowSums(conditional)
    }
  }
  comparison <- list(time = time, observed = observed, fitted = fitted, n = n)
  if (!is.null(n_transitions)) {
    variance <- ci_variances(vcov, length(fitted), as.vector(t(variance)), time)
    intervals <- norm_ci(as.vector(t(fitted)), variance, n_transitions, level)
    comparison$interval <- lapply(intervals[c("std.error", "lower", "upper")],
                                 matrix, nrow = horizon, byrow = TRUE,
                                 dimnames = dimnames(fitted))
  }
  comparison
}
