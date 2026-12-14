#' Plot a Transition Probability Heatmap
#'
#' @param x A [StochMat()] or [MarkovChain()].
#' @param k A single nonnegative integer horizon less than
#'   `.Machine$integer.max`. Step zero gives the identity matrix.
#' @param labels A single logical value indicating whether to show percentages.
#' @param palette A character vector of at least two valid R colors, ordered
#'   from low to high probability. The default is a light-to-dark blue gradient.
#' @inheritParams plot.MarkovChain
#'
#' @details Rows are origins and columns are destinations. For a higher-order
#'   chain, both axes show the histories in the transition matrix. The color
#'   scale spans zero to one at every horizon.
#' @return Invisibly returns the numeric transition probability matrix at step
#'   `k` with origin and destination labels.
#' @seealso [plot.MarkovChain()], [Ppower()]
#' @examples
#' P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE))
#' plot_p(P, k = 3, main = "Three-Step Transition Probabilities")
#' @export
plot_p <- function(x, k = 1L, labels = TRUE, palette = NULL, ...,
                   main = NULL, xlab = "To state", ylab = "From state") {
  if (!is_plain_numeric(k) || !is.null(dim(k)) || length(k) != 1L ||
      !is.finite(k) || k < 0 || k != floor(k) || k >= .Machine$integer.max) {
    stop("`k` must be a single nonnegative integer less than .Machine$integer.max.",
         call. = FALSE)
  }
  validate_plot_flag(labels, "labels")
  P <- mc_matrix(x)
  probability <- P %^% k
  dimnames(probability) <- dimnames(P)
  if (is.null(palette)) palette <- c("#EDF5F8", "#005C75")
  palette <- plot_color_ramp(palette)
  positions <- seq_len(nrow(P))
  rows <- rep(rev(positions), times = ncol(P))
  columns <- rep(positions, each = nrow(P))
  values <- as.vector(probability)
  colors <- palette[1L + round(100 * pmin(1, pmax(0, values)))]

  plot_probability_heatmap(columns, rows, values, colors, rownames(P), colnames(P),
                           labels, ..., main = main, xlab = xlab, ylab = ylab)
  invisible(probability)
}

plot_color_ramp <- function(palette) {
  if (!is.character(palette) || !is.null(dim(palette)) ||
      length(palette) < 2L || anyNA(palette)) {
    stop("`palette` must contain at least two valid R colors.", call. = FALSE)
  }
  validate_plot_colors(palette)
  grDevices::colorRampPalette(palette)(101)
}

plot_probability_heatmap <- function(columns, rows, values, colors, origins,
                                     destinations, labels, ...,
                                     main, xlab, ylab,
                                     xlim = c(0.5, length(destinations) + 0.5),
                                     ylim = c(0.5, length(origins) + 0.5),
                                     axes = TRUE, xaxs = "i", yaxs = "i", xaxt = "s", yaxt = "s",
                                     cex.main = 0.95, cex.lab = 0.85, cex.axis = 0.85) {
  title_line <- NULL
  if (axes && !is.null(ylab) && !identical(ylab, "")) {
    margin <- graphics::par("mar")
    line_height <- graphics::par("csi") * graphics::par("mex")
    label_width <- if (yaxt == "n") 0 else
      max(graphics::strwidth(origins, units = "inches", cex = cex.axis))
    title_line <- graphics::par("mgp")[2L] + label_width / line_height + 0.9
    wider <- margin
    wider[2L] <- max(margin[2L], title_line + 0.8)
    if (wider[2L] > margin[2L]) {
      graphics::par(mar = wider)
      on.exit(graphics::par(mar = margin))
    }
  }
  graphics::plot.default(xlim, ylim, type = "n", xlim = xlim, ylim = ylim,
                         main = main, xlab = xlab, ylab = if (axes) "" else ylab, axes = FALSE,
                         xaxs = xaxs, yaxs = yaxs, cex.main = cex.main,
                         cex.lab = cex.lab, cex.axis = cex.axis, ...)
  graphics::rect(columns - 0.5, rows - 0.5, columns + 0.5, rows + 0.5,
                 col = colors, border = "white")
  if (axes) {
    if (xaxt != "n") {
      graphics::axis(1, at = seq_along(destinations), labels = destinations, cex.axis = cex.axis)
    }
    if (yaxt != "n") {
      graphics::axis(2, at = rev(seq_along(origins)), labels = origins, las = 1, cex.axis = cex.axis)
    }
    if (!is.null(title_line)) {
      graphics::mtext(ylab, side = 2, line = title_line,
                      cex = cex.lab, col = graphics::par("col.lab"))
    }
  }
  if (labels) {
    rgb <- grDevices::col2rgb(colors) / 255
    linear <- ifelse(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055)^2.4)
    luminance <- drop(crossprod(c(0.2126, 0.7152, 0.0722), linear))
    graphics::text(columns, rows, sprintf("%.0f%%", 100 * values),
                   col = ifelse(luminance < 0.179, "white", "black"), cex = cex.lab)
  }
}

#' Plot Observed or Simulated Paths
#'
#' @param x A [path()], [paths()] collection, nonempty state vector, or
#'   nonempty list of paths or state vectors. Paths may have different lengths
#'   and observation steps. Plain vectors are numbered from step one.
#' @param palette A character vector of valid R colors. Supply one unnamed
#'   color per observed state in order of first appearance, or name colors
#'   by state. A named palette may include additional states. By default,
#'   colors use muted teal, ochre, and purple for up to three states, and
#'   the `"Dark 3"` HCL palette for larger state sets.
#' @param lwd A single positive line width for the path marks. Defaults to `9`.
#' @inheritParams plot.MarkovChain
#'
#' @details Each path occupies a row. Thin horizontal marks cover observed
#'   steps, and consecutive steps in the same state share a mark. Missing
#'   states and gaps in the step index leave blank space. For time series the
#'   axis uses observation step numbers.
#' @return Invisibly returns a data frame with one row per mark, giving the
#'   path row (`path`), first and last observed steps (`start`, `end`),
#'   state label (`state`), and display color (`color`). Row one is at the top.
#' @seealso [plot_fit()], [sim()]
#' @examples
#' plot_paths(list(first = c("up", "up", "down"), second = c("down", "up")),
#'            palette = c(up = "#007C78", down = "#6350A7"),
#'            main = "Observed Paths")
#' @export
plot_paths <- function(x, palette = NULL, ..., lwd = 9,
                       main = NULL, xlab = "Step", ylab = "Path") {
  if (!is_plain_numeric(lwd) || !is.null(dim(lwd)) || length(lwd) != 1L ||
      !is.finite(lwd) || lwd <= 0) {
    stop("`lwd` must be a single positive finite number.", call. = FALSE)
  }
  paths <- if (is_path_panel(x)) {
    as.list(x)
  } else if (is.list(x) && !is_indexed_path(x) && is.null(dim(x))) {
    x
  } else {
    list(x)
  }
  if (!length(paths)) stop("Supply at least one path.", call. = FALSE)
  paths <- lapply(paths, coerce_trajectory)
  runs <- lapply(seq_along(paths), function(i) {
    path <- paths[[i]]
    validate_path_index(path)
    step <- as.double(path$step)
    raw <- path$states
    validate_finite_states(raw, "x")
    state <- as.character(raw)
    state[is.na(raw)] <- NA_character_
    if (any(state == "", na.rm = TRUE)) {
      stop("Observed state labels must be nonempty.", call. = FALSE)
    }
    continuous <- diff(step) == 1 & state[-1L] == state[-length(state)]
    breaks <- which(is.na(continuous) | !continuous)
    first <- c(1L, breaks + 1L)
    last <- c(breaks, length(step))
    observed <- !is.na(state[first])
    data.frame(path = rep.int(i, sum(observed)), start = step[first[observed]],
               end = step[last[observed]], state = state[first[observed]])
  })
  runs <- do.call(rbind, runs)
  colors <- path_plot_colors(palette, unique(runs$state))
  runs$color <- unname(colors[runs$state])
  labels <- names(paths)
  if (is.null(labels)) labels <- rep("", length(paths))
  unnamed <- is.na(labels) | !nzchar(labels)
  labels[unnamed] <- as.character(which(unnamed))
  limits <- range(vapply(paths, function(path) min(path$step), numeric(1)),
                  vapply(paths, function(path) max(path$step), numeric(1))) +
    c(-0.5, 0.5)
  draw_path_raster(runs, labels, colors, limits, lwd, ...,
                   main = main, xlab = xlab, ylab = ylab)
  invisible(runs)
}

path_plot_colors <- function(palette, states) {
  if (is.null(palette)) {
    n <- length(states)
    colors <- if (n <= 3L) c("#007C78", "#AB540B", "#6350A7")[seq_len(n)] else
      grDevices::hcl.colors(n, "Dark 3")
    return(setNames(colors, states))
  }
  validate_plot_colors(palette)
  if (is.null(names(palette)) && length(palette) == length(states)) {
    return(setNames(palette, states))
  }
  keys <- names(palette)
  if (is.null(keys) || anyNA(keys) || any(!nzchar(keys)) ||
      anyDuplicated(keys) || !all(states %in% keys)) {
    stop("`palette` must supply one color per observed state or name colors by state.",
         call. = FALSE)
  }
  palette[states]
}

validate_plot_colors <- function(palette) {
  if (!is.character(palette) || !is.null(dim(palette)) || anyNA(palette) ||
      inherits(try(grDevices::col2rgb(palette), silent = TRUE), "try-error")) {
    stop("`palette` must contain valid R colors.", call. = FALSE)
  }
}

draw_path_raster <- function(runs, labels, colors, limits, lwd, ...,
                             main, xlab, ylab,
                             xlim = limits, ylim = NULL,
                             axes = TRUE, xaxt = "s", yaxt = "s",
                             cex.main = 0.95, cex.lab = 0.85, cex.axis = 0.85) {
  legend_columns <- min(4L, length(colors))
  if (is.null(ylim)) {
    legend_rows <- ceiling(length(colors) / 4)
    padding <- 0.5 + legend_rows * max(1.5, 0.13 * length(labels))
    ylim <- c(length(labels) + 0.5, 1 - padding)
  }
  graphics::plot.default(xlim, ylim, type = "n", xlim = xlim, ylim = ylim,
                         main = main, xlab = xlab, ylab = ylab, axes = FALSE,
                         cex.main = cex.main, cex.lab = cex.lab, cex.axis = cex.axis, ...)
  if (axes && xaxt != "n") graphics::axis(1, cex.axis = cex.axis)
  if (axes && yaxt != "n") {
    graphics::axis(2, at = seq_along(labels), labels = labels, las = 1, tick = FALSE,
                   cex.axis = cex.axis)
  }
  graphics::segments(runs$start - 0.46, runs$path, runs$end + 0.46, runs$path,
                     col = runs$color, lwd = lwd, lend = "butt")
  if (length(colors)) {
    graphics::legend("top", legend = names(colors), col = colors, ncol = legend_columns,
                     lwd = lwd, bty = "n", cex = cex.axis)
  }
}

#' Plot Reliability and Availability
#'
#' @param x A [MarkovChain()]. Confidence intervals require a fitted chain
#'   returned by [fit()] and use the assumptions of [ci_rel()] and [ci_avail()].
#' @inheritParams rel
#' @param which A nonempty character vector containing `"rel"`, `"avail"`,
#'   or both, in display order. Defaults to reliability.
#' @param interval A single logical value indicating whether to draw pointwise
#'   confidence intervals.
#' @param level Confidence level strictly between zero and one, used when
#'   `interval = TRUE`.
#' @inheritParams plot.MarkovChain
#'
#' @details Reliability is the probability of remaining operational through
#'   each step. Availability is the probability of being operational at that
#'   step. Horizons are sorted and duplicates are removed for display.
#' @return Invisibly returns a data frame with `time`, `curve` (the value
#'   from `which`), and `estimate`. When requested, `std.error`, `lower`,
#'   and `upper` give the pointwise normal-approximation intervals. The
#'   returned limits retain their original values even if clipped by the axes.
#' @seealso [rel()], [avail()], [plot_state_prob()], [plot_hit()]
#' @examples
#' P <- matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE)
#' x <- MarkovChain(c(1, 0), P)
#' plot_rel(x, time = 0:10, up = 1L, which = c("rel", "avail"),
#'          main = "Reliability and Availability")
#' @export
plot_rel <- function(x, time, up, which = "rel", interval = FALSE, level = 0.95, ...,
                     main = NULL, xlab = "Step", ylab = "Probability") {
  x <- validate_MarkovChain(x)
  validate_rel_time(time)
  validate_plot_flag(interval, "interval")
  which <- select_mc_states(which, c("rel", "avail"), "which", allow_null = FALSE)
  time <- sort(unique(time))
  estimators <- if (interval) list(rel = ci_rel, avail = ci_avail) else
    list(rel = rel, avail = avail)
  data <- do.call(rbind, lapply(which, function(curve) {
    estimate <- if (interval) {
      estimators[[curve]](x, time, up, level = level)
    } else {
      data.frame(estimate = estimators[[curve]](x, time, up))
    }
    data.frame(time = time, curve = curve, estimate)
  }))
  labels <- c(rel = "Reliability", avail = "Availability")
  draw_probability_curves(data, data$curve, labels[which], ...,
                          main = main, xlab = xlab, ylab = ylab, legend_right = TRUE)
  invisible(data)
}

#' Plot State Occupancy Probabilities
#'
#' @inheritParams state_prob
#' @inheritParams plot_rel
#' @param x A [MarkovChain()] or [StochMat()]. Confidence intervals require
#'   a fitted chain returned by [fit()] and use the assumptions of [ci_state_prob()].
#' @param states A character vector of distinct original state names in display
#'   order. The default displays all original states.
#'
#' @details Horizons are sorted and duplicates are removed for display. In a
#'   higher-order chain, the starting distribution is over histories and the
#'   plotted curves are over original states.
#' @return Invisibly returns a data frame with `time`, `state`, and
#'   `estimate` in time and requested state order. When requested,
#'   `std.error`, `lower`, and `upper` give the pointwise normal-approximation
#'   intervals. The returned limits retain their original values even if
#'   clipped by the axes.
#' @seealso [state_prob()], [ci_state_prob()], [plot_fit()]
#' @examples
#' P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE))
#' plot_state_prob(P, time = 0:10, initial = "1", main = "State Occupancy")
#' @export
plot_state_prob <- function(x, time, initial = NULL, states = NULL, interval = FALSE,
                            level = 0.95, ..., main = NULL, xlab = "Step", ylab = "Probability") {
  validate_rel_time(time)
  validate_plot_flag(interval, "interval")
  time <- sort(unique(time))
  states <- select_mc_states(states, get_state_names(x), "states")
  if (interval) {
    data <- ci_state_prob(x, time, level = level, initial = initial)
    keys <- matrix(seq_len(nrow(data)), nrow = length(time), byrow = TRUE)
    selection <- match(states, data$state[seq_len(ncol(keys))])
    data <- data[as.vector(t(keys[, selection, drop = FALSE])), , drop = FALSE]
    rownames(data) <- NULL
  } else {
    estimate <- state_prob(x, time, initial = initial)[, states, drop = FALSE]
    data <- data.frame(time = rep(time, each = length(states)),
                       state = rep(states, times = length(time)),
                       estimate = as.vector(t(estimate)))
  }
  draw_probability_curves(data, data$state, stats::setNames(states, states),
                          ..., main = main, xlab = xlab, ylab = ylab)
  invisible(data)
}

#' Plot Cumulative First-Passage Probabilities
#'
#' @inheritParams hitting
#' @inheritParams plot_rel
#' @param to A nonempty character vector of distinct target state names.
#' @param time A nonempty vector of nonnegative integer steps less than
#'   `.Machine$integer.max`. Horizons are sorted and duplicates are removed.
#' @details A first passage occurs at the first positive step in the target
#'   set, as in [hit_at()]. For an origin in the target, this counts the first
#'   return or transition into the target set. All curves are zero at step
#'   zero. For higher-order chains, origins and targets are matrix histories.
#'   With gaps in `time`, the plot shows cumulative probabilities only at
#'   the requested horizons.
#' @return Invisibly returns a data frame with `time`, `from`, and
#'   `estimate` (the probability of first passage by that step), in time
#'   and starting state order.
#' @seealso [hit_at()], [hit_prob()], [plot_state_prob()]
#' @examples
#' P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE))
#' plot_hit(P, time = 0:10, to = "2", from = "1", main = "First Passage to State 2")
#' @export
plot_hit <- function(x, time, to, from = NULL, ...,
                     main = NULL, xlab = "Step", ylab = "Probability") {
  validate_rel_time(time)
  P <- mc_matrix(x)
  to <- select_mc_states(to, rownames(P), "to", allow_null = FALSE)
  from <- select_mc_states(from, rownames(P), "from")
  time <- sort(unique(time))

  # Keep the first transition from P, then make the target absorbing.
  absorbing <- P
  absorbing[to, ] <- 0
  absorbing[cbind(match(to, rownames(P)), match(to, colnames(P)))] <- 1
  target <- as.numeric(rownames(P) %in% to)
  estimates <- matrix(0, nrow = length(time), ncol = length(from))
  positive <- which(time > 0)
  gaps <- diff(c(1, time[positive]))
  if (length(gaps)) {
    powers <- matrix_squares(absorbing, max(gaps), stochastic = TRUE)
    first <- P[from, , drop = FALSE]
    for (i in seq_along(positive)) {
      target <- apply_matrix_power(powers, gaps[i], target)
      estimates[positive[i], ] <- first %*% target
    }
  }
  data <- data.frame(time = rep(time, each = length(from)),
                     from = rep(from, times = length(time)),
                     estimate = as.vector(t(estimates)))
  draw_probability_curves(data, data$from, stats::setNames(from, from),
                          ..., main = main, xlab = xlab, ylab = ylab,
                          step = TRUE, legend_right = TRUE)
  invisible(data)
}

validate_plot_flag <- function(value, arg) {
  if (!is.logical(value) || !is.null(dim(value)) || length(value) != 1L ||
      is.na(value)) {
    stop(sprintf("`%s` must be TRUE or FALSE.", arg), call. = FALSE)
  }
}

draw_probability_curves <- function(data, group, labels, ...,
                                    step = FALSE, main, xlab, ylab,
                                    integer_steps = FALSE, legend_right = FALSE,
                                    xlim = range(data$time), ylim = c(0, 1),
                                    axes = TRUE, xaxt = "s",
                                    cex.main = 0.95, cex.lab = 0.85, cex.axis = 0.85,
                                    lwd = 2) {
  if (legend_right) {
    margins <- reserve_right_legend(labels, cex.axis)
    on.exit(graphics::par(margins))
  }
  graphics::plot.default(data$time, data$estimate, type = "n", main = main,
                         xlab = xlab, ylab = ylab, xlim = xlim, ylim = ylim,
                         axes = axes, xaxt = if (integer_steps) "n" else xaxt,
                         cex.main = cex.main, cex.lab = cex.lab, cex.axis = cex.axis, ...)
  curves <- split(data, factor(group, levels = names(labels)))
  colors <- grDevices::hcl.colors(length(labels), "Dark 3")
  if (integer_steps && axes && xaxt != "n") {
    ticks <- if (xlim[1L] == xlim[2L]) xlim[1L] else pretty(xlim)
    if (diff(range(ticks)) < length(ticks) - 1L) ticks <- unique(round(ticks))
    graphics::axis(1, at = ticks[ticks >= min(xlim) & ticks <= max(xlim)], cex.axis = cex.axis)
  }
  if ("lower" %in% names(data)) {
    for (i in seq_along(curves)) {
      curve <- curves[[i]]
      shade <- grDevices::adjustcolor(colors[i], alpha.f = 0.22)
      if (nrow(curve) == 1L) {
        graphics::segments(curve$time, curve$lower, curve$time, curve$upper,
                           col = colors[i], lwd = lwd)
      } else {
        graphics::polygon(c(curve$time, rev(curve$time)),
                           c(curve$lower, rev(curve$upper)), col = shade, border = NA)
      }
    }
  }
  for (i in seq_along(curves)) {
    curve <- curves[[i]]
    type <- if (nrow(curve) == 1L) "p" else if (step) "s" else "l"
    graphics::lines(curve$time, curve$estimate, type = type, pch = 19,
                    col = colors[i], lwd = lwd, lty = 1 + (i - 1L) %% 5L)
  }
  draw_legend <- if (legend_right) draw_right_legend else graphics::legend
  draw_legend("topright", legend = unname(labels), col = colors, lwd = lwd,
              lty = 1 + (seq_along(labels) - 1L) %% 5L, bty = "n", cex = cex.axis)
}

reserve_right_legend <- function(labels, cex) {
  margins <- graphics::par("mai")
  label_width <- max(graphics::strwidth(labels, units = "inches", cex = cex))
  key_width <- 4.5 * graphics::strwidth("M", units = "inches", cex = cex)
  margins[4L] <- max(margins[4L], label_width + key_width + 0.16)
  graphics::par(mai = margins)
}

draw_right_legend <- function(position, ...) {
  edge <- graphics::grconvertX(1, from = "npc", to = "inches")
  x <- graphics::grconvertX(edge + 0.08, from = "inches", to = "user")
  top <- as.numeric(position == "topright")
  y <- graphics::grconvertY(top, from = "npc", to = "user")
  graphics::legend(x, y, ..., yjust = top, xpd = NA)
}
