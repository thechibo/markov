#' List Transitions in a Markov Chain
#'
#' @inheritParams hitting
#' @param min_prob A single finite probability in [0, 1]. Include only
#'   positive transitions with probability at least this value.
#' @return A data frame with character columns `from` and `to` and a
#'   numeric column `prob`. Transitions follow origin and destination
#'   order in the matrix.
#' @seealso [plot.MarkovChain()]
#' @examples
#' P <- StochMat(matrix(c(0.8, 0.2, 0, 1), 2, byrow = TRUE))
#' trans_edges(P)
#' @export
trans_edges <- function(x, min_prob = 0) {
  transition_edges(mc_matrix(x), min_prob)
}

transition_edges <- function(P, min_prob) {
  if (!is.numeric(min_prob) || length(min_prob) != 1L ||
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
#' @param main Plot title.
#' @param ... Additional arguments to [graphics::plot.default()], such as
#'   `cex.main` or `xlim`.
#' @details All states are shown in a circular layout. Arrows represent
#'   the selected transitions, including self-transitions. Arrow width
#'   increases with transition probability.
#' @return Invisibly returns the plotted transition data frame.
#' @seealso [trans_edges()], [plot_fit()]
#' @examples
#' P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE))
#' plot(P)
#' @importFrom graphics plot
#' @export
plot.MarkovChain <- function(x, min_prob = 0, labels = TRUE, main = NULL, ...) {
  plot_mc_graph(x, min_prob, labels, main, ...)
}

#' @rdname plot.MarkovChain
#' @export
plot.StochMat <- function(x, min_prob = 0, labels = TRUE, main = NULL, ...) {
  plot_mc_graph(x, min_prob, labels, main, ...)
}

plot_mc_graph <- function(x, min_prob, labels, main, ...,
                          xlim = c(-1.65, 1.65), ylim = xlim) {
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
  origins <- match(edges$from, states)
  destinations <- match(edges$to, states)
  graphics::plot.default(positions[, 1L], positions[, 2L], type = "n",
                          asp = 1, axes = FALSE, xlab = "", ylab = "",
                          xlim = xlim, ylim = ylim, main = main, ...)
  t <- seq(0, 1, length.out = 25L)
  for (edge in seq_len(nrow(edges))) {
    i <- origins[edge]
    j <- destinations[edge]
    start <- positions[i, ]
    end <- positions[j, ]
    if (i == j) {
      loop <- angle[i] + seq(-pi + 0.45, pi - 0.45, length.out = length(t))
      center <- start + 2.5 * radius * radial[i, ]
      line <- cbind(cos(loop), sin(loop)) * (1.8 * radius)
      line <- sweep(line, 2L, center, "+")
      label <- start + 4.8 * radius * radial[i, ]
    } else {
      delta <- end - start
      direction <- delta / sqrt(sum(delta^2))
      side <- c(-direction[2L], direction[1L])
      center <- (start + end) / 2 + 0.15 * side
      start <- start + radius * direction
      end <- end - radius * direction
      line <- outer((1 - t)^2, start) + outer(2 * t * (1 - t), center) +
        outer(t^2, end)
      label <- line[13L, ] + 0.065 * side
    }
    width <- 0.8 + 2 * edges$prob[edge]
    graphics::lines(line, col = "#465567", lwd = width)
    graphics::arrows(line[23L, 1L], line[23L, 2L], line[25L, 1L],
                     line[25L, 2L], length = 0.08, col = "#465567", lwd = width)
    if (labels) {
      graphics::text(label[1L], label[2L], signif(edges$prob[edge], 3L),
                     cex = 0.75)
    }
  }
  graphics::symbols(positions[, 1L], positions[, 2L], circles = rep(radius, n),
                    inches = FALSE, add = TRUE, bg = "#E3EFFB", fg = "#304862")
  graphics::text(positions[, 1L], positions[, 2L], states, cex = 0.85)
  invisible(edges)
}

#' Plot Observed and Fitted State Occupancy
#'
#' @inheritParams hitting
#' @param paths Observed paths in the formats accepted by [fit()].
#' @param main Plot title.
#' @param xlab,ylab Axis labels.
#' @param ... Additional arguments to [graphics::matplot()], such as `ylim`.
#' @details At each step, compare the observed proportions with fitted
#'   probabilities conditional on the starting states of paths still
#'   observed at that step. Time zero corresponds to the first observation
#'   of each path. The comparison uses a common transition matrix.
#' @return Invisibly returns a list with `time` (step numbers), `observed`
#'   and `fitted` (time-by-state matrices), and `n` (path counts per step).
#' @examples
#' paths <- list(c("a", "b", "a"), c("b", "b"))
#' plot_fit(fit(paths), paths)
#' @seealso [fit()], [state_prob()]
#' @export
plot_fit <- function(x, paths, main = "Observed and fitted occupancy",
                     xlab = "Step", ylab = "State probability", ...) {
  P <- mc_matrix(x)
  paths <- observed_paths(paths, rownames(P))
  comparison <- occupancy_comparison(P, paths)
  colors <- grDevices::hcl.colors(nrow(P), "Dark 3")
  graphics::matplot(comparison$time, cbind(comparison$observed, comparison$fitted),
                    type = "o", col = rep(colors, 2L),
                    lty = rep(c(1L, 2L), each = nrow(P)),
                    pch = rep(c(16L, 1L), each = nrow(P)),
                    main = main, xlab = xlab, ylab = ylab, ...)
  graphics::legend("topright", legend = rownames(P), col = colors, lty = 1,
                   bty = "n", title = "State")
  graphics::legend("bottomright", legend = c("Observed", "Fitted"),
                   lty = c(1L, 2L), pch = c(16L, 1L), bty = "n")
  invisible(comparison)
}

occupancy_comparison <- function(P, paths) {
  horizon <- max(paths$widths)
  nstates <- nrow(P)
  time <- seq_len(horizon) - 1L
  start <- paths$ids[paths$first]
  origins <- sort(unique(start))
  n <- rev(cumsum(rev(tabulate(paths$widths, horizon))))
  observed <- matrix(tabulate(sequence(paths$widths) +
                               (paths$ids - 1) * horizon, horizon * nstates),
                     horizon, nstates, dimnames = list(time, rownames(P))) / n

  # Each row counts the starting states of paths ending at that step.
  ending <- matrix(tabulate(paths$widths +
                             (match(start, origins) - 1) * horizon,
                           horizon * length(origins)), horizon)
  active <- colSums(ending)
  conditional <- outer(origins, seq_len(nstates), "==") * 1
  fitted <- observed
  for (step in seq_len(horizon)) {
    fitted[step, ] <- as.numeric((active / n[step]) %*% conditional)
    if (step < horizon) {
      active <- active - ending[step, ]
      conditional <- conditional %*% P
      conditional <- conditional / rowSums(conditional)
    }
  }
  list(time = time, observed = observed, fitted = fitted, n = n)
}
