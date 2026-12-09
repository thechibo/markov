#' Detect explicit missing states or omitted steps in encoded trajectories.
#' @noRd
has_missing_observations <- function(paths) {
  anyNA(paths$ids) || any(vapply(paths$steps, function(step) {
    as.double(step[length(step)]) - as.double(step[1L]) != length(step) - 1L
  }, logical(1)))
}

#' Collect successive observed endpoints within each independent path.
#' @noRd
observed_endpoint_pairs <- function(paths, start = 2L) {
  observed <- which(!is.na(paths$ids))
  group <- findInterval(observed, paths$first)
  initial <- paths$ids[observed[!duplicated(group)]]
  previous <- seq_len(max(0L, length(observed) - 1L))
  from <- observed[previous]
  to <- observed[previous + 1L]
  path <- group[previous + 1L]
  same_path <- group[previous] == path
  keep <- same_path & to - paths$first[path] + 1L >= start
  steps <- if (is.null(paths$steps)) seq_along(paths$ids) else {
    as.double(unlist(paths$steps, use.names = FALSE))
  }
  gap <- steps[to[keep]] - steps[from[keep]]
  if (any(gap >= 2^53)) {
    stop("A gap between observed states is too large to represent exactly.",
         call. = FALSE)
  }
  list(initial = initial, path = path[keep], gap = gap,
       from = paths$ids[from[keep]], to = paths$ids[to[keep]])
}

#' Record binary matrix products and keep their rows normalized.
#' @noRd
transition_power_trace <- function(P, gap) {
  # Row normalization prevents rounding errors from growing with the gap.
  exponents <- gap
  while (exponents[1L] > 1) exponents <- c(floor(exponents[1L] / 2), exponents)
  odd <- exponents %% 2 != 0
  scales <- list(pmax(rowSums(P), 1e-14))
  powers <- list(P / scales[[1L]])
  squares <- list()
  for (i in seq_along(exponents)[-1L]) {
    H <- powers[[i - 1L]]
    S <- H %*% H
    squares[[i]] <- S
    product <- if (odd[i]) S %*% powers[[1L]] else S
    scales[[i]] <- pmax(rowSums(product), 1e-14)
    powers[[i]] <- product / scales[[i]]
  }
  list(powers = powers, scales = scales, squares = squares, odd = odd)
}

#' Differentiate the normalized matrix power by reversing its binary products.
#' @noRd
differentiate_transition_power <- function(P, gap, seed) {
  trace <- transition_power_trace(P, gap)
  powers <- trace$powers
  score <- seed(powers[[length(powers)]])
  gradient <- 0
  G <- score$gradient
  for (i in rev(seq_along(powers)[-1L])) {
    G <- reverse_row_normalization(G, powers[[i]], trace$scales[[i]])
    if (trace$odd[i]) {
      gradient <- gradient + crossprod(trace$squares[[i]], G)
      G <- tcrossprod(G, powers[[1L]])
    }
    H <- powers[[i - 1L]]
    G <- tcrossprod(G, H) + crossprod(H, G)
  }
  list(objective = score$objective,
       gradient = reverse_row_normalization(G + gradient, powers[[1L]], trace$scales[[1L]]))
}

#' Propagate a matrix gradient backwards through row normalization.
#' @noRd
reverse_row_normalization <- function(G, normalized, scale) {
  (G - rowSums(G * normalized) * (scale > 1e-14)) / scale
}

#' Estimate a first-order matrix by maximizing the observed endpoint likelihood.
#' @noRd
fit_missing_transitions <- function(pairs, states) {
  n <- length(pairs$gap)
  if (n == 0L) {
    stop("At least two observed states in the same path are required.",
         call. = FALSE)
  }
  k <- length(states)
  labels <- list(states, states)
  uniform <- matrix(1 / k, k, k, dimnames = labels)
  if (k == 1L) return(uniform)

  cell <- pairs$from + (pairs$to - 1L) * k
  gaps <- sort(unique(pairs$gap))
  counts <- lapply(split(cell, match(pairs$gap, gaps)), tabulate, nbins = k * k)
  cells <- lapply(counts, function(count) which(count > 0L))
  weights <- Map(function(count, index) count[index] / n, counts, cells)
  jacobian <- matrix(rep(diag(k), k), k)
  constraint <- function(p) {
    list(constraints = rowSums(matrix(p, k)) - 1, jacobian = jacobian)
  }

  objective <- function(p) {
    P <- matrix(p, k)
    value <- 0
    gradient <- matrix(0, k, k)
    for (i in seq_along(gaps)) {
      index <- cells[[i]]
      weight <- weights[[i]]
      score <- differentiate_transition_power(P, gaps[i], function(Q) {
        probability <- Q[index]
        # Smooth extension for line searches that try impossible endpoints.
        safe <- pmax(probability, 1e-14)
        distance <- 1 - probability / safe
        G <- matrix(0, k, k)
        G[index] <- -weight * (1 + distance) / safe
        list(objective = sum(weight * (-log(safe) + distance + distance^2 / 2)),
             gradient = G)
      })
      value <- value + score$objective
      gradient <- gradient + score$gradient
    }
    list(objective = value, gradient = as.vector(gradient))
  }

  adjacent <- matrix(tabulate(cell[pairs$gap == 1], k * k), k) + 1
  empirical <- adjacent / rowSums(adjacent)
  persistent <- 0.3 * uniform + 0.7 * diag(k)
  alternating <- 0.3 * uniform + 0.7 * diag(k)[c(2:k, 1L), ]
  candidates <- lapply(list(empirical, persistent, alternating), function(initial) {
    result <- nloptr::nloptr(
      x0 = as.vector(initial), eval_f = objective, lb = rep(0, k * k),
      ub = rep(1, k * k), eval_g_eq = constraint,
      opts = list(algorithm = "NLOPT_LD_SLSQP", xtol_rel = 1e-11,
                  maxeval = 2000L, tol_constraints_eq = rep(1e-12, k))
    )
    P <- matrix(result$solution, k)
    if (any(!is.finite(P)) || any(P < 0) || max(abs(rowSums(P) - 1)) > 1e-8) {
      return(NULL)
    }
    P <- P / rowSums(P)
    score <- objective(P)
    # First-order stationarity on the product of row simplices.
    gradient <- matrix(score$gradient, k)
    gap <- sum(rowSums(P * gradient) - apply(gradient, 1L, min))
    if (gap > 1e-7) return(NULL)
    value <- sum(endpoint_log_probabilities(P, pairs))
    if (!is.finite(value)) return(NULL)
    list(P = P, value = value)
  })
  candidates <- Filter(Negate(is.null), candidates)
  if (!length(candidates)) {
    stop("The missing-data likelihood optimizer did not converge.", call. = FALSE)
  }
  values <- vapply(candidates, `[[`, numeric(1), "value")
  best <- candidates[[which.max(values)]]
  tied <- candidates[(best$value - values) / n <= 1e-9]
  if (any(vapply(tied, function(other) max(abs(best$P - other$P)) > 1e-3, logical(1)))) {
    warning("Distinct transition matrices have effectively the same observed-data likelihood.",
            call. = FALSE)
  }
  dimnames(best$P) <- labels
  best$P
}

#' Score observed endpoints using integer powers of the one-step matrix.
#' @noRd
endpoint_log_probabilities <- function(P, pairs) {
  result <- numeric(length(pairs$gap))
  gaps <- sort(unique(pairs$gap))
  groups <- split(seq_along(result), match(pairs$gap, gaps))
  for (i in seq_along(gaps)) {
    index <- groups[[i]]
    powers <- transition_power_trace(P, gaps[i])$powers
    Q <- powers[[length(powers)]]
    origin <- pairs$from[index]
    destination <- pairs$to[index]
    probability <- Q[cbind(origin, destination)]
    result[index] <- log(probability)
    near_one <- which(probability > 1 - sqrt(.Machine$double.eps))
    if (length(near_one)) {
      other <- Q[origin[near_one], , drop = FALSE]
      other[cbind(seq_along(near_one), destination[near_one])] <- 0
      result[index[near_one]] <- log1p(-rowSums(other))
    }
  }
  result
}
