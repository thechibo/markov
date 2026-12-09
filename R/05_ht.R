# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Hypothesis Tests                                                         ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

#' Test Specified Markov Transition Probabilities
#'
#' @description
#' Test one or more specified transition probabilities jointly using
#' Anderson and Goodman's (1957) Pearson chi-squared test.
#'
#' @param x An indexed [path()], an aligned [paths()] collection, a univariate
#'   [stats::ts()] series, an atomic vector or factor of states in time
#'   order, or an atomic matrix with one independent trajectory per row and
#'   common observation times in columns. Vectors and matrix rows require at least two
#'   observations. With a matrix null, `x` can also be a list of independent
#'   paths of different lengths, as in [fit()]. Missing state
#'   observations are excluded from the accepted input formats.
#' @param ij An atomic vector or factor of length two, with no dimensions or
#'   missing values. Its first entry is the source state and its second is
#'   the destination state. Both must occur in `x`. Entries are state values,
#'   not positions in the state space. Equal entries test a self-transition.
#'   Omit `ij` when supplying a matrix in `p0`.
#' @param p0 A finite numeric probability in \eqn{[0,1]} for `ij`, or a
#'   square numeric matrix with matching, unique state names on its rows
#'   and columns, including every state observed in `x`. Use `NA` to leave
#'   a matrix entry unspecified. Fully specified rows must sum to one.
#'   Specified entries in a partial row must sum to at most one. Row sums
#'   allow rounding error of up to \eqn{10^{-12}}.
#'
#' @details
#' Section 3.1 (pp. 96--97) of Anderson and Goodman (1957) derives tests for
#' specified transition probabilities from their multinomial asymptotic law.
#' Each specified destination forms a category. Unspecified destinations in
#' a tested row are pooled in one other category with the remaining null
#' probability. All-`NA` rows are omitted. For each category \eqn{j} in row
#' \eqn{i}, the expectation is \eqn{E_{ij}=N_i p_{0,ij}}, where \eqn{N_i} is
#' the number of departures from state \eqn{i}. Equation (3.1) gives the
#' row statistic as the sum of \eqn{(O_{ij}-E_{ij})^2/E_{ij}} over positive
#' expectations. Add the row statistics and their degrees of freedom for one
#' joint test. A sampled row contributes one fewer degree of freedom than its
#' number of positive-probability categories. With a fully specified positive
#' matrix on \eqn{m} states and departures from every state, this is
#' \eqn{m(m-1)} degrees of freedom. The test uses no continuity correction.
#'
#' Rows with no observed departures contribute zero to the statistic and its
#' degrees of freedom. At least one tested row must have observed departures.
#' Any observed count in a zero-probability category yields an infinite
#' statistic and p-value zero. If the tested rows have zero degrees of freedom
#' and agree with the null, the statistic is zero and the p-value is one.
#'
#' The model is a time-homogeneous, first-order finite Markov chain. For a
#' single long trajectory, the approximation requires adequate visits to
#' the source state, as under the ergodic setting discussed in Section 5.
#' Counts are pooled across independent paths with a common transition
#' matrix, excluding each path's final observation from departures.
#' For fixed common path lengths, Section 3.1 uses an increasing number of
#' independent paths. The chi-squared calibration warns when a positive
#' expected count in a nondeterministic row is below five.
#'
#' @return An object of class `htest`, printed using the standard R test
#'   format, with `statistic` (named `X-squared`), `parameter` (degrees of
#'   freedom), `p.value`, `method`, and `data.name`. For a matrix null,
#'   `observed` and `expected` are lists of category counts named by
#'   departure state. The pooled category is labeled `other`, with a suffix
#'   if the name duplicates a specified destination. For a scalar null,
#'   those counts are two-element vectors named `to_j` and `other`, and
#'   the result also contains `estimate`, `null.value`, and `alternative`.
#'
#' @references
#' Anderson, T. W., and Goodman, L. A. (1957).
#' Statistical Inference about Markov Chains.
#' \emph{The Annals of Mathematical Statistics}, 28(1), 89--110.
#' \doi{10.1214/aoms/1177707039}.
#' See Section 3.1 for specified-probability tests and Section 5 for a
#' single long chain.
#' @seealso [fit()], [stats::chisq.test()], [stats::prop.test()]
#' @examples
#' x <- rep(c("a", "a", "b", "a", "b", "b"), 20)
#' test_prob(x, ij = c("a", "b"), p0 = 0.5)
#'
#' states <- c("a", "b", "c")
#' x <- rep(c("a", "b", "b", "c", "c", "a"), 30)
#' P0 <- matrix(1 / 3, 3, 3, dimnames = list(states, states))
#' test_prob(x, p0 = P0)
#' P0["a", c("a", "c")] <- NA
#' P0["c", ] <- NA
#' test_prob(x, p0 = P0)
#' @export
test_prob <- function(x, ij = NULL, p0) {
  data_name <- deparse1(substitute(x))
  if (is.null(ij) && is.matrix(p0)) return(test_prob_matrix(x, p0, data_name))

  paths <- if (inherits(x, "markov_paths")) {
    list_trajectory_data(as.list(x))
  } else if (is_indexed_path(x)) {
    list_trajectory_data(list(x))
  } else {
    trajectory_data(validate_trajectories(x))
  }
  ij <- normalize_state_values(ij, "ij")
  validate_finite_states(ij, "ij")
  if (!is.atomic(ij) || !is.null(dim(ij)) || length(ij) != 2L || anyNA(ij)) {
    stop("`ij` must contain exactly two non-missing state values.", call. = FALSE)
  }
  states <- unique(paths$values)
  pair <- match(ij, states)
  if (anyNA(pair)) {
    stop("Both values in `ij` must be states observed in `x`.", call. = FALSE)
  }
  if (!is_plain_numeric(p0) || !is.null(dim(p0)) || length(p0) != 1L ||
      !is.finite(p0) || p0 < 0 || p0 > 1) {
    stop("`p0` must be a single finite numeric probability in [0, 1].",
         call. = FALSE)
  }
  p0 <- as.numeric(p0)
  sequence <- match(paths$values, states)
  from <- sequence[paths$from] == pair[1L]
  departures <- sum(from)
  if (departures == 0) {
    stop("The source state in `ij` has no observed departures.", call. = FALSE)
  }
  successes <- sum(from & sequence[paths$to] == pair[2L])
  estimate <- successes / departures
  observed <- c(to_j = successes, other = departures - successes)
  expected <- setNames(departures * c(p0, 1 - p0), names(observed))
  row <- prob_test_row(observed, expected)
  label <- paste0("p[", paste(as.character(ij), collapse = ", "), "]")
  structure(list(
    statistic = c("X-squared" = row$statistic),
    parameter = c(df = row$df),
    p.value = prob_test_pvalue(row$statistic, row$df, row$small),
    estimate = setNames(estimate, label),
    null.value = setNames(as.numeric(p0), label),
    alternative = "two.sided",
    method = "Anderson-Goodman test of a transition probability",
    data.name = data_name,
    observed = observed,
    expected = expected
  ), class = "htest")
}

#' Perform a joint Pearson test against specified transition rows.
#' @noRd
test_prob_matrix <- function(x, p0, data_name) {
  if (!is.numeric(p0) || is.complex(p0) || any(is.nan(p0)) ||
      any(p0 < 0 | p0 > 1, na.rm = TRUE)) {
    stop("`p0` must contain probabilities in [0, 1] or NA.", call. = FALSE)
  }
  states <- rownames(p0)
  destinations <- colnames(p0)
  if (!length(states) || anyNA(states) || any(!nzchar(states)) ||
      anyDuplicated(states) || anyDuplicated(destinations) ||
      !setequal(states, destinations)) {
    stop("`p0` must have matching, unique state names on its rows and columns.",
         call. = FALSE)
  }
  p0 <- p0[, states, drop = FALSE]
  tested <- which(rowSums(!is.na(p0)) > 0L)
  if (!length(tested)) stop("`p0` must specify at least one probability.", call. = FALSE)
  counts <- trans_counts(x, states = states)

  rows <- lapply(tested, function(i) {
    specified <- !is.na(p0[i, ])
    prob <- p0[i, specified]
    total <- sum(prob)
    partial <- !all(specified)
    tol <- 1e-12
    if (total > 1 + tol || (!partial && total < 1 - tol)) {
      stop(sprintf("Specified probabilities in row %s must %s.", sQuote(states[i]),
                   if (partial) "sum to at most one" else "sum to one"), call. = FALSE)
    }
    if (!partial || total > 1) prob <- prob / total
    observed <- setNames(counts[i, specified], states[specified])
    if (partial) {
      prob <- c(prob, max(0, 1 - total))
      observed <- c(observed, sum(counts[i, !specified]))
      names(observed) <- make.unique(c(states[specified], "other"))
    }
    expected <- setNames(sum(observed) * prob, names(observed))
    c(list(observed = observed, expected = expected), prob_test_row(observed, expected))
  })
  names(rows) <- states[tested]
  observed <- lapply(rows, `[[`, "observed")
  if (sum(vapply(observed, sum, numeric(1))) == 0) {
    stop("No tested state has observed departures.", call. = FALSE)
  }
  statistic <- sum(vapply(rows, `[[`, numeric(1), "statistic"))
  df <- sum(vapply(rows, `[[`, numeric(1), "df"))
  small <- any(vapply(rows, `[[`, logical(1), "small"))
  structure(list(
    statistic = c("X-squared" = statistic), parameter = c(df = df),
    p.value = prob_test_pvalue(statistic, df, small),
    method = "Anderson-Goodman joint test of transition probabilities",
    data.name = data_name, observed = observed, expected = lapply(rows, `[[`, "expected")
  ), class = "htest")
}

#' Compute a Pearson contribution for a row of observed and expected counts.
#' @noRd
prob_test_row <- function(observed, expected) {
  positive <- expected > 0
  df <- max(0, sum(positive) - 1)
  statistic <- if (any(observed[!positive] > 0)) {
    Inf
  } else {
    sum(((observed[positive] - expected[positive]) / sqrt(expected[positive]))^2)
  }
  list(statistic = statistic, df = df, small = df > 0 && any(expected[positive] < 5))
}

#' Convert a Pearson statistic to a p-value using the test's support checks.
#' @noRd
prob_test_pvalue <- function(statistic, df, small) {
  if (is.infinite(statistic)) return(0)
  if (small) {
    warn_small_expected_counts()
  }
  if (df == 0) return(1)
  stats::pchisq(statistic, df = df, lower.tail = FALSE)
}

#' Test Constancy of Markov Transition Probabilities across Time
#'
#' @description
#' Test whether independent Markov trajectories share a transition matrix
#' that is constant across observation times, using the Pearson test in
#' Section 3.2 of Anderson and Goodman (1957), Equation (3.8).
#'
#' @param x An atomic matrix with one independent trajectory per row and
#'   common observation times in columns, an aligned [paths()] collection,
#'   or a list of indexed [path()] objects or univariate `ts` series on
#'   a shared grid. Supply at least two
#'   paths with three observations each. Missing values are rejected.
#' @param ij State values identifying the transitions to test. Supply a
#'   length-two vector or factor for a single transition, or a two-column
#'   matrix with one distinct transition per row. The first value is the
#'   source and the second is the destination. The default `NULL` tests
#'   the entire transition matrix.
#'
#' @details
#' Write \eqn{T = \mathrm{ncol}(x)-1} for the number of transition times and
#' \eqn{m} for the number of observed states. Let \eqn{N_{ij}(t)} count paths
#' making transition \eqn{i\to j} at time \eqn{t}, and let
#' \eqn{N_i(t-1)=\sum_j N_{ij}(t)}. Under the null, the pooled estimate is
#' \deqn{\widehat p_{ij} = \frac{\sum_t N_{ij}(t)}{\sum_t N_i(t-1)}.}
#' The statistic is
#' \deqn{X^2 = \sum_{i,j,t}
#'   \frac{(N_{ij}(t)-N_i(t-1)\widehat p_{ij})^2}
#'        {N_i(t-1)\widehat p_{ij}}.}
#' If `ij` specifies only some destinations for a source state, pool the
#' remaining destinations into an `other` category and apply Equation (3.6)
#' to the resulting table. Sources absent from `ij` are omitted. For a
#' tested source with \eqn{k_i} categories, the test adds \eqn{(k_i-1)(T-1)}
#' degrees of freedom. This gives \eqn{T-1} for a single transition and
#' \eqn{m(m-1)(T-1)} for the full matrix. The alternative allows a different
#' distribution for the tested categories at each time. Paths must be
#' independent, with dependence allowed within each path. The approximation is for increasing
#' numbers of paths with fixed \eqn{m} and \eqn{T}, positive transition
#' probabilities, and growing origin counts at every transition time.
#'
#' This implementation requires at least two observed states, a positive
#' origin count at each transition time for every tested source, and positive
#' pooled counts for every tested category, including a pooled `other`
#' category when present. Empty margins cause an error. A warning is
#' issued when any expected cell count is below five. No continuity correction
#' is applied. Reject at a chosen significance level when the p-value is below
#' that level. This tests time homogeneity, not equality of the initial and
#' stationary distributions.
#'
#' @return An object of class `htest`, with components `statistic` (named
#'   `X-squared`), `parameter` (degrees of freedom), `p.value`, `method`, and
#'   `data.name`. When `ij = NULL`, `estimate` is the pooled transition
#'   matrix, and `observed` and `expected` are arrays indexed by source state,
#'   destination state, and transition time. Indexed paths use destination
#'   steps or original observation times as the labels. With `ij`,
#'   these three components are named lists by source state. Each estimate
#'   is a vector of pooled category probabilities, and each count matrix
#'   has categories in rows and transition times in columns. The pooled
#'   category is labeled `other`, with a suffix if needed to keep names
#'   unique. State order is first appearance when reading paths row by row.
#'
#' @references
#' Anderson, T. W., and Goodman, L. A. (1957).
#' Statistical Inference about Markov Chains.
#' \emph{The Annals of Mathematical Statistics}, 28(1), 89--110.
#' \doi{10.1214/aoms/1177707039}.
#' Section 3.2, especially Equations (3.6) and (3.8).
#' @seealso [test_prob()], [fit()], [stats::chisq.test()]
#' @examples
#' # Repeated copies of all binary paths of length three.
#' paths <- as.matrix(expand.grid(start = c("a", "b"),
#'                               middle = c("a", "b"), end = c("a", "b")))
#' x <- paths[rep(seq_len(nrow(paths)), each = 10), ]
#' test_const(x)
#' test_const(x, ij = c("a", "b"))
#' test_const(x, ij = rbind(c("a", "b"), c("b", "b")))
#' @export
test_const <- function(x, ij = NULL) {
  data_name <- deparse1(substitute(x))
  index <- NULL
  if (inherits(x, "markov_paths") ||
      (is.list(x) && !is_indexed_path(x) && length(x) &&
       all(vapply(x, is_indexed_path, logical(1))))) {
    rows <- lapply(as.list(x), as.path)
    reference <- rows[[1L]]
    if (!all(vapply(rows, same_path_grid, logical(1), y = reference))) {
      stop("Indexed paths in `x` must share the same observation steps and time grid.",
           call. = FALSE)
    }
    data <- list_trajectory_data(rows)
    index <- if (is.null(reference$time)) reference$step else reference$time
    x <- matrix(as.vector(data$values), nrow = length(data$widths), byrow = TRUE)
  } else if (is_indexed_path(x)) {
    as.path(x)
    stop("`x` must have at least two paths and three observation times.", call. = FALSE)
  }
  x <- validate_trajectories(x)
  if (!is.matrix(x) || nrow(x) < 2L || ncol(x) < 3L) {
    stop("`x` must be a matrix with at least two paths and three observation times.",
         call. = FALSE)
  }
  states <- unique(as.vector(t(x)))
  m <- length(states)
  if (m < 2L) {
    stop("At least two observed states are required.", call. = FALSE)
  }
  times <- ncol(x) - 1L
  sequence <- matrix(match(x, states), nrow = nrow(x))
  labels <- trajectory_labels(states)
  time_names <- if (is.null(index)) as.character(seq_len(times)) else trajectory_labels(index[-1L])
  selected <- transition_test_pairs(ij, states)
  sources <- as.integer(names(selected))
  origins <- as.vector(sequence[, seq_len(times), drop = FALSE])
  destinations <- as.vector(sequence[, -1L, drop = FALSE])
  groups <- split(seq_along(origins), factor(origins, levels = sources))
  rows <- Map(function(positions, to) {
    category <- match(destinations[positions], to, nomatch = length(to) + 1L)
    categories <- labels[to]
    if (length(to) < m) categories <- make.unique(c(categories, "other"))
    k <- length(categories)
    time <- (positions - 1L) %/% nrow(x)
    observed <- matrix(tabulate(category + k * time, nbins = k * times), k, times,
                       dimnames = list(to = categories, time = time_names))
    pooled <- rowSums(observed)
    departures <- colSums(observed)
    if (any(departures == 0) || any(pooled == 0)) {
      stop(paste("The test requires positive origin counts at every time and",
                 "positive pooled counts for every tested category."), call. = FALSE)
    }
    estimate <- pooled / sum(pooled)
    expected <- outer(estimate, departures)
    dimnames(expected) <- dimnames(observed)
    row <- prob_test_row(observed, expected)
    list(estimate = estimate, observed = observed, expected = expected,
         statistic = row$statistic, df = (k - 1) * (times - 1), small = row$small)
  }, groups, selected)
  names(rows) <- labels[sources]
  statistic <- sum(vapply(rows, `[[`, numeric(1), "statistic"))
  df <- sum(vapply(rows, `[[`, numeric(1), "df"))
  small <- any(vapply(rows, `[[`, logical(1), "small"))
  estimate <- lapply(rows, `[[`, "estimate")
  observed <- lapply(rows, `[[`, "observed")
  expected <- lapply(rows, `[[`, "expected")
  if (is.null(ij)) {
    estimate <- do.call(rbind, estimate)
    dimnames(estimate) <- list(from = labels, to = labels)
    observed <- aperm(simplify2array(observed), c(3L, 1L, 2L))
    expected <- aperm(simplify2array(expected), c(3L, 1L, 2L))
    dimnames(observed) <- dimnames(expected) <- list(from = labels, to = labels,
                                                   time = time_names)
    storage.mode(observed) <- "double"
  }
  structure(list(
    statistic = c("X-squared" = statistic),
    parameter = c(df = df),
    p.value = prob_test_pvalue(statistic, df, small),
    method = "Anderson-Goodman test of constant transition probabilities",
    data.name = data_name,
    estimate = estimate,
    observed = observed,
    expected = expected
  ), class = "htest")
}

#' Resolve origin and destination pairs for transition tests.
#' @noRd
transition_test_pairs <- function(ij, sources, destinations = sources) {
  if (is.null(ij)) {
    indices <- seq_along(sources)
    return(setNames(rep(list(seq_along(destinations)), length(indices)), indices))
  }
  ij <- normalize_state_values(ij, "ij")
  pair <- is.null(dim(ij)) && length(ij) == 2L
  pairs <- is.matrix(ij) && ncol(ij) == 2L && nrow(ij) > 0L
  validate_finite_states(ij, "ij")
  if (!is.atomic(ij) || !(pair || pairs) || anyNA(ij)) {
    stop("`ij` must be a state pair or a two-column matrix of non-missing pairs.",
         call. = FALSE)
  }
  if (pair) ij <- matrix(ij, nrow = 1L)
  indices <- cbind(match(ij[, 1L], sources), match(ij[, 2L], destinations))
  if (anyNA(indices)) {
    stop("`ij` must identify valid source histories or states and destination states observed in `x`.",
         call. = FALSE)
  }
  if (anyDuplicated(indices, MARGIN = 1L)) {
    stop("`ij` must contain distinct transition pairs.", call. = FALSE)
  }
  lapply(split(indices[, 2L], indices[, 1L]), sort)
}

#' Test Homogeneity of Markov Transition Probabilities across Groups
#'
#' Test whether independent groups share the same transition probabilities
#' for a specified Markov order.
#'
#' @param x A list with at least two independent groups. Each group can be
#'   one path, a matrix with one independent path per row, or a list of
#'   independent paths of different lengths, as in [fit()]. All groups
#'   must use the same state type. Paths with at most `order` observations
#'   contribute no transitions.
#' @param order A single positive integer giving the common Markov order.
#' @param ij An optional pair or two-column matrix of distinct pairs, as in
#'   [test_const()]. The first column gives departure states (order one)
#'   or encoded histories such as `"a-b"` (higher orders). The second gives
#'   original destination states. Use `NULL` to test every transition.
#' @param states Optional common state alphabet, as in [fit()]. Defaults
#'   to the states observed across all groups. At least two states are
#'   required. State labels cannot contain `-` for higher orders.
#' @param method `"pearson"` (default) for Pearson's chi-squared test or
#'   `"lr"` for the likelihood-ratio test.
#'
#' @details Under the null, groups share the distribution of the next
#'   state given the departure history. The test conditions on the first
#'   `order` observations of each path and pools transitions within each
#'   group. If only some destinations for a history are tested, the other
#'   destinations are pooled into one category.
#'
#'   Let \eqn{N_{hgj}} denote counts for departure history \eqn{h}, group
#'   \eqn{g}, and destination category \eqn{j}. The pooled null gives
#'   \eqn{E_{hgj} = N_{hg+} N_{h+j} / N_{h++}}. Pearson's statistic sums
#'   \eqn{(N_{hgj} - E_{hgj})^2/E_{hgj}} (Anderson and Goodman, 1957,
#'   Equation 3.25). The likelihood-ratio statistic sums
#'   \eqn{2N_{hgj}\log(N_{hgj}/E_{hgj})} over positive observed counts.
#'   With \eqn{s} groups and \eqn{k_h} tested categories for a history, that
#'   history contributes \eqn{(s-1)(k_h-1)} degrees of freedom. The full
#'   test has \eqn{m^r(s-1)(m-1)} degrees of freedom for \eqn{m} states and
#'   order \eqn{r}. No continuity correction is used.
#'
#'   Both statistics use an asymptotic chi-squared distribution. The
#'   full-support calibration requires departures from every tested
#'   history in each group and a positive pooled count for every tested
#'   category. An empty margin produces an error and expected counts below
#'   five trigger a warning. The approximation requires adequate counts
#'   from many independent paths or long positively regular chains.
#'
#' @return An `htest` object with the statistic, degrees of freedom, and
#'   p-value. The `estimate`, `observed`, and `expected` components are
#'   named lists indexed by departure history. For each history, `estimate`
#'   gives the pooled destination probabilities, and the count matrices
#'   have destination categories in rows and groups in columns. The pooled
#'   category is labeled `other`, with a suffix if needed for uniqueness.
#' @references
#' Anderson, T. W., and Goodman, L. A. (1957). Statistical inference about
#' Markov chains. \emph{The Annals of Mathematical Statistics}, 28(1), 89--110.
#' \doi{10.1214/aoms/1177707039}. See Section 3.4, p. 103.
#' @seealso [test_const()], [test_prob()], [test_order()]
#' @examples
#' paths <- as.matrix(expand.grid(from = c("a", "b"), to = c("a", "b")))
#' groups <- list(control = paths[rep(1:4, c(25, 15, 15, 25)), ],
#'                treatment = paths[rep(1:4, c(15, 25, 25, 15)), ])
#' test_homog(groups)
#' test_homog(groups, ij = c("a", "b"), method = "lr")
#' @export
test_homog <- function(x, order = 1L, ij = NULL, states = NULL,
                       method = c("pearson", "lr")) {
  data_name <- deparse1(substitute(x))
  if (!is.list(x) || is_indexed_path(x) || !is.null(dim(x)) || length(x) < 2L) {
    stop("`x` must be a list of at least two groups.", call. = FALSE)
  }
  order <- validate_chain_order(order)
  method <- match.arg(method)
  group_names <- if (is.null(names(x))) as.character(seq_along(x)) else names(x)
  groups <- lapply(x, function(group) {
    if (inherits(group, "markov_paths")) return(as.list(group))
    if (is_indexed_path(group)) return(list(group))
    if (is.list(group) && is.null(dim(group))) {
      if (!length(group)) stop("Every group must contain at least one path.", call. = FALSE)
      return(group)
    }
    group <- validate_trajectories(group)
    if (is.matrix(group)) lapply(seq_len(nrow(group)), function(i) group[i, ]) else list(group)
  })
  paths <- observed_paths(unlist(groups, recursive = FALSE, use.names = FALSE), states)
  m <- length(paths$states)
  if (m < 2L) stop("At least two states are required for homogeneity testing.", call. = FALSE)
  if (order > 1L) validate_history_labels(paths$states)

  outcomes <- which(sequence(paths$widths) > order)
  group <- rep.int(rep.int(seq_along(x), lengths(groups)), pmax(0L, paths$widths - order))
  if (any(tabulate(group, nbins = length(x)) == 0)) {
    stop("Every group must contribute at least one transition.", call. = FALSE)
  }
  history <- rep.int(1L, length(outcomes))
  for (lag in seq_len(order)) {
    history <- group_pairs(paths$ids[outcomes - lag], history)
  }
  first <- outcomes[!duplicated(history)]
  if (is.null(ij) && length(first) < m^order) {
    stop("The full test requires departures from every possible history.", call. = FALSE)
  }
  components <- lapply(rev(seq_len(order)), function(lag) {
    paths$states[paths$ids[first - lag]]
  })
  histories <- do.call(paste, c(components, list(sep = "-")))
  to_values <- paths$states
  if (is.null(states) && is.numeric(paths$values)) to_values <- sort(unique(paths$values))
  if (is.numeric(states)) to_values <- states
  from_values <- if (order == 1L) to_values[paths$ids[first - 1L]] else histories
  selected <- transition_test_pairs(ij, from_values, to_values)
  positions <- split(seq_along(history), factor(history, levels = as.integer(names(selected))))
  next_state <- paths$ids[outcomes]
  rows <- Map(function(at, to) {
    category <- match(next_state[at], to, nomatch = length(to) + 1L)
    categories <- paths$states[to]
    if (length(to) < m) categories <- make.unique(c(categories, "other"))
    k <- length(categories)
    observed <- matrix(tabulate(category + k * (group[at] - 1L), nbins = k * length(x)),
                       nrow = k, dimnames = list(to = categories, group = group_names))
    pooled <- rowSums(observed)
    departures <- colSums(observed)
    if (any(departures == 0) || any(pooled == 0)) {
      stop(paste("The test requires positive departure counts in every group for each",
                 "tested history and positive pooled counts for every tested category."),
           call. = FALSE)
    }
    estimate <- pooled / sum(pooled)
    expected <- outer(estimate, departures)
    dimnames(expected) <- dimnames(observed)
    statistic <- if (method == "pearson") {
      prob_test_row(observed, expected)$statistic
    } else {
      positive <- observed > 0
      max(0, 2 * sum(observed[positive] * log(observed[positive] / expected[positive])))
    }
    list(estimate = estimate, observed = observed, expected = expected,
         statistic = statistic, df = (k - 1) * (length(x) - 1), small = any(expected < 5))
  }, positions, selected)
  names(rows) <- histories[as.integer(names(selected))]
  statistic <- sum(vapply(rows, `[[`, numeric(1), "statistic"))
  df <- sum(vapply(rows, `[[`, numeric(1), "df"))
  small <- any(vapply(rows, `[[`, logical(1), "small"))
  structure(list(
    statistic = setNames(statistic, if (method == "pearson") "X-squared" else "G-squared"),
    parameter = c(df = df),
    p.value = prob_test_pvalue(statistic, df, small),
    method = paste("Anderson-Goodman", if (method == "pearson") "Pearson" else "likelihood-ratio",
                   "test of transition homogeneity across groups"),
    data.name = data_name,
    estimate = lapply(rows, `[[`, "estimate"),
    observed = lapply(rows, `[[`, "observed"),
    expected = lapply(rows, `[[`, "expected")
  ), class = "htest")
}

#' Test the Order of a Markov Chain
#'
#' Test whether a finite, time-homogeneous Markov chain needs a longer
#' history to model its next-state probabilities. The default compares
#' order one with order two.
#'
#' @param x Observed paths in the formats accepted by [fit()]. Paths must
#'   be independent and may have different lengths. A path with at most
#'   `alternative` observations contributes no outcomes.
#' @param order A single nonnegative integer giving the null order.
#'   Order zero assumes independent observations with a common distribution.
#' @param alternative A single integer greater than `order` giving the order
#'   of the larger model. Defaults to `order + 1`.
#' @param method `"lr"` (default) for the likelihood-ratio test or `"pearson"`
#'   for Pearson's chi-squared test. Neither uses a continuity correction.
#' @param states Optional common alphabet, as in [fit()]. Defaults to all
#'   states observed in `x`. At least two states are required. Labels cannot
#'   contain `-` when `alternative` is greater than one.
#'
#' @details Let \eqn{u} and \eqn{r} be the null and alternative orders, with
#'   \eqn{u<r}. Both models condition on the first \eqn{r} observations of
#'   each path and use outcomes from position \eqn{r+1} onward. Counts are
#'   pooled over time and across paths, without joining paths. For an
#'   \eqn{r}-state history \eqn{h}, its suffix \eqn{s} of length \eqn{u},
#'   and outcome \eqn{j}, the null expectation is
#'   \eqn{E_{hj}=N_{h+}N_{sj}/N_{s+}}, using counts from that common window.
#'   If \eqn{u=0}, all histories share a single suffix.
#'
#'   The statistics from Anderson and Goodman (1957), Section 3.3,
#'   are \eqn{2\sum_{h,j} N_{hj}\log(N_{hj}/E_{hj})} (Equation 3.24)
#'   and \eqn{\sum_{h,j}(N_{hj}-E_{hj})^2/E_{hj}} (Equation 3.21 summed
#'   over suffixes). Zero observed cells contribute zero to the
#'   likelihood-ratio statistic and \eqn{E_{hj}} to Pearson's statistic.
#'   Both use an asymptotic chi-squared distribution with
#'   \eqn{(m^r-m^u)(m-1)} degrees of freedom for \eqn{m} states.
#'
#'   The full-support calibration requires positive departure counts for
#'   all alternative histories and positive counts for every outcome in
#'   each null history. Empty margins produce an error. An expected count
#'   below five produces a warning. The approximation is for many
#'   independent paths with adequate history counts or a long positively
#'   regular chain (Section 5).
#'
#' @return An object of class `htest` with the statistic, degrees of freedom,
#'   p-value, method and data name. The `null.value` component gives the
#'   null order, `order` gives the alternative order, and `nobs` gives the
#'   number of outcomes used by both models.
#' @references
#' Anderson, T. W., and Goodman, L. A. (1957). Statistical inference about
#' Markov chains. \emph{The Annals of Mathematical Statistics}, 28(1), 89--110.
#' \doi{10.1214/aoms/1177707039}.
#' @seealso [select_order()], [test_const()], [test_prob()]
#' @examples
#' paths <- as.matrix(expand.grid(old = c("a", "b"), recent = c("a", "b")))
#' paths <- cbind(paths, next_state = paths[, "old"])
#' paths <- paths[rep(seq_len(nrow(paths)), each = 20), ]
#' test_order(paths)
#' test_order(paths, method = "pearson")
#' @export
test_order <- function(x, order = 1L, alternative = order + 1,
                       method = c("lr", "pearson"), states = NULL) {
  data_name <- deparse1(substitute(x))
  if (!is_nonnegative_order(order)) {
    stop("`order` must be a single nonnegative integer.", call. = FALSE)
  }
  if (!is_nonnegative_order(alternative) || alternative <= order) {
    stop("`alternative` must be a single integer greater than `order`.",
         call. = FALSE)
  }
  method <- match.arg(method)
  paths <- observed_paths(x, states)
  m <- length(paths$states)
  if (m < 2L) stop("At least two states are required for Markov order testing.", call. = FALSE)
  if (alternative > 1L) validate_history_labels(paths$states)
  outcomes <- which(sequence(paths$widths) > alternative)
  nobs <- length(outcomes)
  if (!nobs) {
    stop("No outcomes remain after conditioning on the initial history.",
         call. = FALSE)
  }
  full_histories <- m^alternative
  null_cells <- m^(order + 1)
  if (max(full_histories, null_cells) > nobs) order_empty_margins()

  history <- rep.int(1L, nobs)
  for (lag in seq_len(alternative)) {
    if (lag == order + 1) suffix <- history
    history <- group_pairs(paths$ids[outcomes - lag], history)
  }
  next_state <- paths$ids[outcomes]
  pooled <- group_pairs(suffix, next_state)
  departures <- tabulate(history)
  pooled_counts <- tabulate(pooled)
  if (length(departures) < full_histories || length(pooled_counts) < null_cells) {
    order_empty_margins()
  }

  suffix_departures <- tabulate(suffix)
  history_suffix <- suffix[!duplicated(history)]
  cell_suffix <- suffix[!duplicated(pooled)]
  min_expected <- tapply(departures, history_suffix, min) *
    (tapply(pooled_counts, cell_suffix, min) / suffix_departures)
  if (any(min_expected < 5)) {
    warn_small_expected_counts()
  }

  joint <- group_pairs(history, next_state)
  counts <- tabulate(joint)
  first <- !duplicated(joint)
  parent <- history[first]
  null_count <- pooled_counts[pooled[first]]
  expected <- departures[parent] * (null_count / suffix_departures[suffix[first]])
  if (method == "lr") {
    statistic <- c("G-squared" = max(0, 2 * sum(counts * log(counts / expected))))
  } else {
    # In each history, recover the expected mass in cells with zero count.
    covered <- rowsum(as.double(null_count), parent, reorder = FALSE)[, 1L]
    totals <- suffix_departures[history_suffix]
    missing <- sum(departures * ((totals - covered) / totals))
    statistic <- c("X-squared" = sum(((counts - expected) / sqrt(expected))^2) + missing)
  }

  df <- chain_df(m, alternative) - chain_df(m, order)
  method_name <- if (method == "lr") "likelihood-ratio" else "Pearson"
  structure(list(
    statistic = statistic,
    parameter = c(df = df),
    p.value = stats::pchisq(unname(statistic), df = df, lower.tail = FALSE),
    method = sprintf("Anderson-Goodman %s test (order %d vs %d)",
                     method_name, order, alternative),
    data.name = data_name,
    null.value = c(order = order),
    order = alternative,
    nobs = nobs
  ), class = "htest")
}

#' Report insufficient transition support for a test of Markov order.
#' @noRd
order_empty_margins <- function() {
  stop(paste("The test requires positive departures for every alternative",
             "history and positive counts for every outcome within each null history."),
       call. = FALSE)
}

#' Test Geometric Sojourn Times
#'
#' Test whether consecutive runs in a selected state agree with the geometric
#' law implied by a time-homogeneous first-order Markov chain.
#'
#' @param x An observed trajectory, a matrix with one independent trajectory
#'   per row, or a list of independent trajectories of possibly unequal
#'   lengths, as in [fit()]. Observations must be equally spaced and states
#'   must be non-missing.
#' @param state A single observed state label. At least two observed exits
#'   from this state are required.
#' @param R A single positive integer giving the number of bootstrap
#'   replicates. Use [set.seed()] before calling for reproducibility.
#'
#' @details A sojourn is a run of consecutive observations in the same state
#'   within one trajectory. Under the null, the chance of leaving the state
#'   at the next step is a constant \eqn{p=1-P_{ii}}. The duration \eqn{D}
#'   counts observations starting at 1 and has CDF
#'   \eqn{F_p(d)=1-(1-p)^d}.
#'
#'   The initial run is measured from the first observation. Under the
#'   geometric null, the remaining duration has the same law as a new run.
#'   The final run is right-censored because its exit is unobserved. A
#'   terminal run of observed length \eqn{c} contributes \eqn{c-1}
#'   observed stay transitions. The fitted exit probability is the number
#'   of observed exits divided by the number of observed stay and exit
#'   transitions from the selected state.
#'
#'   At each observed at-risk age \eqn{d}, the empirical survivor function
#'   multiplies the preceding survivor probability by \eqn{1-e_d/r_d},
#'   where \eqn{e_d} counts exits and \eqn{r_d} counts runs with an observed
#'   stay or exit at age \eqn{d}. The Kolmogorov--Smirnov discrepancy is
#'   the maximum absolute gap between the corresponding empirical CDF and
#'   the fitted geometric CDF over those ages, scaled by the square root
#'   of the number of runs with at least one observed transition.
#'   Use [sojourn_summary()] to inspect the runs, risk sets, and survivor
#'   probabilities used to calculate the observed discrepancy.
#'
#'   This adapts the discrete empirical-CDF bootstrap of Henze (1996) and
#'   the sojourn test of Campillo et al. (2014, Section 4.1 and the
#'   parametric bootstrap appendix). The bootstrap simulates whole paths
#'   from the fitted chain with the original starting states and lengths.
#'   It re-estimates the exit probability and recomputes the discrepancy
#'   with the same censoring rules in each replicate. As in [fit()], a
#'   state seen only at path ends is treated as absorbing in the simulator.
#'   Replicates with no observed exit have discrepancy zero, including
#'   replicates with no observed transitions from the selected state.
#'   If \eqn{b} of the \eqn{R} bootstrap discrepancies are at least as
#'   large as the observed one, the approximate p-value is
#'   \eqn{(b+1)/(R+1)}. The test assesses duration fit in one state under
#'   the first-order model.
#'
#' @return An object of class \code{htest} containing the statistic, the
#'   bootstrap replicate count as \code{parameter}, the p-value, the fitted
#'   exit probability as \code{estimate}, the method and data names, and
#'   the tested \code{state}. \code{nobs} counts runs with at least one
#'   observed transition and \code{n_exits} counts observed exits.
#' @references
#' Henze, N. (1996). Empirical-distribution-function goodness-of-fit tests
#' for discrete models. \emph{The Canadian Journal of Statistics},
#' 24(1), 81--93. \doi{10.2307/3315691}.
#'
#' Campillo, F., Herve, D., Raherinirina, A., and Rakotozafy, R. (2014).
#' Markov analysis of land use dynamics: A case study in Madagascar.
#' \emph{Revue Africaine de Recherche en Informatique et Mathematiques
#' Appliquees}, 17, 1--22. \doi{10.46298/arima.1964}.
#' @seealso [sojourn_summary()], [test_order()], [fit()], [sim()]
#' @examples
#' paths <- list(c("a", "a", "b", "a", "b"),
#'               c("b", "a", "a", "a", "b", "a", "a"))
#' sojourn_summary(paths, state = "a")$curve
#' set.seed(42)
#' test_sojourn(paths, state = "a", R = 49)
#' @export
test_sojourn <- function(x, state, R = 999L) {
  if (length(R) != 1L || !is.null(dim(R)) || is.complex(R) ||
      !is_positive_integer(R)) {
    stop("`R` must be a single positive integer.", call. = FALSE)
  }

  paths <- observed_paths(x)
  index <- sojourn_state_index(state, paths)
  label <- paths$states[index]
  observed <- sojourn_discrepancy(paths, index)
  if (observed$n_exits < 2L) {
    stop("The selected state must have at least two observed exits.", call. = FALSE)
  }

  model <- fit(x)
  starts <- paths$states[paths$ids[paths$first]]
  simulated <- replicate(R, {
    sample_paths <- sim(paths$widths, model, initial = starts)
    indexed <- observed_paths(sample_paths, paths$states)
    sojourn_discrepancy(indexed, index)$statistic
  })

  structure(list(
    statistic = c("D" = observed$statistic),
    parameter = c(R = R),
    p.value = (1 + sum(simulated >= observed$statistic)) / (R + 1),
    estimate = c("exit probability" = observed$prob),
    method = "Geometric sojourn goodness-of-fit test (parametric bootstrap)",
    data.name = sprintf("%s (state %s)", deparse1(substitute(x)), sQuote(label)),
    state = label,
    nobs = observed$nobs,
    n_exits = observed$n_exits
  ), class = "htest")
}

#' Summarize Sojourn Times in a Markov Chain
#'
#' Compare observed runs in one state with the fitted geometric law of a
#' time-homogeneous first-order Markov chain.
#'
#' @inheritParams test_sojourn
#' @param state A single observed state label.
#' @details A run starts at the first observation in the selected state or
#'   when a path enters that state. Its observed duration counts observations
#'   in the run. An initial run is measured from the first observation. Under
#'   the geometric law, the remaining duration has the same distribution as
#'   a new run. A final run of observed length \eqn{c} is right-censored and
#'   contributes \eqn{c-1} observed stays. A run with an observed exit at age
#'   \eqn{d} contributes \eqn{d-1} stays and one exit.
#'
#'   The fitted exit probability \eqn{p} is the number of observed exits divided
#'   by all observed transitions from the selected state. At age \eqn{d},
#'   the risk set contains runs with an observed stay or exit at that age.
#'   The empirical survivor probability \eqn{\Pr(D > d)} is the product-limit
#'   estimate of Kaplan and Meier (1958), obtained by multiplying the previous
#'   survivor probability by one minus the fraction of that risk set that exits.
#'   The fitted survivor probability is \eqn{(1-p)^d}.
#'
#'   [test_sojourn()] uses the same fitted and empirical curves to compute its
#'   discrepancy statistic and obtains a p-value by parametric bootstrap.
#'   The summary also describes states with fewer than two observed exits.
#' @return A list with `state`, the selected state label, `exit_prob`, the
#'   fitted exit probability, and two data frames.
#'   * `runs` has one row per observed run in path order. `path` is the input
#'     path index, and `start` and `end` are the first and last observation
#'     positions within that path, starting at one. `duration` counts observed
#'     states in the run. `exit_observed` flags runs with an observed exit, and
#'     `destination` gives the next state label or `NA` for a right-censored run.
#'   * `curve` has one row per age with a nonempty risk set. Its columns are
#'     `age`, `at_risk`, `exits`, `empirical_survivor`, and `fitted_survivor`.
#'     When stays are observed and there are zero exits, `exit_prob` is zero
#'     and both survivor curves equal one. When the selected state has no
#'     observed departures or stays, `exit_prob` is `NA` and `curve` is empty.
#' @references
#' Kaplan, E. L., and Meier, P. (1958). Nonparametric estimation from
#' incomplete observations. \emph{Journal of the American Statistical
#' Association}, 53(282), 457--481. \doi{10.1080/01621459.1958.10501452}.
#' @seealso [test_sojourn()], [fit()]
#' @examples
#' paths <- list(c("a", "a", "b", "a", "b"),
#'               c("b", "a", "a", "a", "b", "a", "a"))
#' durations <- sojourn_summary(paths, state = "a")
#' durations$runs
#' durations$curve
#' @export
sojourn_summary <- function(x, state) {
  paths <- observed_paths(x)
  index <- sojourn_state_index(state, paths)
  runs <- sojourn_runs(paths, index)
  path <- findInterval(runs$start, paths$first)
  offset <- paths$first[path] - 1L
  destination <- rep(NA_character_, length(path))
  destination[runs$event] <- paths$states[paths$ids[runs$end[runs$event] + 1L]]
  observed <- data.frame(path = path, start = runs$start - offset,
                         end = runs$end - offset, duration = runs$end - runs$start + 1L,
                         exit_observed = runs$event, destination = destination)
  fit <- sojourn_curve(runs)
  list(state = paths$states[index], exit_prob = fit$prob, runs = observed,
       curve = as.data.frame(fit$curve))
}

#' Resolve a selected state to its index in the observed paths.
#' @noRd
sojourn_state_index <- function(state, paths) {
  state <- normalize_state_values(state, "state")
  validate_finite_states(state, "state")
  if (length(state) != 1L || !is.atomic(state) || !is.null(dim(state)) ||
      is.na(state)) {
    stop("`state` must be a single observed state label.", call. = FALSE)
  }
  index <- if (is.numeric(state) && is.numeric(paths$values)) {
    paths$ids[match(state, paths$values)]
  } else {
    match(as.character(state), paths$states)
  }
  if (is.na(index)) stop("`state` must be observed in `x`.", call. = FALSE)
  index
}

#' Locate within-path runs and record their follow-up and observed exits.
#' @noRd
sojourn_runs <- function(paths, index) {
  in_state <- paths$ids == index
  from <- in_state[paths$from]
  to <- in_state[paths$to]
  exits <- paths$from[from & !to]
  entries <- paths$to[!from & to]
  last <- paths$first + (paths$widths - 1L)
  censored <- last[in_state[last]]

  start <- sort(c(paths$first[in_state[paths$first]], entries))
  endpoints <- c(exits, censored)
  position <- order(endpoints)
  end <- endpoints[position]
  event <- position <= length(exits)
  list(start = start, end = end, event = event, followup = end - start + event)
}

#' Construct the empirical and fitted survivor curves from sojourn runs.
#' @noRd
sojourn_curve <- function(runs) {
  age <- seq_len(max(0L, runs$followup))
  at_risk <- rev(cumsum(rev(tabulate(runs$followup, length(age)))))
  exits <- tabulate(runs$followup[runs$event], length(age))
  prob <- if (length(age)) sum(exits) / sum(runs$followup) else NA_real_
  empirical <- cumprod(1 - exits / at_risk)
  fitted <- if (length(age) && prob > 0) {
    stats::pgeom(age - 1L, prob, lower.tail = FALSE)
  } else {
    rep(1, length(age))
  }
  list(prob = prob, curve = list(age = age, at_risk = at_risk, exits = exits,
                                 empirical_survivor = empirical, fitted_survivor = fitted))
}

#' Measure the scaled difference between empirical and fitted sojourn curves.
#' @noRd
sojourn_discrepancy <- function(paths, index) {
  runs <- sojourn_runs(paths, index)
  n <- sum(runs$followup > 0L)
  n_exits <- sum(runs$event)
  if (n_exits == 0L) {
    return(list(statistic = 0, prob = 0, nobs = n, n_exits = 0L))
  }
  fit <- sojourn_curve(runs)
  gap <- max(abs(fit$curve$empirical_survivor - fit$curve$fitted_survivor))
  list(statistic = sqrt(n) * gap, prob = fit$prob, nobs = n, n_exits = n_exits)
}

#' Warn when low expected counts weaken the chi-squared approximation.
#' @noRd
warn_small_expected_counts <- function() {
  warning("Chi-squared approximation may be incorrect: expected counts below 5.",
          call. = FALSE)
}
