#' Conditional Likelihood for Markov Chain Trajectories
#'
#' @param object A fitted or manually constructed [MarkovChain()].
#' @param paths Observed paths in the formats accepted by [fit()]. Each
#'   path must have at least as many observations as the chain's order.
#'   For a [FittedMarkovChain][is.FittedMarkovChain()], the default is its training data. When
#'   comparing multiple models without `paths`, all must retain identical
#'   training data. Supply `paths` explicitly to choose a common dataset.
#' @param start A positive integer giving the first observation scored in
#'   each path. The default starts immediately after the initial history.
#'   For several models in [stats::AIC()] or [stats::BIC()], the default
#'   is one plus the largest order. A path ending before `start` contributes
#'   no transitions.
#' @param ... For [stats::AIC()] and [stats::BIC()], additional Markov
#'   chain objects. For [stats::logLik()], unused.
#' @param by_path A single logical value. If `TRUE`, return a separate
#'   conditional log-likelihood for each path.
#' @param k A finite numeric penalty per parameter, defaulting to two.
#'
#' @details The conditional likelihood multiplies the probabilities of the
#'   scored transitions given their preceding histories. It conditions on
#'   the observations before `start` and omits the initial distribution.
#'   An observed transition with probability zero gives log-likelihood
#'   minus infinity. A history missing from the model is an error if it
#'   supplies the context for the first scored transition of a path.
#'   Entering a missing history during scoring is a zero-probability
#'   transition. All observed state labels must belong to the model.
#'
#' Models fitted with incomplete trajectories score successive observed
#' endpoints using the transition probability over their
#' full step gap. For these models, `start` counts supplied positions (including
#' explicit `NA` values), and `nobs` counts scored observed endpoint pairs.
#' Paths with fewer than two observations contribute zero.
#'
#' The information criteria use \eqn{-2\ell + kd} for AIC and
#' \eqn{-2\ell + d\log(N)} for BIC, with log-likelihood \eqn{\ell} and
#' \eqn{N} scored transitions. For an order-\eqn{r} model on \eqn{s}
#' original states, the parameter count is \eqn{d=s^r(s-1)}, the full
#' conditional model. When the chain was fitted with constraints, the
#' count is the dimension of the feasible transition model.
#' The parameter count excludes the initial distribution. For unrestricted
#' fits it includes unobserved histories and allowed successors with zero
#' fitted probability. Comparing criteria assumes that the supplied
#' models all use the same alphabet and were fitted by maximum likelihood
#' on the same scored transitions. For different orders, trim the
#' training prefixes of lower-order models accordingly.
#' @section Numerical precision:
#' For a nearly certain transition, `logLik()` uses `log1p()` and sums the
#' probabilities of the other destinations. This retains the log contribution
#' when the most likely transition probability has rounded to one.
#'
#' @return By default, [stats::logLik()] returns the pooled `logLik` object
#'   with attributes `df` (free parameters) and `nobs` (scored transitions).
#'   With `by_path = TRUE`, it returns a numeric vector in path order, using
#'   list names or matrix row names when supplied. A path with no scored
#'   transitions contributes zero. The information
#'   criteria require at least one scored transition and return a numeric
#'   scalar for one model or a data frame with columns `df` and `AIC`
#'   or `BIC` for several models.
#'
#' @references
#' Anderson, T. W., and Goodman, L. A. (1957). Statistical inference about
#' Markov chains. \emph{The Annals of Mathematical Statistics}, 28(1), 89--110.
#' \doi{10.1214/aoms/1177707039}.
#'
#' Katz, R. W. (1981). On some criteria for estimating the order of a Markov
#' chain. \emph{Technometrics}, 23(3), 243--249.
#' \doi{10.2307/1267787}.
#' @seealso [fit()], [trans_counts()], [select_order()]
#' @examples
#' path <- c("a", "b", "a", "b", "b", "a", "b", "a")
#' mc2 <- fit(path, order = 2L)
#' logLik(mc2, paths = path)
#' logLik(mc2, paths = list(full = path, short = path[1:4]), by_path = TRUE)
#'
#' # Fit both models using observations 3 onward as transition outcomes.
#' mc1 <- fit(path[-1L])
#' AIC(mc1, mc2, paths = path)
#' BIC(mc1, mc2, paths = path)
#'
#' p <- 1e-18
#' rare <- MarkovChain(c(1, 0), matrix(c(1 - p, p, 0.5, 0.5), 2, byrow = TRUE))
#' logLik(rare, paths = rep("1", 4))
#' 3 * log1p(-p) # Reference for the three self-transitions
#' @importFrom stats logLik
#' @export
logLik.MarkovChain <- function(object, paths, start = NULL, ..., by_path = FALSE) {
  if (missing(paths)) paths <- fitted_chain_data(object, "logLik")
  if (!is.logical(by_path) || length(by_path) != 1L ||
      !is.null(dim(by_path)) || is.na(by_path)) {
    stop("`by_path` must be TRUE or FALSE.", call. = FALSE)
  }
  object <- validate_MarkovChain(object)
  if (by_path) return(conditional_loglik(object, paths, start, by_path = TRUE)$value)
  chain_loglik(object, paths, start)
}

#' Wrap the conditional log likelihood with parameter and observation counts.
#' @noRd
chain_loglik <- function(object, paths, start) {
  score <- conditional_loglik(object, paths, start)
  order <- attr(object, "order", exact = TRUE)
  size <- length(get_state_names(object))
  df <- attr(object$P, "constraint_df", exact = TRUE)
  if (is.null(df)) df <- chain_df(size, order)
  structure(score$value, class = "logLik", df = df,
            nobs = score$nobs)
}

#' Count free transition parameters in an unrestricted model of the given order.
#' @noRd
chain_df <- function(size, order) {
  size^order * (size - 1)
}

#' @rdname logLik.MarkovChain
#' @importFrom stats AIC
#' @export
AIC.MarkovChain <- function(object, ..., k = 2, paths, start = NULL) {
  models <- list(object, ...)
  if (missing(paths)) paths <- criterion_paths(models, "AIC")
  if (!is_plain_numeric(k) || length(k) != 1L ||
      !is.null(dim(k)) || !is.finite(k)) {
    stop("`k` must be a single finite number.", call. = FALSE)
  }
  scores <- criterion_loglik(models, paths, start)
  criteria_table(scores, function(score) stats::AIC(score, k = k), "AIC")
}

#' @rdname logLik.MarkovChain
#' @importFrom stats BIC
#' @export
BIC.MarkovChain <- function(object, ..., paths, start = NULL) {
  models <- list(object, ...)
  if (missing(paths)) paths <- criterion_paths(models, "BIC")
  scores <- criterion_loglik(models, paths, start)
  criteria_table(scores, stats::BIC, "BIC")
}

#' Resolve one common training dataset for an information criterion.
#' @noRd
criterion_paths <- function(models, caller) {
  paths <- fitted_chain_data(models[[1L]], caller)
  for (model in models[-1L]) {
    if (!inherits(model, "FittedMarkovChain") || !identical(model[["data"]], paths)) {
      stop("Models must retain identical training data or share explicit `paths`.",
           call. = FALSE)
    }
  }
  paths
}

#' Select the Order of a Markov Chain
#'
#' Compare conditional maximum likelihood fits for a finite, time-homogeneous
#' Markov chain by AIC or BIC.
#'
#' @param x Observed paths in the formats accepted by [fit()]. Paths may have
#'   different lengths.
#' @param max_order A single nonnegative integer. Compare orders zero through
#'   `max_order`. Order zero models independent observations with a common
#'   distribution.
#' @param criterion The information criterion to minimize, `"BIC"` (default)
#'   or `"AIC"`.
#' @param start A single positive integer giving the first observation scored
#'   in each path. Defaults to `max_order + 1` and must be greater than
#'   `max_order`. Paths ending before `start` supply no outcomes.
#' @param states Optional common alphabet, as in [fit()]. By default, use all
#'   states observed in `x`, including those before `start`. Labels cannot
#'   contain `-` when comparing orders greater than one.
#'
#' @details Every candidate uses the same outcomes, from `start` onward in
#'   each path. For order \eqn{r}, estimate next-state probabilities by dividing
#'   counts of observed history-outcome pairs by the corresponding history
#'   counts. Sum the log probabilities weighted by the pair counts. An
#'   unobserved pair contributes zero, so scoring also works when some
#'   histories have no observed departures. The fit uses no initial
#'   distribution and does not join separate paths.
#'
#'   With \eqn{s} states and \eqn{N} scored outcomes, the full conditional
#'   model has \eqn{d=s^r(s-1)} parameters, including for order zero.
#'   AIC is \eqn{-2\ell+2d} and BIC is \eqn{-2\ell+d\log(N)}, where
#'   \eqn{\ell} is the maximized conditional log-likelihood. These use the
#'   full model dimensions of Tong (1975) and Katz (1981), including
#'   unobserved histories. The calculation requires at least one scored
#'   outcome across all paths.
#'
#' @return A list with `order` (the selected order, choosing the smallest
#'   order in a tie), `criterion`, `start`, `nobs` (the number of scored
#'   outcomes), and `scores` (a data frame with columns `order`, `logLik`,
#'   `df`, `AIC`, and `BIC`, in ascending order).
#' @seealso [logLik.MarkovChain], [fit()], [trans_counts()]
#' @references
#' Tong, H. (1975). Determination of the order of a Markov chain by Akaike's
#' information criterion. \emph{Journal of Applied Probability}, 12(3),
#' 488--497. \doi{10.2307/3212863}.
#'
#' Katz, R. W. (1981). On some criteria for estimating the order of a Markov
#' chain. \emph{Technometrics}, 23(3), 243--249.
#' \doi{10.2307/1267787}.
#'
#' Schwarz, G. (1978). Estimating the dimension of a model.
#' \emph{The Annals of Statistics}, 6(2), 461--464.
#' \doi{10.1214/aos/1176344136}.
#' @examples
#' path <- rep(c("a", "a", "b", "b"), 20)
#' result <- select_order(path, max_order = 3)
#' result$order
#' result$scores
#' @export
select_order <- function(x, max_order = 3L, criterion = c("BIC", "AIC"),
                         start = NULL, states = NULL) {
  if (!is_nonnegative_order(max_order)) {
    stop("`max_order` must be a single nonnegative integer.", call. = FALSE)
  }
  criterion <- match.arg(criterion)
  start <- likelihood_start(start, max_order)
  paths <- observed_paths(x, states)
  outcomes <- which(sequence(paths$widths) >= start)
  nobs <- length(outcomes)
  if (nobs == 0L) {
    stop("Order selection requires at least one scored outcome. Reduce `start` or `max_order`.",
         call. = FALSE)
  }
  if (max_order > 1L) validate_history_labels(paths$states)

  size <- length(paths$states)
  df_max <- chain_df(size, max_order)
  if (!is.finite(2 * df_max) || !is.finite(log(nobs) * df_max)) {
    stop("The number of free parameters is too large to compute the criteria.",
         call. = FALSE)
  }
  orders <- seq.int(0L, max_order)
  df <- chain_df(size, orders)
  log_lik <- order_loglik(paths$ids, outcomes, max_order)
  scores <- data.frame(order = orders, logLik = log_lik, df = df,
                       AIC = -2 * log_lik + 2 * df,
                       BIC = -2 * log_lik + log(nobs) * df)
  list(order = orders[which.min(scores[[criterion]])], criterion = criterion,
       start = start, nobs = nobs, scores = scores)
}

#' Check whether an order is a scalar integer including zero.
#' @noRd
is_nonnegative_order <- function(order) {
  length(order) == 1L && is.null(dim(order)) && is_plain_numeric(order) &&
    (isTRUE(order == 0) || is_positive_integer(order))
}

#' Compute maximized conditional log likelihoods on a common set of outcomes.
#' @noRd
order_loglik <- function(ids, outcomes, max_order) {
  next_state <- ids[outcomes]
  history <- rep.int(1L, length(outcomes))
  log_lik <- numeric(max_order + 1)
  for (order in seq.int(0L, max_order)) {
    if (order > 0L) {
      # Extend the history by one lag, grouping only observed histories.
      history <- group_pairs(ids[outcomes - order], history)
    }
    joint <- group_pairs(history, next_state)
    count <- tabulate(joint)
    first <- !duplicated(joint)
    total <- tabulate(history)[history[first]]
    log_lik[order + 1] <- sum(count * log(count / total))
  }
  log_lik
}

#' Assign integer IDs to pairs in order of first appearance.
#' @noRd
group_pairs <- function(x, y) {
  if (is.integer(x) && is.integer(y) && !is.object(x) && !is.object(y) &&
      length(x) == length(y) && length(x) <= .Machine$integer.max) {
    return(.Call(C_group_pairs, x, y))
  }
  pairs <- paste(x, y, sep = ":")
  match(pairs, unique(pairs))
}

#' Score transitions conditional on their histories, optionally pooling by path.
#' @noRd
conditional_loglik <- function(object, paths, start, by_path = FALSE) {
  order <- attr(object, "order", exact = TRUE)
  start <- likelihood_start(start, order)
  histories <- get_histories(object)
  path_names <- if (is.matrix(paths) || is_path_panel(paths)) {
    rownames(paths)
  } else if (is.list(paths) && !is_indexed_path(paths)) {
    names(paths)
  }
  if (isTRUE(attr(object$P, "missing_fit", exact = TRUE))) {
    encoded <- observed_paths(paths, get_state_names(object), allow_missing = TRUE)
    if (has_missing_observations(encoded)) {
      pairs <- observed_endpoint_pairs(encoded, start)
      scores <- endpoint_log_probabilities(object$P, pairs)
      value <- sum(scores)
      if (by_path) {
        value <- setNames(numeric(length(encoded$widths)), path_names)
        value[unique(pairs$path)] <- rowsum(scores, pairs$path, reorder = FALSE)[, 1L]
      }
      return(list(value = value, nobs = length(scores)))
    }
  }
  paths <- transition_paths(paths, get_state_names(object), order)
  # With history width L - order + 1, the first transition predicts
  # original observation order + 1.
  counts <- pmax(0L, paths$widths - (start - order))
  nobs <- sum(counts)
  value <- if (by_path) setNames(numeric(length(counts)), path_names) else 0
  if (nobs == 0L) return(list(value = value, nobs = nobs))

  active <- counts > 0L
  scored <- counts[active]
  last <- paths$first[active] + (paths$widths[active] - 1L)
  destinations <- rep.int(last - scored, scored) + sequence(scored)
  history_ids <- match(paths$states, histories)[paths$ids]
  from <- history_ids[destinations - 1L]
  to <- history_ids[destinations]
  first <- cumsum(scored) - scored + 1L
  if (anyNA(from[first])) {
    stop("A starting history for a scored path is absent from the model.",
         call. = FALSE)
  }

  known <- !is.na(from) & !is.na(to)
  log_prob <- rep.int(-Inf, nobs)
  origins <- from[known]
  destinations <- to[known]
  probability <- object$P[cbind(origins, destinations)]
  scored_log_prob <- log(probability)
  near_one <- which(probability > 1 - sqrt(.Machine$double.eps))
  if (length(near_one)) {
    rows <- origins[near_one]
    first <- near_one[!duplicated(rows)]
    other <- object$P[origins[first], , drop = FALSE]
    other[cbind(seq_along(first), destinations[first])] <- 0
    scored_log_prob[near_one] <- log1p(-rowSums(other))[match(rows, origins[first])]
  }
  log_prob[known] <- scored_log_prob
  if (by_path) {
    group <- rep.int(seq_along(scored), scored)
    value[active] <- rowsum(log_prob, group, reorder = FALSE)[, 1L]
  } else {
    value <- sum(log_prob)
  }
  list(value = value, nobs = nobs)
}

#' Resolve the first scored observation and ensure enough preceding history.
#' @noRd
likelihood_start <- function(start, order) {
  if (is.null(start)) return(order + 1)
  if (length(start) != 1L || !is.null(dim(start)) || is.complex(start) ||
      !is_positive_integer(start)) {
    stop("`start` must be a single positive integer.", call. = FALSE)
  }
  if (start <= order) {
    stop("`start` must be greater than the chain order.", call. = FALSE)
  }
  start
}

#' Score models with a common state alphabet on the same within-path transitions.
#' @noRd
criterion_loglik <- function(models, paths, start) {
  models <- lapply(models, validate_MarkovChain)
  alphabet <- get_state_names(models[[1L]])
  if (!all(vapply(models, function(model) {
    setequal(get_state_names(model), alphabet)
  }, logical(1)))) {
    stop("Models must have the same original states.", call. = FALSE)
  }
  max_order <- max(vapply(models, attr, integer(1), which = "order", exact = TRUE))
  start <- likelihood_start(start, max_order)
  scores <- lapply(models, chain_loglik, paths = paths, start = start)
  nobs <- vapply(scores, attr, numeric(1), which = "nobs")
  if (any(nobs == 0)) {
    stop("Information criteria require at least one scored transition.",
         call. = FALSE)
  }
  if (any(!is.finite(vapply(scores, attr, numeric(1), which = "df")))) {
    stop("The number of free parameters is too large to compute a criterion.",
         call. = FALSE)
  }
  scores
}

#' Return a single information criterion or a table for several models.
#' @noRd
criteria_table <- function(scores, criterion, name) {
  values <- vapply(scores, criterion, numeric(1))
  if (length(values) == 1L) return(unname(values))
  result <- data.frame(df = vapply(scores, attr, numeric(1), which = "df"))
  result[[name]] <- values
  result
}
