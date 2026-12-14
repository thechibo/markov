#' Indexed Markov Chain Path
#'
#' @param ... A nonempty vector of observed states, or individual scalar states
#'   supplied as separate arguments. Multiple
#'   arguments are unnamed and combined with [base::c()]. Factor scalars
#'   must share the same levels and ordering. An existing path can be
#'   supplied on its own, as can a univariate [stats::ts()] object.
#'   For `as.path()`, additional arguments are passed to the method.
#'   The built-in methods ignore them. The `as.ts()` method also ignores them.
#' @param step Optional numeric vector of strictly increasing whole-number
#'   observation steps, one per state. Steps must be finite and have absolute
#'   values less than `2^53`. By default numbering starts at one, or an
#'   existing path keeps its steps. A time-indexed path or `ts` supplies its
#'   own index.
#' @param x For `as.path()`, a nonempty state vector, an existing path, or a
#'   univariate `ts`. For the other methods, a path.
#' @param i An ordinary vector subscript. The selected steps must still be
#'   nonempty and strictly increasing.
#'
#' @details Use a named list of paths for independent trajectories, including
#'   trajectories of different lengths. Subsetting keeps the original steps.
#'   A path can record a gap, such as steps one and three. [fit()] uses the
#'   observed-data likelihood to account for the full distance across the gap.
#'   [trans_counts()] requires consecutive steps.
#'   With a univariate `ts`, each sample is one model step. The original
#'   observation times and frequency are retained, including after
#'   subsetting. Date states use ISO dates, date-times use UTC, and durations
#'   (`difftime`) use seconds with an `" s"` suffix. Equivalent instants or
#'   durations share a label across paths. A message reports the conversion
#'   to character labels. Fractional dates or date-times
#'   include their precise numeric value to distinguish states. ISO date
#'   labels contain hyphens, so higher-order fits require alternative labels.
#'   Factor levels and character labels are preserved. Other classed inputs
#'   can supply an `as.path()` method that returns supported state values.
#'   Use ordinary integers or whole-number doubles for `step`.
#'   [stats::as.ts()] converts a path with consecutive steps to
#'   a regular time series. Use explicitly chosen columns to convert a
#'   multivariate series into separate paths.
#'   `as.path()` is an S3 generic. Its default method numbers unindexed
#'   observations from one and reports the added index. Coercion can retain
#'   missing observations.
#'   Functions such as [fit()] validate the observations they use.
#'
#' @return `path()`, `as.path()` and `[` return a `MarkovPath` that inherits
#'   from a factor, retaining any ordered factor levels. Use `$states`
#'   for the original state vector and its type, and `$step` for its
#'   observation steps. A path made from a `ts` also exposes `$time` and
#'   `$frequency`. `length()` counts states and `as.ts()` returns a univariate
#'   time series.
#' @seealso [paths()], [fit()], [trans_counts()]
#' @examples
#' first <- path("up", "up", "down", step = 0:2)
#' second <- path(c("down", "up"))
#' first[2:3]
#' trans_counts(list(first = first, second = second))
#' fit(list(first = first, second = second))
#' series <- stats::ts(c(1, 2, 1), start = c(2020, 2), frequency = 4)
#' stats::as.ts(as.path(series))
#' @export
path <- function(..., step = NULL) {
  states <- list(...)
  if (!length(states) || !is.null(names(states))) {
    stop("Supply an unnamed state vector or unnamed scalar states.", call. = FALSE)
  }
  if (length(states) == 1L) {
    states <- states[[1L]]
  } else {
    scalar <- vapply(states, function(value) {
      (is.atomic(value) || inherits(value, "POSIXlt")) &&
        is.null(dim(value)) && length(value) == 1L
    }, logical(1))
    if (!all(scalar)) {
      stop("Supply one state vector or individual scalar states.", call. = FALSE)
    }
    states <- lapply(states, normalize_state_values, argument = "states")
    for (value in states) validate_finite_states(value, "states")
    factors <- vapply(states, is.factor, logical(1))
    if (any(factors)) {
      first <- states[[1L]]
      compatible <- all(vapply(states, function(value) {
        identical(levels(value), levels(first)) && is.ordered(value) == is.ordered(first)
      }, logical(1)))
      if (!all(factors) || !compatible) {
        stop("Factor states must share the same levels and ordering.", call. = FALSE)
      }
      states <- factor(vapply(states, as.character, character(1)),
                       levels = levels(first), ordered = is.ordered(first))
    } else {
      states <- do.call(c, states)
    }
  }
  result <- if (is.null(step)) as.path(states) else as.path(states, step = step)
  result$states <- normalize_state_values(result$states, "states")
  validate_path_index(result)
  validate_finite_states(result$states, "states")
  if (anyNA(result$states) || any(!nzchar(as.character(result$states)))) {
    stop("Path states must be nonmissing and nonempty.", call. = FALSE)
  }
  result
}

#' @rdname path
#' @export
as.path <- function(x, ...) UseMethod("as.path")

#' @rdname path
#' @export
as.path.default <- function(x, ..., step = NULL) {
  result <- new_indexed_path(x, step)
  if (is.null(step)) message("No observation steps supplied. Numbered the path from step 1.")
  result
}

#' Coerce unindexed input for an analysis that assumes consecutive observations.
#' @noRd
coerce_trajectory <- function(x) {
  if (is_indexed_path(x)) as.path(x) else new_indexed_path(x)
}

#' Build a path with explicit or consecutive observation steps.
#' @noRd
new_indexed_path <- function(x, step = NULL) {
  x <- normalize_state_values(x, "x")
  if (!is.atomic(x) || !is.null(dim(x)) || !length(x)) {
    stop("Supply a nonempty vector of states and optional integer steps.", call. = FALSE)
  }
  if (is.null(step)) step <- seq_along(x)
  validate_path_steps(step, length(x))
  if (is.factor(x)) return(structure(x, step = step, class = c("MarkovPath", class(x))))
  values <- unique(unname(x[!is.na(x) | is.nan(x)]))
  structure(match(x, values), names = names(x), levels = trajectory_labels(values),
            state_values = values, step = step, class = c("MarkovPath", "factor"))
}

#' @rdname path
#' @export
as.path.MarkovPath <- function(x, ..., step = NULL) {
  if (is.null(step)) {
    if (is.object(x$states) && !is.factor(x$states)) {
      x$states <- normalize_state_values(x$states, "states")
    }
    return(x)
  }
  if (!is.null(x$time)) {
    stop("A time-indexed path already supplies its index.", call. = FALSE)
  }
  as.path.default(x$states, step = step)
}

#' @rdname path
#' @export
as.path.ts <- function(x, ..., step = NULL) {
  if (NCOL(x) != 1L) {
    stop("Supply a univariate ts series or select one column at a time.", call. = FALSE)
  }
  if (!is.null(step)) stop("A ts series already supplies its index.", call. = FALSE)
  states <- as.vector(x)
  names(states) <- if (is.matrix(x)) rownames(x) else names(x)
  result <- new_indexed_path(states)
  if (is.matrix(x) && !is.null(colnames(x))) {
    message("Converted a one-column time series to a path. The series column name was dropped.")
  }
  result$time <- as.vector(stats::time(x))
  result$frequency <- stats::frequency(x)
  validate_path_index(result)
  result
}

#' @rdname path
#' @export
`[.MarkovPath` <- function(x, i) {
  if (missing(i)) return(x)
  positions <- setNames(seq_along(x$states), names(x$states))[i]
  result <- as.path.default(x$states[positions], step = x$step[positions])
  if (!is.null(x$time)) {
    result$time <- x$time[positions]
    result$frequency <- x$frequency
  }
  result
}

#' Extract a state vector without its path metadata.
#' @noRd
path_states <- function(x) {
  values <- attr(x, "state_values", exact = TRUE)
  if (!is.null(values)) return(setNames(values[as.integer(x)], names(x)))
  attributes(x) <- attributes(x)[setdiff(names(attributes(x)),
                                         c("step", "time", "frequency"))]
  original_class <- attr(x, "class", exact = TRUE)[-1L]
  class(x) <- if (length(original_class)) original_class else NULL
  x
}

#' @export
`$.MarkovPath` <- function(x, name) {
  if (name == "states") return(path_states(x))
  if (name %in% c("step", "time", "frequency")) attr(x, name, exact = TRUE)
}

#' @export
`[[.MarkovPath` <- function(x, i, ...) {
  if (is.character(i) && length(i) == 1L &&
      i %in% c("states", "step", "time", "frequency")) return(`$.MarkovPath`(x, i))
  x$states[[i, ...]]
}

#' @export
`$<-.MarkovPath` <- function(x, name, value) {
  if (name == "states") {
    result <- new_indexed_path(value, x$step)
    attr(result, "time") <- x$time
    attr(result, "frequency") <- x$frequency
    return(result)
  }
  if (!name %in% c("step", "time", "frequency")) stop("Unknown path field.", call. = FALSE)
  attr(x, name) <- value
  x
}

#' @export
as.character.MarkovPath <- function(x, ...) as.character(x$states, ...)

#' @export
print.MarkovPath <- function(x, ...) {
  print(x$states, ...)
  invisible(x)
}

#' Read a path saved before the vector-backed representation.
#' @noRd
#' @export
as.path.markov_path <- function(x, ..., step = NULL) {
  result <- new_indexed_path(x$states, x$step)
  attr(result, "time") <- x$time
  attr(result, "frequency") <- x$frequency
  as.path(result, step = step)
}

#' @rdname path
#' @importFrom stats as.ts
#' @export
as.ts.MarkovPath <- function(x, ...) {
  consecutive_path_steps(x)
  if (is.null(x$time)) return(stats::ts(x$states, start = x$step[1L]))
  stats::ts(x$states, start = x$time[1L], frequency = x$frequency)
}

#' Identify formats with a class-specific path adapter.
#' @importFrom utils getS3method
#' @noRd
is_indexed_path <- function(x) {
  if (inherits(x, c("MarkovPath", "markov_path", "ts", "POSIXlt"))) return(TRUE)
  if (!is.object(x)) return(FALSE)
  any(vapply(setdiff(class(x), "default"), function(type) {
    !is.null(getS3method("as.path", type, optional = TRUE))
  }, logical(1)))
}

#' Compare two paths on their shared step or time grid.
#' @noRd
same_path_grid <- function(x, y) {
  if (length(x) != length(y)) return(FALSE)
  if (is.null(x$time) && is.null(y$time)) return(all(x$step == y$step))
  !is.null(x$time) && !is.null(y$time) &&
    abs(x$frequency - y$frequency) <=
      4 * .Machine$double.eps * max(x$frequency, y$frequency) &&
    all(abs(x$time - y$time) * x$frequency <= time_grid_tolerance(x$time, x$frequency))
}

#' Validate the explicit integer index of one path.
#' @srrstats {TS1.5} The constructor requires strictly increasing integer steps.
#' @noRd
validate_path_steps <- function(step, size) {
  if (!is_plain_numeric(step) ||
      !is.null(dim(step)) || length(step) != size ||
      any(!is.finite(step) | abs(step) >= 2^53 | step != trunc(step))) {
    stop("`step` must contain one finite whole number per state with absolute value below 2^53.",
         call. = FALSE)
  }
  if (is.unsorted(step, strictly = TRUE)) {
    stop("`step` must be strictly increasing.", call. = FALSE)
  }
}

#' Verify a path index before applying one-step calculations.
#' @srrstats {TS1.6} Preprocessing validates ordering again before use.
#' @noRd
consecutive_path_steps <- function(x) {
  validate_path_index(x)
  step <- x$step
  # Strictly increasing whole numbers span at least length - 1 steps.
  if (as.double(step[length(step)]) - as.double(step[1L]) != length(step) - 1L) {
    stop("Path steps must be consecutive for one-step analysis.", call. = FALSE)
  }
  step
}

#' Validate the index supplied by an individual path or an S3 adapter.
#' @noRd
validate_path_index <- function(x) {
  if (!inherits(x, "MarkovPath") || !is.atomic(x$states) ||
      !length(x$states) || !is.null(dim(x$states))) {
    stop("`as.path()` must return a path with a nonempty state vector.", call. = FALSE)
  }
  validate_path_steps(x$step, length(x$states))
  if (!is.null(x$time)) validate_path_time(x$time, x$frequency, x$step)
}

#' Verify that a time index describes the saved steps at its sampling rate.
#' @noRd
validate_path_time <- function(time, frequency, step) {
  if (!is_plain_numeric(time) || length(time) != length(step) ||
      any(!is.finite(time)) || is.unsorted(time, strictly = TRUE) ||
      !is_plain_numeric(frequency) || length(frequency) != 1L ||
      !is.finite(frequency) || frequency <= 0 ||
      any(abs(diff(time) * frequency - diff(as.double(step))) >
            time_grid_tolerance(time, frequency))) {
    stop("Path times must match the observation steps and frequency.",
         call. = FALSE)
  }
}

#' Allow timestamp rounding without equating distinct sampling steps.
#' @noRd
time_grid_tolerance <- function(time, frequency) {
  min(0.25, 1e-7 + 4 * .Machine$double.eps * max(abs(time)) * frequency)
}
