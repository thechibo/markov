#' Aligned Markov Chain Paths
#'
#' @param ... An atomic matrix with one path per row, or indexed [path()]
#'   objects, univariate [stats::ts()] series and aligned collections.
#'   These can be supplied separately or in one list. Names of individual
#'   arguments, list names and matrix row names identify trajectories.
#'   The print method passes additional arguments to [base::print()].
#' @param step Optional shared integer steps for a matrix. Defaults to its
#'   column positions.
#' @param x An aligned collection.
#' @param i,j Row and column subscripts. Use `[[` with a single row position
#'   or name to extract a path.
#' @param drop Unused. Subsetting retains both dimensions.
#' @param deparse.level Unused. Supply names explicitly when binding rows.
#'
#' @details All rows must share the same index. For time series the observation
#'   times and frequency must agree. Each row remains a separate trajectory.
#'   Use an ordinary list of [path()] objects for paths with different grids
#'   or lengths.
#'
#' @return `paths()`, `[` and `rbind()` return an object of class
#'   `MarkovPaths`, backed by a matrix. Its `$step` holds the shared grid or, for time
#'   series, the first row's step numbers. Time-indexed collections also expose
#'   `time` and `frequency`. `[[` returns a single path. `as.list()` retains
#'   each path object. `as.matrix()` returns state values, using character
#'   labels for factors, with ordinary row and column names. A message reports
#'   the loss of the observation index and any factor levels. A matrix passed
#'   to `paths()` without `step` receives sequential steps with a message.
#'   `dim()` and
#'   `length()` follow matrix conventions. The print method displays index
#'   values above the columns and invisibly returns `x`.
#' @seealso [path()], [fit()], [test_const()]
#' @examples
#' first <- path("up", "up", "down", step = 0:2)
#' second <- path("down", "up", "up", step = 0:2)
#' panel <- paths(first = first, second = second)
#' panel[, 2:3]
#' panel[["first"]]
#' fit(panel)
#' paths(matrix(c("up", "up", "down", "down", "up", "up"), 2, byrow = TRUE))
#' @export
paths <- function(..., step = NULL) {
  inputs <- list(...)
  if (length(inputs) == 1L) {
    x <- inputs[[1L]]
    if (inherits(x, "MarkovPaths") && is.null(step)) return(x)
    if (is.matrix(x) && !is_path_panel(x) && !is_indexed_path(x)) {
      if (!is.atomic(x) || !nrow(x) || !ncol(x)) {
        stop("Supply a nonempty atomic matrix of state values.", call. = FALSE)
      }
      shared_steps <- if (is.null(step)) seq_len(ncol(x)) else step
      rows <- lapply(seq_len(nrow(x)), function(i) path(x[i, ], step = shared_steps))
      result <- paths(setNames(rows, rownames(x)))
      if (is.null(step)) message("No shared steps supplied. Numbered the matrix columns from step 1.")
      return(result)
    }
    if (is.list(x) && !is_indexed_path(x) && !is_path_panel(x)) {
      inputs <- x
    }
  }
  if (!is.null(step)) stop("`step` can only be supplied with a matrix.", call. = FALSE)
  groups <- lapply(seq_along(inputs), function(i) {
    value <- inputs[[i]]
    if (is_path_panel(value)) return(as.list(value))
    if (!is_indexed_path(value)) {
      stop("Supply a matrix, indexed paths, univariate ts series, or aligned collections.",
           call. = FALSE)
    }
    setNames(list(path(value)), names(inputs)[i])
  })
  rows <- do.call(c, groups)
  if (!length(rows)) stop("Supply at least one path.", call. = FALSE)
  reference <- rows[[1L]]
  if (!all(vapply(rows, same_path_grid, logical(1), y = reference))) {
    stop("All paths must share the same observation grid.", call. = FALSE)
  }
  modes <- vapply(rows, function(row) trajectory_state_type(row$states), character(1))
  if (length(unique(modes)) != 1L) {
    stop("All paths must use the same state type.", call. = FALSE)
  }
  data <- lapply(rows, function(row) row$states)
  values <- matrix(unlist(lapply(data, as.vector), use.names = FALSE),
                   nrow = length(rows), byrow = TRUE,
                   dimnames = list(names(rows), names(data[[1L]])))
  if (all(vapply(dimnames(values), is.null, logical(1)))) dimnames(values) <- NULL
  row_meta <- lapply(data, function(states) {
    list(type = typeof(states), attributes = attributes(states))
  })
  new_path_panel(values, reference$step, reference$time, reference$frequency,
                 row_meta = row_meta)
}

#' Build an aligned collection from validated state values and index metadata.
#' @noRd
new_path_panel <- function(values, step, time = NULL, frequency = NULL,
                           state_levels = NULL, row_meta = NULL) {
  structure(values, class = c("MarkovPaths", "matrix", "array"), step = step,
            time = time, frequency = frequency, state_levels = state_levels,
            row_meta = row_meta)
}

#' Recognize aligned collections, including saved list-backed objects.
#' @noRd
is_path_panel <- function(x) inherits(x, c("MarkovPaths", "markov_paths"))

#' @export
`$.MarkovPaths` <- function(x, name) {
  if (name == "rows") return(as.list(x))
  if (name %in% c("step", "time", "frequency")) attr(x, name, exact = TRUE)
}

#' @rdname paths
#' @export
`[.MarkovPaths` <- function(x, i, j, drop = FALSE) {
  rows <- as.list(x)
  if (!missing(i)) rows <- rows[i]
  if (!missing(j)) rows <- lapply(rows, function(row) row[j])
  paths(rows)
}

#' @rdname paths
#' @export
`[[.MarkovPaths` <- function(x, i) {
  index <- setNames(seq_len(nrow(x)), rownames(x))[[i]]
  panel_row(x, path_state_matrix(x), index)
}

#' @rdname paths
#' @export
as.list.MarkovPaths <- function(x, ...) {
  values <- path_state_matrix(x)
  setNames(lapply(seq_len(nrow(x)), function(i) panel_row(x, values, i)), rownames(x))
}

#' @noRd
#' @export
as.list.markov_paths <- function(x, ...) lapply(x$rows, as.path)

#' Restore an indexed row and its original state representation.
#' @noRd
panel_row <- function(x, values, i) {
  states <- values[i, ]
  meta <- attr(x, "row_meta", exact = TRUE)
  state_levels <- attr(x, "state_levels", exact = TRUE)
  if (!is.null(meta)) {
    info <- meta[[i]]
    if ("factor" %in% info$attributes$class) {
      states <- match(states, info$attributes$levels)
    } else if (typeof(states) != info$type) {
      storage.mode(states) <- info$type
    }
    attributes(states) <- info$attributes
  } else if (!is.null(state_levels)) {
    states <- ordered(states, levels = state_levels)
  }
  result <- new_indexed_path(states, x$step)
  attr(result, "time") <- x$time
  attr(result, "frequency") <- x$frequency
  result
}

#' @rdname paths
#' @export
as.matrix.MarkovPaths <- function(x, ...) {
  meta <- attr(x, "row_meta", exact = TRUE)
  factors <- !is.null(attr(x, "state_levels", exact = TRUE)) ||
    any(vapply(meta, function(info) "factor" %in% info$attributes$class, logical(1)))
  detail <- if (factors) " Factor levels and ordering were also dropped." else ""
  message("Converted aligned paths to a state matrix. The observation index was dropped.", detail)
  path_state_matrix(x)
}

#' Extract the backing matrix without its observation index.
#' @noRd
path_state_matrix <- function(x) {
  attributes(x) <- list(dim = dim(x), dimnames = dimnames(x))
  x
}

#' @rdname paths
#' @export
print.MarkovPaths <- function(x, ...) {
  display <- path_state_matrix(x)
  index <- if (is.null(x$time)) x$step else x$time
  colnames(display) <- trajectory_labels(index)
  print(display, ...)
  invisible(x)
}

#' @rdname paths
#' @export
rbind.MarkovPaths <- function(..., deparse.level = 1) paths(...)
