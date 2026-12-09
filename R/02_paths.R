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
#'   `markov_paths`. Its `step` component holds the shared grid or, for time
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
    if (is.matrix(x) && !is_indexed_path(x)) {
      if (!is.atomic(x) || !nrow(x) || !ncol(x)) {
        stop("Supply a nonempty atomic matrix of state values.", call. = FALSE)
      }
      shared_steps <- if (is.null(step)) seq_len(ncol(x)) else step
      rows <- lapply(seq_len(nrow(x)), function(i) path(x[i, ], step = shared_steps))
      result <- paths(setNames(rows, rownames(x)))
      if (is.null(step)) message("No shared steps supplied. Numbered the matrix columns from step 1.")
      return(result)
    }
    if (is.list(x) && !is_indexed_path(x) && !inherits(x, "markov_paths")) {
      inputs <- x
    }
  }
  if (!is.null(step)) stop("`step` can only be supplied with a matrix.", call. = FALSE)
  groups <- lapply(seq_along(inputs), function(i) {
    value <- inputs[[i]]
    if (inherits(value, "markov_paths")) return(as.list(value))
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
  structure(list(rows = rows, step = reference$step, time = reference$time,
                 frequency = reference$frequency), class = "markov_paths")
}

#' @rdname paths
#' @export
`[.markov_paths` <- function(x, i, j, drop = FALSE) {
  rows <- as.list(x)
  if (!missing(i)) rows <- rows[i]
  if (!missing(j)) rows <- lapply(rows, function(row) row[j])
  paths(rows)
}

#' @rdname paths
#' @export
`[[.markov_paths` <- function(x, i) as.list(x)[[i]]

#' @rdname paths
#' @export
as.list.markov_paths <- function(x, ...) x$rows

#' @rdname paths
#' @export
as.matrix.markov_paths <- function(x, ...) {
  result <- path_state_matrix(x)
  factors <- any(vapply(as.list(x), function(row) is.factor(row$states), logical(1)))
  detail <- if (factors) " Factor levels and ordering were also dropped." else ""
  message("Converted aligned paths to a state matrix. The observation index was dropped.", detail)
  result
}

#' Extract a state matrix in the display order of the aligned paths.
#' @noRd
path_state_matrix <- function(x) {
  rows <- as.list(x)
  data <- list_trajectory_data(rows, check_gaps = FALSE, report = FALSE)
  matrix(as.vector(data$values), nrow = length(rows), byrow = TRUE,
         dimnames = dimnames(x))
}

#' @rdname paths
#' @export
dim.markov_paths <- function(x) c(length(x$rows), length(x$step))

#' @rdname paths
#' @export
dimnames.markov_paths <- function(x) {
  rows <- names(x$rows)
  columns <- names(x$rows[[1L]]$states)
  if (!is.null(rows) || !is.null(columns)) list(rows, columns)
}

#' @rdname paths
#' @export
length.markov_paths <- function(x) prod(dim(x))

#' @rdname paths
#' @export
print.markov_paths <- function(x, ...) {
  display <- path_state_matrix(x)
  index <- if (is.null(x$time)) x$step else x$time
  colnames(display) <- trajectory_labels(index)
  print(display, ...)
  invisible(x)
}

#' @rdname paths
#' @export
rbind.markov_paths <- function(..., deparse.level = 1) paths(...)
