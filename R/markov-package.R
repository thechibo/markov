#' @srrstats {G1.1} The JSS vignette's Literature review and Package
#'   innovations sections describe prior implementations and distinguish
#'   established estimators from the added reliability methods.
#' @srrstats {G1.2} The Package life cycle section in .github/CONTRIBUTING.md
#'   records active development and current priorities.
#' @srrstats {G1.4} Roxygen2 source generates the API reference, including
#'   grouped help for methods and related functions.
#' @srrstats {G1.4a} Top-level internal R helpers have roxygen2 blocks with
#'   @noRd or share a help topic marked as internal.
#' @srrstats {G1.5} The JSS vignette's benchmark-reliability chunk reconstructs
#'   both benchmark settings, verifies agreement and times both
#'   implementations.
#' @keywords internal
#' @importFrom methods setMethod
#' @useDynLib markov, .registration = TRUE
"_PACKAGE"
