#' Recognize temporal classes with defined state-label representations.
#' @noRd
has_temporal_state_class <- function(x) {
  inherits(x, c("Date", "POSIXt", "difftime"))
}

#' Preserve supported state labels before paths are pooled.
#' @noRd
normalize_state_values <- function(x, argument) {
  if (!is.object(x) || is.factor(x)) return(x)
  if (identical(class(x), "AsIs")) {
    message("Removed the AsIs wrapper from state values in `", argument, "`.")
    return(unclass(x))
  }
  if (!has_temporal_state_class(x) || !is.null(dim(x))) {
    stop(sprintf("Unsupported state class in `%s`: %s. Supply state labels or an as.path() method.",
                 argument, paste(class(x), collapse = ", ")), call. = FALSE)
  }

  if (inherits(x, "difftime")) {
    seconds <- as.numeric(x, units = "secs")
    validate_finite_states(seconds, argument)
    seconds <- seconds + 0  # Canonicalize signed zero without merging positive labels.
    labels <- paste0(sprintf("%.17g", seconds), " s")
    labels[is.na(seconds)] <- NA_character_
  } else {
    if (inherits(x, "Date")) {
      values <- as.numeric(x)
      validate_finite_states(values, argument)
      labels <- format(x, "%Y-%m-%d")
    } else {
      x <- as.POSIXct(x)
      values <- as.numeric(x)
      validate_finite_states(values, argument)
      rounded <- as.POSIXct(floor(values), origin = "1970-01-01", tz = "UTC")
      labels <- format(rounded, "%Y-%m-%d %H:%M:%S", tz = "UTC")
      known <- !is.na(labels)
      labels[known] <- paste0(labels[known], " UTC")
    }
    if (any(is.na(labels) & !is.na(values))) {
      stop(sprintf("Some dates or date-times in `%s` cannot be represented as labels.",
                   argument), call. = FALSE)
    }
    fractional <- which(values != floor(values))
    labels[fractional] <- paste0(labels[fractional], " [",
                                 sprintf("%.17g", values[fractional]), "]")
  }
  message("Converted temporal state values in `", argument,
          "` to character labels. The original temporal class was dropped.")
  setNames(labels, names(x))
}

#' Recognize plain numeric values whose units and semantics need no conversion.
#' @noRd
is_plain_numeric <- function(x) {
  is.numeric(x) && !is.complex(x) && !is.object(x)
}

#' Recognize ordinary numeric probabilities and package stochastic vectors.
#' @noRd
is_probability_numeric <- function(x) {
  is_plain_numeric(x) ||
    (is.numeric(x) && identical(class(x), c("StochVec", "numeric")))
}
