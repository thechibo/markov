# Shared validation and arithmetic for pointwise normal-approximation intervals.
#' Obtain the training count used to scale a normal interval.
#' @noRd
ci_sample_size <- function(x, level) {
  validate_ci_level(level)
  if (!inherits(x, "FittedMarkovChain")) {
    stop("Confidence intervals require a FittedMarkovChain returned by fit().",
         call. = FALSE)
  }
  n <- stats::nobs(x)
  if (!is_plain_numeric(n) || !is.null(dim(n)) || length(n) != 1L ||
      is.na(n) || !is.finite(n) || n <= 0 || n != floor(n)) {
    stop("Confidence intervals require a positive training transition count.",
         call. = FALSE)
  }
  n
}

#' Check the coverage level for confidence or predictive limits.
#' @noRd
validate_ci_level <- function(level) {
  if (!is_plain_numeric(level) || !is.null(dim(level)) || length(level) != 1L ||
      is.na(level) || !is.finite(level) || level <= 0 || level >= 1) {
    stop("`level` must be a single finite number strictly between 0 and 1.",
         call. = FALSE)
  }
}

#' Validate the explicit interval request used by prediction and occupancy plots.
#' @noRd
validate_ci_request <- function(interval) {
  if (!is.logical(interval) || length(interval) != 1L ||
      !is.null(dim(interval)) || is.na(interval)) {
    stop("`interval` must be TRUE or FALSE.", call. = FALSE)
  }
}

#' Resolve a supplied covariance or lazily compute the package variances.
#' @noRd
ci_variances <- function(vcov, size, default, ...) {
  if (is.null(vcov)) return(default)
  if (is.function(vcov)) vcov <- vcov(...)
  if (is.matrix(vcov) || inherits(vcov, "Matrix")) {
    valid <- if (is.matrix(vcov)) {
      is.numeric(vcov) && !is.complex(vcov) && all(is.finite(vcov)) &&
        isSymmetric(vcov, check.attributes = FALSE)
    } else {
      inherits(vcov, "dMatrix") && all(is.finite(vcov@x)) &&
        Matrix::isSymmetric(vcov, checkDN = FALSE)
    }
    if (!valid || any(dim(vcov) != size)) {
      stop(sprintf("`vcov` must be a finite symmetric numeric %d by %d covariance matrix.",
                   size, size), call. = FALSE)
    }
    vcov <- if (is.matrix(vcov)) diag(vcov) else Matrix::diag(vcov)
  }
  if (!is_plain_numeric(vcov) || length(vcov) != size ||
      any(!is.finite(vcov)) || any(vcov < 0)) {
    stop(sprintf("`vcov` must supply %d finite nonnegative variances, one per interval row.",
                 size), call. = FALSE)
  }
  as.numeric(vcov)
}

#' Compute pointwise normal intervals from finite estimates and nonnegative variances.
#' @noRd
norm_ci <- function(estimate, variance, n, level) {
  if (any(!is.finite(estimate))) {
    stop("Confidence intervals require finite point estimates.", call. = FALSE)
  }
  if (any(!is.finite(variance)) || any(variance < 0)) {
    stop("Confidence intervals require finite nonnegative variances.",
         call. = FALSE)
  }
  # Separate square roots avoid underflow in variance / n. The upper-tail
  # quantile avoids rounding (1 + level) / 2 to one near level = 1.
  std.error <- sqrt(variance) / sqrt(n)
  margin <- stats::qnorm((1 - level) / 2, lower.tail = FALSE) * std.error
  data.frame(estimate = as.numeric(estimate), std.error = std.error,
             lower = estimate - margin, upper = estimate + margin,
             row.names = NULL)
}
