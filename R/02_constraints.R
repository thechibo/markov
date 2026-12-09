#' Check the shape and labels of the character constraint matrix.
#' @noRd
validate_constraint_matrix <- function(x) {
  if (!is.matrix(x) || any(dim(x) == 0L) ||
      !(is.character(x) || (is.logical(x) && all(is.na(x))))) {
    stop("`constraints` must be a nonempty character matrix.", call. = FALSE)
  }
  for (labels in list(rownames(x), colnames(x))) {
    if (is.null(labels) || anyNA(labels) || any(!nzchar(labels)) ||
        anyDuplicated(labels)) {
      stop("`constraints` must have distinct, nonempty row and column names.",
           call. = FALSE)
    }
  }
}

#' Split the named constraint matrix into fixed probabilities and affine relations.
#' @noRd
parse_transition_constraints <- function(x) {
  fixed <- matrix(NA_real_, nrow(x), ncol(x), dimnames = dimnames(x))
  relations <- vector("list", length(x))
  number <- "(?:[0-9]+\\.?[0-9]*|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?"
  symbol <- "[A-Za-z][A-Za-z0-9_]*"
  for (i in which(!is.na(x))) {
    cell <- arrayInd(i, dim(x))
    invalid <- function(reason) {
      stop(sprintf("Invalid constraint from %s to %s (%s). %s",
                   sQuote(rownames(x)[cell[1L]]), sQuote(colnames(x)[cell[2L]]),
                   sQuote(x[i]), reason), call. = FALSE)
    }
    text <- chartr("\u2212\u00d7", "-*", x[i])
    terms <- trimws(strsplit(paste0(text, "="), "=", fixed = TRUE)[[1L]],
                    whitespace = "[\\h\\v]")
    if (!length(terms) || length(terms) > 2L || any(!nzchar(terms))) {
      invalid("Supply a number, an affine expression, or an affine expression followed by = and a number.")
    }
    value <- parse_affine_constraint(terms[1L], number, symbol, invalid)
    if (length(terms) == 2L) {
      anchor <- parse_affine_constraint(terms[2L], number, symbol, invalid)
      if (length(anchor) != 1L) {
        invalid("The right side of = must be a constant probability.")
      }
      fixed[i] <- anchor[1L]
    }
    if (length(value) == 1L) {
      if (is.na(fixed[i])) {
        fixed[i] <- value[1L]
      } else if (!isTRUE(all.equal(fixed[i], unname(value[1L]),
                                   tolerance = 8 * .Machine$double.eps))) {
        invalid("The two fixed probabilities disagree.")
      }
    } else {
      relations[[i]] <- value
    }
    if (!is.na(fixed[i]) && (!is.finite(fixed[i]) || fixed[i] < 0 || fixed[i] > 1)) {
      invalid("A fixed probability must be finite and between 0 and 1.")
    }
  }
  list(fixed = fixed, relations = relations)
}

#' Tokenize and parse a single affine transition constraint.
#' @noRd
parse_affine_constraint <- function(text, number, symbol, invalid) {
  pattern <- paste(number, symbol, "[+*/()-]", "[^\\h\\v]", sep = "|")
  tokens <- regmatches(text, gregexpr(pattern, text, perl = TRUE))[[1L]]
  numeric_token <- grepl(paste0("^", number, "$"), tokens, perl = TRUE)
  symbol_token <- grepl(paste0("^", symbol, "$"), tokens, perl = TRUE)
  if (!all(numeric_token | symbol_token | tokens %in% c("+", "-", "*", "/", "(", ")"))) {
    invalid("Use numbers, parameter names, parentheses, and affine arithmetic.")
  }
  implicit <- numeric_token & c((symbol_token | tokens == "(")[-1L], FALSE)
  tokens[implicit] <- paste0(tokens[implicit], " *")
  expr <- tryCatch(parse(text = paste(tokens, collapse = " "), keep.source = FALSE),
                   error = function(e) invalid("The expression is malformed."))
  if (length(expr) != 1L) invalid("Supply one affine expression.")
  constraint_coefficients(expr[[1L]], invalid)
}

#' Reduce an expression to its constant and named finite coefficients.
#' @noRd
constraint_coefficients <- function(expr, invalid) {
  if (is.double(expr) && is.finite(expr)) return(c("(constant)" = expr))
  if (is.symbol(expr)) {
    return(c("(constant)" = 0, setNames(1, as.character(expr))))
  }
  if (!is.call(expr) || !is.symbol(expr[[1L]]) ||
      !as.character(expr[[1L]]) %in% c("+", "-", "*", "/", "(")) {
    invalid("Supply a finite affine expression.")
  }
  operator <- as.character(expr[[1L]])
  left <- constraint_coefficients(expr[[2L]], invalid)
  if (length(expr) == 2L) {
    if (!operator %in% c("+", "-", "(")) invalid("An operand is missing.")
    return(if (operator == "-") -left else left)
  }
  right <- constraint_coefficients(expr[[3L]], invalid)
  if (operator %in% c("+", "-")) {
    parts <- c(left, if (operator == "-") -right else right)
    result <- rowsum(as.numeric(parts), names(parts), reorder = FALSE)
    result <- setNames(result[, 1L], rownames(result))
  } else if (operator == "*" && min(length(left), length(right)) == 1L) {
    result <- if (length(left) == 1L) left[[1L]] * right else left * right[[1L]]
  } else if (operator == "/" && length(right) == 1L && right[[1L]] != 0) {
    result <- left / right[[1L]]
  } else {
    invalid("Multiply only by constants and divide only by nonzero constants.")
  }
  if (any(!is.finite(result))) invalid("All coefficients must be finite.")
  result[seq_along(result) == 1L | abs(result) > 0]
}

#' Align constraints with observed states and map higher-order successors to histories.
#' @noRd
transition_constraint_spec <- function(paths, states, order, constraints) {
  alphabet <- if (order == 1L) paths$states else trajectory_labels(states)
  if (!setequal(colnames(constraints), alphabet)) {
    stop("The columns of `constraints` must match the original states.", call. = FALSE)
  }
  if (order == 1L) {
    if (!setequal(rownames(constraints), alphabet)) {
      stop("The rows of `constraints` must match the states.", call. = FALSE)
    }
    spec <- parse_transition_constraints(constraints[alphabet, alphabet, drop = FALSE])
    return(list(histories = alphabet, spec = prepare_constraint_spec(spec)))
  }

  histories <- rownames(constraints)
  validate_history_names(histories, order)
  components <- unique(unlist(strsplit(histories, "-", fixed = TRUE)))
  if (!setequal(components, alphabet) || !all(paths$states %in% histories)) {
    stop("The constraint rows must use the original states and include every observed history.",
         call. = FALSE)
  }
  expanded <- matrix(0, length(histories), length(histories),
                     dimnames = list(histories, histories))
  successors <- outer(sub("^[^-]+-", "", histories), alphabet, paste, sep = "-")
  destination <- match(successors, histories)
  index <- cbind(as.vector(row(successors)), destination)
  available <- !is.na(destination)
  spec <- parse_transition_constraints(constraints[histories, alphabet, drop = FALSE])
  if (any(spec$fixed[!available] > 0, na.rm = TRUE)) {
    stop("A fixed positive probability leads to a history missing from `constraints`.",
         call. = FALSE)
  }
  spec$fixed[!available] <- 0
  list(histories = histories, spec = prepare_constraint_spec(spec),
       index = index[available, , drop = FALSE],
       available = available, expanded = expanded)
}

#' Prepare a feasibility system when a specification has linked probabilities.
#' @noRd
prepare_constraint_spec <- function(spec) {
  if (any(lengths(spec$relations) > 0L)) {
    spec$linked <- prepare_linked_probabilities(spec$fixed, spec$relations)
  }
  spec
}

#' Fit constrained transition probabilities and expand history rows back to a square matrix.
#' @noRd
fit_constrained_transitions <- function(counts, data) {
  fixed <- data$spec$fixed
  if (!is.null(data$expanded)) {
    if (!identical(rownames(counts), data$histories)) {
      expanded <- data$expanded
      expanded[rownames(counts), colnames(counts)] <- counts
      counts <- expanded
    }
    rectangular <- fixed
    rectangular[] <- 0
    rectangular[data$available] <- counts[data$index]
    counts <- rectangular
  }
  forbidden <- which(!is.na(fixed) & fixed <= 0 & counts > 0)
  if (length(forbidden)) {
    cell <- arrayInd(forbidden[1L], dim(counts))
    stop(sprintf("Observed %d transitions from %s to %s, which is fixed at zero.",
                 counts[forbidden[1L]], sQuote(rownames(counts)[cell[1L]]),
                 sQuote(colnames(counts)[cell[2L]])), call. = FALSE)
  }
  result <- if (!is.null(data$spec$linked)) {
    fit_linked_probabilities(counts, fixed, data$spec$linked)
  } else {
    fit_fixed_probabilities(counts, fixed)
  }
  if (!is.null(data$expanded)) {
    data$expanded[data$index] <- result$P[data$available]
    result$P <- data$expanded
  }
  result
}

#' Record model dimension on the transition matrix when it differs from the unrestricted dimension.
#' @noRd
set_constraint_df <- function(model, df) {
  if (df != chain_df(length(get_state_names(model)), attr(model, "order", exact = TRUE))) {
    attr(model$P, "constraint_df") <- df
  }
  model
}

#' Allocate leftover row mass in proportion to counts for free cells.
#' @noRd
fit_fixed_probabilities <- function(counts, fixed) {
  free <- is.na(fixed)
  P <- fixed
  P[free] <- 0
  remaining <- 1 - rowSums(P)
  size <- rowSums(free)
  tolerance <- 32 * .Machine$double.eps
  bad <- remaining < -tolerance | (size == 0L & abs(remaining) > tolerance)
  if (any(bad)) {
    stop("Fixed probabilities are incompatible with the row sum for ",
         paste(sQuote(rownames(P)[bad]), collapse = ", "), ".", call. = FALSE)
  }
  remaining <- pmax(remaining, 0)
  free_counts <- counts
  free_counts[!free] <- 0
  totals <- rowSums(free_counts)
  # A small positive free mass is feasible and must not be rounded to zero.
  if (any(remaining <= 0 & totals > 0 & size > 0L)) {
    observed_transition_excluded()
  }
  unidentified <- remaining > 0 & size > 1L & totals == 0
  if (any(unidentified)) {
    stop(errorCondition(paste0("The constrained likelihood has no unique maximizer for rows ",
                              paste(sQuote(rownames(P)[unidentified]), collapse = ", "), "."),
                        class = "markov_unidentified_fit"))
  }
  free_counts[totals == 0, ] <- 1
  P[free] <- (free_counts * (remaining / pmax(totals, 1)))[free]
  list(P = P, df = sum(pmax(size[remaining > 0] - 1L, 0)))
}

#' Express the row sums and affine relations as linear equalities in transition probabilities.
#' @noRd
constraint_equations <- function(fixed, relations) {
  linked <- which(lengths(relations) > 0L)
  symbols <- unique(unlist(lapply(relations[linked], function(x) names(x)[-1L])))
  coefficients <- matrix(0, length(linked), length(symbols),
                         dimnames = list(NULL, symbols))
  constant <- numeric(length(linked))
  for (i in seq_along(linked)) {
    expression <- relations[[linked[i]]]
    constant[i] <- expression[1L]
    coefficients[i, names(expression)[-1L]] <- expression[-1L]
  }
  # Express dependent cells in terms of a basis of independent cells.
  scales <- apply(abs(coefficients), 2L, max)
  scaled <- sweep(coefficients, 2L, scales, "/")
  if (any(abs(scaled) <= 0 & abs(coefficients) > 0)) {
    stop("The relation coefficients exceed the supported numerical range.", call. = FALSE)
  }
  decomposition <- qr(t(scaled), tol = 1e-12)
  basis <- decomposition$pivot[seq_len(decomposition$rank)]
  dependent <- setdiff(seq_along(linked), basis)
  A <- matrix(0, nrow(fixed) + length(dependent), length(fixed))
  A[cbind(as.vector(row(fixed)), seq_along(fixed))] <- 1
  b <- rep(1, nrow(fixed))
  if (length(dependent)) {
    weights <- t(qr.coef(qr(t(scaled[basis, , drop = FALSE]), tol = 1e-12),
                         t(scaled[dependent, , drop = FALSE])))
    rows <- nrow(fixed) + seq_along(dependent)
    A[rows, linked[basis]] <- -weights
    A[cbind(rows, linked[dependent])] <- 1
    b <- c(b, constant[dependent] - as.numeric(weights %*% constant[basis]))
  }
  if (any(!is.finite(A)) || any(!is.finite(b))) {
    stop("The relations exceed the supported numerical range.", call. = FALSE)
  }
  list(A = A, b = b)
}

#' Report an infeasible transition constraint system.
#' @noRd
infeasible_transition_constraints <- function() {
  stop("The fixed values and relations are infeasible.", call. = FALSE)
}

#' Report a transition with positive count and zero feasible probability.
#' @noRd
observed_transition_excluded <- function() {
  stop("The constraints force an observed transition to have probability zero.", call. = FALSE)
}

#' Scale the equality system and drop redundant equations after checking consistency.
#' @noRd
independent_constraint_rows <- function(A, b) {
  largest <- apply(abs(A), 1L, function(x) max(0, x))
  zero <- largest <= 0
  if (any(abs(b[zero]) > 1e-12)) {
    infeasible_transition_constraints()
  }
  A <- A[!zero, , drop = FALSE]
  b <- b[!zero]
  if (!nrow(A)) return(list(A = A, b = b))
  scale <- pmax(largest[!zero], abs(b))
  A <- A / scale
  b <- b / scale
  decomposition <- qr(t(A), tol = 1e-12)
  keep <- decomposition$pivot[seq_len(decomposition$rank)]
  # Verify consistency before dropping redundant equations.
  if (length(keep) < nrow(A)) {
    basis <- A[keep, , drop = FALSE]
    estimate <- if (length(keep)) qr.solve(basis, b[keep], tol = 1e-12) else rep(0, ncol(A))
    if (max(abs(A %*% estimate - b)) > 1e-12) {
      infeasible_transition_constraints()
    }
  }
  signs <- ifelse(b[keep] < 0, -1, 1)
  list(A = A[keep, , drop = FALSE] * signs, b = b[keep] * signs)
}

#' Optimize a linear objective over nonnegative probabilities subject to linear equalities.
#' @noRd
constraint_linear_program <- function(system, objective, infeasible = FALSE) {
  if (nrow(system$A) == length(objective)) {
    solution <- as.numeric(solve(system$A, system$b))
    if (any(solution < -1e-12)) {
      infeasible_transition_constraints()
    }
    return(pmax(solution, 0))
  }
  if (nrow(system$A) == 1L && all(system$A > 0)) {
    # One positive equality has an extreme point on each coordinate axis.
    endpoints <- system$b / as.numeric(system$A)
    if (all(is.finite(endpoints))) {
      solution <- numeric(length(objective))
      best <- which.max(objective * endpoints)
      solution[best] <- endpoints[best]
      return(solution)
    }
  }
  result <- tryCatch(
    boot::simplex(objective, A3 = system$A, b3 = system$b, maxi = TRUE,
                  n.iter = max(1000L, 20L * length(objective)), eps = 1e-14),
    error = function(e) NULL
  )
  if (is.null(result)) {
    solution <- constraint_program_on_face(system, objective, infeasible)
  } else {
    if (result$solved == -1L && infeasible) {
      infeasible_transition_constraints()
    }
    solution <- if (result$solved == 1L) result$soln
  }
  if (is.null(solution) || any(!is.finite(solution)) || any(solution < -1e-12) ||
      any(abs(system$A %*% solution - system$b) > 1e-12)) {
    stop("Could not solve the linear constraints to numerical accuracy.", call. = FALSE)
  }
  unname(pmax(solution, 0))
}

# The simplex solver can fail at a degenerate feasible basis. Eliminate
# variables fixed by the equalities and retry on the smaller system.
#' Retry a failed linear program after eliminating coordinates fixed by the equalities.
#' @noRd
constraint_program_on_face <- function(system, objective, infeasible) {
  A <- system$A
  basic <- qr(A, tol = 1e-12)$pivot[seq_len(nrow(A))]
  free <- setdiff(seq_along(objective), basic)
  reduced <- tryCatch(
    solve(A[, basic, drop = FALSE], cbind(system$b, A[, free, drop = FALSE])),
    error = function(e) NULL
  )
  if (is.null(reduced) || any(!is.finite(reduced))) return(NULL)
  fixed <- rowSums(abs(reduced[, -1L, drop = FALSE]) > 0) == 0L
  if (!any(fixed)) return(NULL)

  values <- reduced[fixed, 1L]
  if (any(values < -1e-12)) {
    infeasible_transition_constraints()
  }
  solution <- numeric(length(objective))
  known <- basic[fixed]
  solution[known] <- pmax(values, 0)
  remaining <- setdiff(seq_along(objective), known)
  rhs <- system$b - as.numeric(A[, known, drop = FALSE] %*% solution[known])
  smaller <- independent_constraint_rows(A[, remaining, drop = FALSE], rhs)
  solution[remaining] <- constraint_linear_program(smaller, objective[remaining], infeasible)
  solution
}

#' Average feasible points to find every coordinate that can be positive.
#' @noRd
constraint_face <- function(system, start) {
  # Average feasible points until each attainable coordinate is positive.
  total <- start
  points <- 1L
  repeat {
    missing <- total <= 0
    if (!any(missing)) break
    candidate <- constraint_linear_program(system, as.numeric(missing))
    if (!any(candidate[missing] > 0)) break
    total <- total + candidate
    points <- points + 1L
  }
  total / points
}

#' Find a feasible starting point and the dimension of the linked model.
#' @noRd
prepare_linked_probabilities <- function(fixed, relations) {
  equations <- constraint_equations(fixed, relations)
  free <- is.na(fixed)
  A <- equations$A[, free, drop = FALSE]
  b <- equations$b - as.numeric(equations$A[, !free, drop = FALSE] %*% fixed[!free])
  system <- independent_constraint_rows(A, b)
  if (!any(free)) {
    return(list(system = system, start = numeric(), df = 0L))
  }

  start <- constraint_linear_program(system, numeric(sum(free)), infeasible = TRUE)
  if (nrow(system$A) < length(start) && any(start == 0)) {
    start <- constraint_face(system, start)
  }
  positive <- start > 0
  system <- independent_constraint_rows(A[, positive, drop = FALSE], b)
  list(system = system, start = start, df = sum(positive) - nrow(system$A))
}

#' Maximize the conditional likelihood on the feasible face and restore fixed cells.
#' @noRd
fit_linked_probabilities <- function(counts, fixed, linked) {
  free <- is.na(fixed)
  start <- linked$start
  positive <- start > 0
  observed <- counts[free] > 0
  if (any(observed & !positive)) {
    observed_transition_excluded()
  }

  if (linked$df > 0L) {
    weights <- counts[free][positive]
    estimate <- maximize_linked_likelihood(linked$system, start[positive], weights)
    check_linked_identifiability(linked$system, estimate, weights > 0)
    start[positive] <- estimate
  }
  fixed[free] <- start
  list(P = fixed, df = linked$df)
}

#' Optimize the count-weighted log likelihood and check feasibility and optimality.
#' @noRd
maximize_linked_likelihood <- function(system, start, weights) {
  observed <- weights > 0
  if (!any(observed)) return(start)
  weight <- weights[observed] / sum(weights)
  # A finite, smooth extension lets line searches evaluate a trial at zero.
  floor <- max(sqrt(.Machine$double.xmin), min(1e-10, min(start[observed]) / 100))
  objective <- function(p) {
    x <- p[observed]
    safe <- pmax(x, floor)
    distance <- 1 - x / safe
    gradient <- numeric(length(p))
    gradient[observed] <- -weight * (1 + distance) / safe
    list(objective = sum(weight * (-log(safe) + distance + distance^2 / 2)),
         gradient = gradient)
  }
  constraint <- function(p) {
    list(constraints = as.numeric(system$A %*% p - system$b), jacobian = system$A)
  }
  result <- nloptr::nloptr(
    x0 = start, eval_f = objective, lb = rep(0, length(start)),
    eval_g_eq = constraint,
    opts = list(algorithm = "NLOPT_LD_SLSQP", xtol_rel = 1e-12,
                maxeval = 2000L,
                tol_constraints_eq = rep(1e-13, length(system$b)))
  )
  p <- result$solution
  if (any(!is.finite(p)) || any(p < 0) || any(p[observed] < floor) ||
      any(abs(system$A %*% p - system$b) > 5e-13)) {
    stop("The constrained likelihood optimizer did not find a feasible solution.",
         call. = FALSE)
  }
  gradient <- objective(p)$gradient
  best <- constraint_linear_program(system, -gradient)
  # Convexity bounds the remaining improvement by this linearized gap.
  if (sum(gradient * (p - best)) > 1e-7) {
    stop("The constrained likelihood optimizer did not converge.", call. = FALSE)
  }
  p
}

#' Check for alternative maximizers after holding observed transition probabilities fixed.
#' @noRd
check_linked_identifiability <- function(system, estimate, observed) {
  free <- system$A[, !observed, drop = FALSE]
  if (!ncol(free) || qr(free, tol = 1e-12)$rank == ncol(free)) return(invisible(NULL))
  remainder <- as.numeric(system$b - system$A[, observed, drop = FALSE] %*% estimate[observed])
  slice <- independent_constraint_rows(free, remainder)
  positive <- constraint_face(slice, estimate[!observed]) > 0
  if (any(positive) && qr(slice$A[, positive, drop = FALSE], tol = 1e-12)$rank < sum(positive)) {
    stop(errorCondition("The constrained likelihood has no unique maximizer for unobserved transitions.",
                        class = "markov_unidentified_fit"))
  }
  invisible(NULL)
}
