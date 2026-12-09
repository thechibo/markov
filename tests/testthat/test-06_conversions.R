conversion_messages <- function(expr) {
  messages <- character()
  value <- withCallingHandlers(expr, message = function(c) {
    messages <<- c(messages, trimws(conditionMessage(c)))
    invokeRestart("muffleMessage")
  })
  list(value = value, messages = messages)
}

test_that("stochastic constructors report generated labels once", {
  P <- matrix(c(0.8, 0.3, 0.2, 0.7), 2)
  result <- conversion_messages(StochMat(P))
  expect_identical(result$messages,
                   "State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.")
  expect_identical(dimnames(result$value), list(c("1", "2"), c("1", "2")))
  dimnames(P) <- list(c("low", "high"), c("low", "high"))
  expect_no_message(named <- StochMat(P))
  expect_identical(dimnames(named), dimnames(P))

  result <- conversion_messages(StochVec(c(0.4, 0.6)))
  expect_identical(result$messages,
                   "State names were missing from the vector. Assigned sequential names starting at 1.")
  expect_identical(names(result$value), c("1", "2"))
  expect_no_message(StochVec(c(low = 0.4, high = 0.6)))
})

test_that("explicit path conversions report added or discarded indices", {
  result <- conversion_messages(as.path(c("a", "b", "a")))
  expect_identical(result$messages, "No observation steps supplied. Numbered the path from step 1.")
  expect_identical(result$value$step, 1:3)
  expect_no_message(path("a", "b", "a", step = 2:4))

  series <- stats::ts(c(1, 2, 1), start = c(2020, 3), frequency = 4)
  expect_no_message(indexed <- as.path(series))
  expect_equal(indexed$time, as.vector(stats::time(series)))
  expect_identical(indexed$frequency, 4)
  expect_no_message(fit(c("a", "b", "a")))

  data <- rbind(first = c("a", "b", "a"), second = c("b", "a", "b"))
  result <- conversion_messages(paths(data))
  expect_identical(result$messages, "No shared steps supplied. Numbered the matrix columns from step 1.")
  expect_identical(result$value$step, 1:3)
  out <- conversion_messages(as.matrix(result$value))
  expect_identical(out$messages,
                   "Converted aligned paths to a state matrix. The observation index was dropped.")
  expect_identical(out$value, data)
})

test_that("conversion messages explain when state metadata is dropped", {
  a <- ordered(c("b", "b", "a", "a", "b"), levels = c("a", "b"))
  b <- ordered(as.character(a), levels = c("b", "a"))
  expect_no_message(preserved <- fit(list(a, a)))
  expect_identical(get_state_names(preserved), c("a", "b"))
  result <- conversion_messages(fit(list(a, b)))
  expect_identical(result$messages,
                   paste0("Pooled factor states as character labels. Factor levels and ordering were dropped. ",
                          "An inferred state alphabet follows first appearance."))
  expect_identical(get_state_names(result$value), c("b", "a"))

  result <- conversion_messages(as.path(as.Date(c("2026-01-01", "2026-01-02")), step = 1:2))
  expect_identical(result$messages,
                   "Converted temporal state values in `x` to character labels. The original temporal class was dropped.")
  expect_identical(result$value$states, c("2026-01-01", "2026-01-02"))
})

test_that("conversions distinguish partial labels and explain omitted metadata", {
  P <- diag(2)
  rownames(P) <- c("1", "2")
  result <- conversion_messages(StochMat(P))
  expect_identical(result$messages,
                   "State labels were missing from the matrix columns. Assigned sequential labels starting at 1.")
  expect_identical(rownames(result$value), colnames(result$value))
  result <- conversion_messages(StochMat(t(P)))
  expect_identical(result$messages,
                   "State labels were missing from the matrix rows. Assigned sequential labels starting at 1.")

  series <- stats::ts(matrix(c(1, 2, 1), ncol = 1, dimnames = list(NULL, "sensor")))
  result <- conversion_messages(as.path(series))
  expect_identical(result$messages,
                   "Converted a one-column time series to a path. The series column name was dropped.")
  expect_identical(result$value$states, c(1, 2, 1))
  expect_equal(result$value$time, as.vector(stats::time(series)))

  first <- path(ordered(c("a", "b", "a")), step = 1:3)
  result <- conversion_messages(as.matrix(paths(first)))
  expect_identical(result$messages,
                   paste0("Converted aligned paths to a state matrix. The observation index was dropped.",
                          " Factor levels and ordering were also dropped."))
  expect_identical(as.vector(result$value), c("a", "b", "a"))
  expect_message(as.path(I(c(1, 2)), step = 1:2), "Removed the AsIs wrapper", fixed = TRUE)
})
