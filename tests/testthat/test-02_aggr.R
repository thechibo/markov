test_that("exact aggregation respects group and initial state ordering", {
  P <- StochMat(matrix(c(0.2, 0.3, 0.5,
                         0.4, 0.1, 0.5,
                         0.1, 0.2, 0.7), 3, byrow = TRUE))
  groups <- list(B = "3", A = c("2", "1"))
  result <- aggr(MarkovChain(c(0.4, 0.4, 0.2), P), groups)
  expect_s3_class(result, "MarkovChain")
  expect_equal(as.numeric(result$a), c(0.2, 0.8))
  expect_equal(rownames(result$P), c("B", "A"))
  expect_equal(as.numeric(result$P), c(0.7, 0.5, 0.3, 0.5))
  expect_equal(aggr(P, list(all = c("1", "2", "3"))),
    StochMat(matrix(1, dimnames = list("all", "all"))))
  expect_equal(aggr(StochMat(matrix(1)), list(one = "1")),
    StochMat(matrix(1, dimnames = list("one", "one"))))
  expect_error(aggr(P, list(A = c("1", "2"), B = "2")), "partition")
  expect_error(aggr(P, unname(groups)), "group names")
  expect_error(aggr(P, groups, tol = -1), "nonnegative")
})

test_that("approximate aggregation uses stationary or uniform weights", {
  P <- StochMat(matrix(c(0.5, 0.2, 0.3,
                         0.2, 0.6, 0.2,
                         0.3, 0.2, 0.5), 3, byrow = TRUE))
  groups <- list(A = c("1", "2"), B = "3")
  expect_error(aggr(P, groups), "lumpable")
  expect_equal(aggr(P, groups, force = TRUE)["A", "B"], 0.25)

  transient <- StochMat(matrix(c(0.5, 0, 0.5,
                                 0, 0.2, 0.8,
                                 0, 0, 1), 3, byrow = TRUE))
  expect_equal(aggr(transient, groups, force = TRUE)["A", "B"], 0.65)
})

test_that("aggregation partitions the histories of a higher-order chain", {
  histories <- c("a-b", "b-a")
  P <- matrix(c(0, 1, 1, 0), 2L, dimnames = list(histories, histories))
  model <- MarkovChain(setNames(c(1, 0), histories), P, order = 2L)
  groups <- list(merged = histories)
  reduced <- aggr(model, groups)
  expect_identical(attr(reduced, "order", exact = TRUE), 1L)
  expect_identical(get_state_names(reduced), "merged")
  expect_identical(as.numeric(reduced$a), 1)
  expect_identical(as.numeric(reduced$P), 1)
  expect_error(aggr(model, groups, force = NA), "force.*TRUE or FALSE")
})
