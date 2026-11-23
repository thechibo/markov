test_that("edge tables preserve direction, thresholds and self-transitions", {
  P <- StochMat(matrix(c(0.75, 0.25, 1, 0), 2, byrow = TRUE))
  expect_identical(trans_edges(P),
    data.frame(from = c("1", "1", "2"), to = c("1", "2", "1"),
               prob = c(0.75, 0.25, 1)))
  expect_identical(trans_edges(P, 0.75)$prob, c(0.75, 1))
  expect_equal(nrow(trans_edges(StochMat(matrix(0.5, 2, 2)), 1)), 0L)
  expect_error(trans_edges(P, NA_real_), "min_prob")
})

test_that("plots dispatch and condition fitted occupancy on follow-up", {
  output <- tempfile(fileext = ".pdf")
  grDevices::pdf(output)
  on.exit({
    grDevices::dev.off()
    unlink(output)
  })

  P <- StochMat(matrix(c(0.75, 0.25, 0.5, 0.5), 2, byrow = TRUE))
  x <- MarkovChain(c(1, 0), P)
  expect_identical(plot(P), trans_edges(P))
  expect_identical(plot(x, min_prob = 1), trans_edges(x, min_prob = 1))
  expect_equal(plot(StochMat(matrix(1)))$prob, 1)
  paths <- list(c("1", "2", "2"), c("2", "1"))
  comparison <- plot_fit(x, paths)
  expect_equal(comparison$n, c(2, 2, 1))
  expect_equal(unname(comparison$observed), rbind(c(0.5, 0.5),
    c(0.5, 0.5), c(0, 1)))
  expect_equal(unname(comparison$fitted), rbind(c(0.5, 0.5),
    c(0.625, 0.375), c(0.6875, 0.3125)))
})
