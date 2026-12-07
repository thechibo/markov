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

test_that("higher-order fit plots average over the starting histories still observed", {
  output <- tempfile(fileext = ".pdf")
  grDevices::pdf(output)
  on.exit({
    grDevices::dev.off()
    unlink(output)
  })

  histories <- c("b-a", "a-b", "a-a", "b-b")
  P <- matrix(c(0, 0.8, 0.2, 0,
                0.6, 0, 0, 0.4,
                0, 0.3, 0.7, 0,
                0.3, 0, 0, 0.7), 4, byrow = TRUE,
              dimnames = list(histories, histories))
  chain <- MarkovChain(setNames(c(0, 0, 0, 1), histories), P, order = 2)
  paths <- list(c("a", "b", "a", "b"), c("b", "a", "a"), c("a", "a"))
  plotted <- withVisible(plot_fit(chain, paths))
  comparison <- plotted$value
  expect_false(plotted$visible)
  expect_equal(comparison$time, 0:2)
  expect_equal(comparison$n, c(3, 2, 1))
  expect_identical(colnames(comparison$observed), c("b", "a"))
  expect_identical(dimnames(comparison$fitted), dimnames(comparison$observed))
  expect_equal(unname(comparison$observed),
               rbind(c(1 / 3, 2 / 3), c(0, 1), c(1, 0)))
  expect_equal(unname(comparison$fitted),
               rbind(c(1 / 3, 2 / 3), c(0.6, 0.4), c(0.76, 0.24)))
  expect_equal(plot_fit(chain$P, paths), comparison)
})

test_that("higher-order fit plots validate starts and allow later unseen histories", {
  output <- tempfile(fileext = ".pdf")
  grDevices::pdf(output)
  on.exit({
    grDevices::dev.off()
    unlink(output)
  })

  histories <- c("c-a-a", "a-a-b", "a-b-b", "b-b-b")
  P <- diag(4)[c(2L, 3L, 4L, 4L), ]
  dimnames(P) <- list(histories, histories)
  chain <- MarkovChain(setNames(c(1, 0, 0, 0), histories), P, order = 3)
  comparison <- plot_fit(chain, c("c", "a", "a", "c"))
  expect_equal(comparison$time, 0:1)
  expect_equal(comparison$observed[, "c"], c("0" = 0, "1" = 1))
  expect_equal(comparison$fitted[, "c"], c("0" = 0, "1" = 0))
  expect_equal(comparison$fitted[, "b"], c("0" = 0, "1" = 1))
  expect_equal(plot_fit(chain, c("c", "a", "a"))$time, 0L)
  expect_error(plot_fit(chain, list(c("c", "a", "a"), "b")), "Too short: 2")
  expect_error(plot_fit(chain, c("a", "a", "c")), "Starting histories absent.*a-a-c")
})
test_that("transition graph requires a scalar label flag", {
  expect_error(plot(StochMat(diag(2)), labels = NA), "labels.*TRUE or FALSE")
})
