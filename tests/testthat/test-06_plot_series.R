test_that("plot_p displays labeled powers for both model classes", {
  output <- tempfile(fileext = ".pdf")
  grDevices::pdf(output)
  on.exit({
    grDevices::dev.off()
    unlink(output)
  })

  P <- StochMat(matrix(c(0.75, 0.25, 0.5, 0.5), 2, byrow = TRUE))
  x <- MarkovChain(c(1, 0), P)
  result <- withVisible(plot_p(x, k = 2))
  expect_false(result$visible)
  expect_equal(result$value, P %*% P)
  expect_equal(plot_p(P, k = 0, labels = FALSE, palette = c("white", "black")),
               structure(diag(2), dimnames = dimnames(P)))
  expect_equal(unname(plot_p(StochMat(matrix(1)))), matrix(1))
  expect_error(plot_p(x, k = 0.5), "`k`")
  expect_error(plot_p(x, labels = NA), "`labels`")
  expect_error(plot_p(x, palette = c("white", "bogus")), "`palette`")
})

test_that("plot_paths retains run boundaries, gaps and custom colors", {
  output <- tempfile(fileext = ".pdf")
  grDevices::pdf(output)
  on.exit({
    grDevices::dev.off()
    unlink(output)
  })

  a <- path(c("up", "up", "up", "down"), step = c(0, 1, 4, 5))
  expect_identical(formals(plot_paths)$lwd, 9)
  colors <- c(down = "orange", up = "blue")
  result <- withVisible(plot_paths(list(a, c("up", NA, "up")), palette = colors))
  expect_false(result$visible)
  expect_identical(result$value, data.frame(
    path = c(1L, 1L, 1L, 2L, 2L), start = c(0, 4, 5, 1, 3),
    end = c(1, 4, 5, 1, 3), state = c("up", "up", "down", "up", "up"),
    color = c("blue", "blue", "orange", "blue", "blue")
  ))
  expect_equal(nrow(plot_paths(c(NA_character_, NA_character_))), 0L)
  expect_equal(nrow(plot_paths(paths(first = a, second = a))), 6L)
  expect_equal(plot_paths(a, palette = c("blue", "orange"))$color,
               c("blue", "blue", "orange"))
  expect_equal(nrow(plot_paths(a, lwd = 3)), 3L)
  expect_error(plot_paths(a, lwd = 0), "`lwd`")
  expect_error(plot_paths(a, palette = c(up = "blue")), "`palette`")
  expect_error(plot_paths(list()), "at least one path")
})

test_that("probability curve plots share horizons and use existing CI calculations", {
  output <- tempfile(fileext = ".pdf")
  grDevices::pdf(output)
  on.exit({
    grDevices::dev.off()
    unlink(output)
  })

  P <- StochMat(matrix(c(0.75, 0.25, 0.5, 0.5), 2, byrow = TRUE))
  x <- MarkovChain(c(1, 0), P)
  fitted <- ci_fixture(x, 400L)
  result <- plot_rel(x, c(2, 0, 2, 1), up = "1", which = c("avail", "rel"))
  expect_equal(result$time, rep(0:2, 2))
  expect_equal(result$curve, rep(c("avail", "rel"), each = 3))
  expect_equal(result$estimate, c(1, 0.75, 0.6875, 1, 0.75, 0.5625))
  expect_equal(plot_rel(fitted, 2L, 1L, interval = TRUE)$lower,
               ci_rel(fitted, 2L, 1L)$lower)
  expect_error(plot_rel(x, 1L, 1L, which = "availability"), "which")

  occupancy <- plot_state_prob(x, 0:1, states = c("2", "1"))
  expect_identical(occupancy$state, rep(c("2", "1"), 2))
  expect_equal(occupancy$estimate, c(0, 1, 0.25, 0.75))
  interval <- plot_state_prob(fitted, 0:2, states = c("2", "1"), interval = TRUE)
  ordinary <- ci_state_prob(fitted, 0:2)
  expect_equal(interval$upper, ordinary$upper[c(2, 1, 4, 3, 6, 5)])
  expect_equal(plot_state_prob(P, 0, initial = "2", states = "2")$estimate, 1)
  expect_error(plot_state_prob(x, 1, states = "other"), "states")
})

test_that("first-passage curves accumulate positive-step hits over skipped horizons", {
  output <- tempfile(fileext = ".pdf")
  grDevices::pdf(output)
  on.exit({
    grDevices::dev.off()
    unlink(output)
  })

  P <- StochMat(matrix(c(0.75, 0.25, 0.5, 0.5), 2, byrow = TRUE))
  result <- plot_hit(P, c(4, 0, 1, 1), to = "2", from = c("2", "1"))
  expect_equal(result$time, rep(c(0, 1, 4), each = 2))
  expect_equal(result$from, rep(c("2", "1"), 3))
  mass <- hit_at(P, 1:4, to = "2", from = c("2", "1"))
  expect_equal(result$estimate, unname(c(0, 0, mass[, 1], rowSums(mass))))
  expect_equal(plot_hit(P, 1000000, to = "2", from = "1")$estimate, 1)
  expect_equal(plot_hit(P, 0, to = "2")$estimate, c(0, 0))
  expect_error(plot_hit(P, -1, to = "2"), "time")
})
test_that("plotting interfaces accept titles, axis labels and graphics options", {
  output <- tempfile(fileext = ".pdf")
  grDevices::pdf(output)
  on.exit({
    grDevices::dev.off()
    unlink(output)
  })

  P <- StochMat(matrix(c(0.75, 0.25, 0.5, 0.5), 2, byrow = TRUE))
  x <- MarkovChain(c(1, 0), P)
  args <- list(main = "Custom title", xlab = "Horizontal", ylab = "Vertical",
               cex.axis = 0.7)
  calls <- list(
    function(...) plot(x, ...),
    function(...) plot(P, ...),
    function(...) plot_p(P, ...),
    function(...) plot_paths(c("1", "2"), ...),
    function(...) plot_fit(x, c("1", "2"), ...),
    function(...) plot_hit(x, 0:2, to = "2", ...),
    function(...) plot_state_prob(x, 0:2, ...),
    function(...) plot_rel(x, 0:2, up = "1", ...)
  )
  for (draw in calls) expect_no_error(do.call(draw, args))

  forecast <- do.call(plot_predict, c(list(x = ci_fixture(x, 50L), n = 2L,
                                          ylim = c(0.2, 0.6), yaxs = "i"), args))
  expect_equal(graphics::par("usr")[3:4], c(0.2, 0.6))
  expect_equal(forecast$estimate, c(0.75, 0.25, 0.6875, 0.3125))
})
