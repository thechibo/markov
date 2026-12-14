test_that("date labels are preserved across the fitting and prediction interfaces", {
  a <- as.Date("2026-01-01")
  b <- as.Date("2026-01-02")
  dated <- c(b, b, a, a, b)
  labels <- as.character(dated)
  model <- fit(labels)
  expect_identical(path(dated)$states, labels)
  legacy <- path(labels)
  legacy$states <- dated
  expect_identical(as.path(legacy), path(dated))
  expect_identical(chain_parameters(fit(list(legacy))), chain_parameters(model))
  expect_identical(path(b, a)$states, c("2026-01-02", "2026-01-01"))
  expect_identical(chain_parameters(fit(dated)), chain_parameters(model))
  expect_identical(chain_parameters(fit(list(dated, dated))),
                   chain_parameters(fit(list(labels, labels))))
  expect_identical(chain_parameters(fit(paths(as.path(dated), as.path(dated)))),
                   chain_parameters(model))
  expect_identical(chain_parameters(fit(dated, states = c(a, b))),
                   chain_parameters(fit(labels, states = as.character(c(a, b)))))
  expect_identical(trans_counts(list(dated, labels)), trans_counts(list(labels, labels)))
  expect_identical(logLik(model, dated), logLik(model, labels))
  expect_identical(predict(model, dated), predict(model, labels))
  expect_identical(sojourn_summary(dated, b), sojourn_summary(labels, as.character(b)))
  dated_sample <- rep(dated, 12L)
  expect_identical(test_prob(dated_sample, c(b, a), 0.5)$estimate,
                   test_prob(as.character(dated_sample), c("2026-01-02", "2026-01-01"), 0.5)$estimate)
  expect_error(fit(dated, order = 2L), "cannot contain '-'", fixed = TRUE)
})

test_that("equivalent instants and durations use common labels before pooling", {
  time <- as.POSIXct(c(0, 0, 0.5, 0.5, 0), origin = "1970-01-01", tz = "UTC")
  labels <- c("1970-01-01 00:00:00 UTC", "1970-01-01 00:00:00 UTC [0.5]")
  pacific <- as.POSIXlt(time, tz = "America/Los_Angeles")
  expect_identical(as.path(pacific)$states, labels[c(1, 1, 2, 2, 1)])
  expect_identical(chain_parameters(fit(pacific)), chain_parameters(fit(time)))
  expect_identical(chain_parameters(fit(list(time, pacific), states = rev(pacific[c(1, 3)]))),
                   chain_parameters(fit(as.path(time)$states, states = rev(labels))))
  expect_identical(path(pacific[1L], time[3L])$states, labels)
  expect_identical(as.path(time[c(1L, NA_integer_)])$states, c(labels[1L], NA_character_))

  hours <- as.difftime(c(1, 1, 2, 2, 1), units = "hours")
  minutes <- as.difftime(c(60, 60, 120, 120, 60), units = "mins")
  model <- fit(list(hours, minutes), states = hours[c(1L, 3L)])
  expect_identical(get_state_names(model), c("3600 s", "7200 s"))
  expect_identical(chain_parameters(model), chain_parameters(fit(minutes)))
  expect_identical(predict(model, hours), predict(model, minutes))
  expect_identical(path(hours[1L], minutes[3L])$states, c("3600 s", "7200 s"))
  expect_identical(as.path(hours[c(1L, NA_integer_)])$states, c("3600 s", NA_character_))
  expect_identical(hit_mean(model, from = hours[1L], to = minutes[3L]),
                   hit_mean(model, from = "3600 s", to = "7200 s"))
  expect_identical(avail(model, 1L, up = hours[1L]), avail(model, 1L, up = "3600 s"))
  expect_identical(mttf(model, up = hours[1L]), mttf(model, up = "3600 s"))
  expect_identical(state_prob(model, 1L, initial = minutes[3L]),
                   state_prob(model, 1L, initial = "7200 s"))
  expect_identical(as.character(sim(1L, model, initial = minutes[3L])), "7200 s")
})

test_that("state labels retain names and handle missing or unsupported values", {
  dated <- as.Date(c("2026-01-01", NA, "2026-01-01"))
  expect_message(model <- fit(dated), "Missing observations detected.", fixed = TRUE)
  expect_identical(get_state_names(model), "2026-01-01")
  expect_identical(as.path(setNames(dated, letters[1:3]))$states,
                   setNames(as.character(dated), letters[1:3]))
  fractional <- structure(c(0.1, 0.2), class = "Date")
  expect_length(unique(as.path(fractional)$states), 2L)
  expect_error(as.path(structure(Inf, class = "Date")), "cannot contain NaN, Inf, or -Inf")
  expect_error(as.path(as.difftime(c(Inf, 1), units = "secs")), "cannot contain NaN, Inf, or -Inf")
  expect_error(as.path(as.POSIXct(c(Inf, 0), origin = "1970-01-01", tz = "UTC")),
               "cannot contain NaN, Inf, or -Inf")
  expect_error(as.path(as.POSIXct(1e300, origin = "1970-01-01", tz = "UTC")),
               "cannot be represented as labels")

  tagged <- structure(c(1L, 2L, 1L), class = "custom_state_values")
  expect_error(fit(tagged), "Unsupported state class")
  expect_error(fit(list(tagged)), "Unsupported state class")
  expect_error(fit(c(1L, 2L, 1L), states = structure(1:2, class = class(tagged))),
               "Unsupported state class")
  expect_identical(chain_parameters(fit(I(c(1L, 2L, 1L)))),
                   chain_parameters(fit(c(1L, 2L, 1L))))
  expect_error(as.path(character()), "nonempty vector")
  indexed <- as.path(stats::ts(c(1, 2, 1), frequency = 4))
  expect_error(as.path(indexed, step = 1:3), "already supplies its index")
})

test_that("counts and probabilities reject unrelated vector classes", {
  hours <- as.difftime(c(1, 2), units = "hours")
  prob <- as.difftime(c(0.4, 0.6), units = "secs")
  x <- fit(c("a", "a", "b", "b", "a"))
  expect_error(path("a", "b", step = hours), "`step` must contain")
  expect_error(predict(x, "a", time = hours), "`time` must be")
  expect_error(avail(x, hours[1L], up = "a"), "`time` must be")
  expect_error(Ppower(x$P, hours), "`k`")
  expect_error(x$P %^% hours[1L], "`k`")
  expect_error(StochVec(c(0.4, 0.6), prob), "Input must be numeric")
  expect_error(MarkovChain(prob, x$P), "Input must be numeric")
  expect_error(state_prob(x, time = 1L, initial = structure(c(0.4, 0.6), class = "quantity")),
               "one probability per state")
  expect_false(is_positive_integer(structure(1, class = "quantity")))
  expect_true(is_positive_integer(setNames(1, "first")))
})
