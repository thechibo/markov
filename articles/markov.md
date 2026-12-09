# markov

``` r

library(markov)
```

## Work directly with a transition matrix

Use `%^%` for a single integer power. Availability and reliability
accept a transition matrix and an initial distribution. Here state 1 is
operational.

``` r

P <- matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2L, byrow = TRUE)
P %^% 3L
#>       [,1]  [,2]
#> [1,] 0.650 0.350
#> [2,] 0.525 0.475
avail(P, time = 1:3, up = 1L, initial = c(1, 0))
#> [1] 0.80 0.70 0.65
rel(P, time = 1:3, up = 1L, initial = c(1, 0))
#> [1] 0.800 0.640 0.512
```

## Fit independent paths

Use [`path()`](https://thechibo.github.io/markov/reference/path.md) to
store state labels with their observation steps. Leave `step` out to
number the observations from one. A list can hold independent paths of
unequal lengths. Transition counts never join separate paths.

``` r

paths <- list(first = path("a", "b", "a", step = 0:2),
              second = path(c("b", "a")))
#> No observation steps supplied. Numbered the path from step 1.
trans_counts(paths)
#>   a b
#> a 0 1
#> b 2 0
fit(paths)
#> Markov Chain
#>   Order: 1 
#>   Number of states: 2 
#>   State names: a, b 
#> 
#>   Initial distribution (a):
#>       a   b 
#>     0.5 0.5 
#> 
#>   Transition matrix (P):
#>       a b
#>     a 0 1
#>     b 1 0
```

When paths share all their observation steps,
[`paths()`](https://thechibo.github.io/markov/reference/paths.md) checks
alignment and lets you select rows or time columns. A univariate `ts`
can be used directly or converted to a path to inspect its retained
index.

``` r

panel <- paths(first = path("a", "b", "a"), second = path("b", "a", "b"))
#> No observation steps supplied. Numbered the path from step 1.
#> No observation steps supplied. Numbered the path from step 1.
fit(panel)
#> Markov Chain
#>   Order: 1 
#>   Number of states: 2 
#>   State names: a, b 
#> 
#>   Initial distribution (a):
#>       a   b 
#>     0.5 0.5 
#> 
#>   Transition matrix (P):
#>       a b
#>     a 0 1
#>     b 1 0
panel[, 2:3]
#>        2   3  
#> first  "b" "a"
#> second "a" "b"
recorded <- stats::ts(c(1L, 2L, 1L), start = 2020, frequency = 4)
as.path(recorded)$time
#> [1] 2020.00 2020.25 2020.50
fit(recorded)
#> Markov Chain
#>   Order: 1 
#>   Number of states: 2 
#>   State names: 1, 2 
#> 
#>   Initial distribution (a):
#>     1 2 
#>     1 0 
#> 
#>   Transition matrix (P):
#>       1 2
#>     1 0 1
#>     2 1 0
```

## Fit paths with missing observations

For an unrestricted first-order chain,
[`fit()`](https://thechibo.github.io/markov/reference/fit.md) detects
missing observations and reports that it is using the observed-data
likelihood. This assumes the observation mechanism can be ignored in
likelihood inference. An explicit `NA` occupies its step on the original
grid. An indexed path can also omit that step. In either form,
observations two steps apart contribute an entry of the squared
transition matrix to the likelihood. Each independent path is
conditioned on its first observed state.

``` r

incomplete <- c("a", "a", NA, "b", "b", "a", "b")
missing_fit <- fit(incomplete)
#> Missing observations detected. Using the observed-data likelihood.
missing_fit$P
#> Stochastic Matrix
#>   dim: 2 x 2 
#>             a         b
#>   a 0.4119458 0.5880542
#>   b 0.3847704 0.6152296
logLik(missing_fit, paths = incomplete)
#> 'log Lik.' -3.362791 (df=2)

skipped <- path(incomplete[-3L], step = c(1:2, 4:7))
logLik(missing_fit, paths = skipped)
#> 'log Lik.' -3.362791 (df=2)
```

## Forecast future states

Fit the chain on the initial segment of the sequence, then pass the
observations available at the forecast origin to
[`predict()`](https://rdrr.io/r/stats/predict.html). The last two
observations initialize this second-order chain. Each row gives the
state probabilities at the corresponding number of steps ahead.

``` r

observed <- c("a", "a", "b", "b", "a", "b", "a", "a", "b", "b", "a", "a",
              "a", "b", "b", "b", "a", "a", "b", "b", "a", "b", "a", "a", "b")
order <- 2L
train_end <- 17L
training <- observed[seq_len(train_end)]
model <- fit(training, order = order)
predict(model, newdata = training, time = 1:3)
#>           a         b
#> 1 0.6666667 0.3333333
#> 2 0.2500000 0.7500000
#> 3 0.4097222 0.5902778
```

To assess one-step forecasts, keep the fitted transition probabilities
fixed. For each held-out observation, forecast from the preceding
observations, then compare the forecast with the state that occurred.
Accuracy uses the state with the highest probability and resolves ties
in column order. Mean log loss is the negative average log probability
assigned to the observed states. Lower log loss is better, and assigning
probability zero to an observed state gives infinite loss.

``` r

test_steps <- seq.int(train_end + 1L, length(observed))
recent <- lapply(test_steps, function(i) observed[seq.int(i - order, i - 1L)])
probabilities <- do.call(rbind, predict(model, newdata = recent))
actual <- observed[test_steps]
predicted <- colnames(probabilities)[max.col(probabilities, ties.method = "first")]
actual_prob <- probabilities[cbind(seq_along(actual), match(actual, colnames(probabilities)))]
c(accuracy = mean(predicted == actual), log_loss = -mean(log(actual_prob)))
#>  accuracy  log_loss 
#> 0.7500000 0.5558206
```

## Check geometric sojourn durations

In a homogeneous first-order chain, the probability of leaving a state
is constant at every step of a run. Use
[`sojourn_summary()`](https://thechibo.github.io/markov/reference/sojourn_summary.md)
to compare the empirical survivor curve with the fitted geometric curve.
The risk set at each age includes runs with an observed stay or exit at
that age. Runs still in progress at the end of a path contribute their
observed stays.

``` r

paths <- list(c("a", "a", "b", "a", "b"),
              c("b", "a", "a", "a", "b", "a", "a"))
durations <- sojourn_summary(paths, state = "a")
durations$runs
#>   path start end duration exit_observed destination
#> 1    1     1   2        2          TRUE           b
#> 2    1     4   4        1          TRUE           b
#> 3    2     2   4        3          TRUE           b
#> 4    2     6   7        2         FALSE        <NA>
durations$curve
#>   age at_risk exits empirical_survivor fitted_survivor
#> 1   1       4     1              0.750       0.5714286
#> 2   2       2     1              0.375       0.3265306
#> 3   3       1     1              0.000       0.1865889
set.seed(42)
test_sojourn(paths, state = "a", R = 199)
#> 
#>  Geometric sojourn goodness-of-fit test (parametric bootstrap)
#> 
#> data:  paths (state 'a')
#> D = 0.37318, R = 199, p-value = 0.445
#> sample estimates:
#> exit probability 
#>        0.4285714
```

[`test_sojourn()`](https://thechibo.github.io/markov/reference/test_sojourn.md)
scales the largest gap between the two curves by the square root of the
number of runs with an observed transition. Its p-value compares the
resulting statistic with those from paths simulated under the fitted
model.

## Fit a constrained transition matrix

Supply a named character matrix to
[`fit()`](https://thechibo.github.io/markov/reference/fit.md). Rows
describe the current state and columns the next state. Use `NA` for free
cells, numbers in quotes for fixed cells, and a shared parameter name to
link probabilities.

``` r

paths <- list(c("a", "c", "b", "a", "a", "b", "b", "a"),
              c("c", "c", "b"))
constraints <- rbind(
  a = c(a = "1 - 4p", b = "p", c = "3p"),
  b = c(a = "p",      b = NA,  c = "0"),
  c = c(a = "0.20",   b = NA,  c = NA)
)
fit(paths, constraints = constraints)$P
#> Stochastic Matrix
#>   dim: 3 x 3 
#>             a         b         c
#>   a 0.2103479 0.1974130 0.5922391
#>   b 0.1974130 0.8025870 0.0000000
#>   c 0.2000000 0.5333333 0.2666667
```

In this fit the probabilities of moving from `a` to `b` and from `b` to
`a` share the value `p`. The probability of moving from `a` to `c` is
three times as large. To fix the shared probability at 0.1, set one of
the linked cells to `"p = 0.1"` before calling
[`fit()`](https://thechibo.github.io/markov/reference/fit.md).

## Quantify uncertainty in forecasts and stationary probabilities

For an unrestricted fit,
[`ci_stat()`](https://thechibo.github.io/markov/reference/ci_stat.md)
gives pointwise intervals for its stationary probabilities. Supply the
number of observed transitions as `n` to get intervals from
[`predict()`](https://rdrr.io/r/stats/predict.html), conditional on the
supplied path.

``` r

observed <- rep(c("a", "a", "b", "b", "a", "b"), 20)
model <- fit(observed)
n <- length(observed) - 1L
ci_stat(model, n = n)
#>   state  estimate  std.error     lower     upper
#> 1     a 0.4978723 0.03261611 0.4339459 0.5617987
#> 2     b 0.5021277 0.03261611 0.4382013 0.5660541
predict(model, newdata = "a", time = c(1L, 3L), n = n)
#>   time state  estimate  std.error     lower     upper
#> 1    1     a 0.3333333 0.06124368 0.2132979 0.4533687
#> 2    1     b 0.6666667 0.06124368 0.5466313 0.7867021
#> 3    3     a 0.4802047 0.03650080 0.4086644 0.5517450
#> 4    3     b 0.5197953 0.03650080 0.4482550 0.5913356
```

To use a different variance estimator, supply it as `vcov`. For example,
the Sadek-Limnios calculation can supply the variance for each
reliability horizon. The callback receives the full time vector. Its
results are on the asymptotic scale, so the interval divides by the
transition count when forming the estimated sampling variance. You can
also pass a covariance matrix in output-row order, as shown for
[`ci_p()`](https://thechibo.github.io/markov/reference/ci_p.md).

``` r

sadek_limnios <- function(x, time, up) {
  vapply(time, function(t) vcov_rel_sl(x, t, up), numeric(1))
}
ci_rel(model, time = 1:3, up = "a", n = n, vcov = sadek_limnios)
#>     estimate  std.error        lower      upper
#> 1 0.33333333 0.06124368  0.213297931 0.45336874
#> 2 0.11111111 0.04082912  0.031087509 0.19113471
#> 3 0.03703704 0.02041456 -0.002974764 0.07704884
ci_p(model, n = n, vcov = vcov_p(model))
#>   from to  estimate  std.error     lower     upper
#> 1    a  a 0.3333333 0.06124368 0.2132979 0.4533687
#> 2    a  b 0.6666667 0.06124368 0.5466313 0.7867021
#> 3    b  a 0.6610169 0.06123712 0.5409944 0.7810395
#> 4    b  b 0.3389831 0.06123712 0.2189605 0.4590056
```

For a constrained model, pass the same constraint matrix to
[`boot_mc()`](https://thechibo.github.io/markov/reference/boot_mc.md).
The original estimate and each bootstrap refit then satisfy the
constraints. Here, the statistic extracts two forecast probabilities
from each refit.

``` r

constraints <- rbind(a = c(a = NA, b = "p"), b = c(a = "p", b = NA))
forecast_a <- function(model) {
  p <- predict(model, newdata = "a", time = c(1L, 3L))
  setNames(p[, "a"], paste("a at step", rownames(p)))
}
set.seed(42)
boot_mc(observed, statistic = forecast_a, R = 50, constraints = constraints)$summary
#>     statistic       type  estimate boot_mean  std.error     lower     upper
#> 1 a at step 1 percentile 0.3361345 0.3438655 0.04741031 0.2455882 0.4201681
#> 2 a at step 3 percentile 0.4823996 0.4805122 0.01724063 0.4340951 0.4979649
```
