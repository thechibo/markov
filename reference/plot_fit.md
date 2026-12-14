# Plot Observed and Fitted State Occupancy

Plot Observed and Fitted State Occupancy

## Usage

``` r
plot_fit(
  x,
  paths,
  main = NULL,
  xlab = "Step",
  ylab = "State probability",
  ...,
  level = 0.95,
  vcov = NULL,
  interval = FALSE
)
```

## Arguments

- x:

  A valid
  [`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md)
  or
  [`StochMat()`](https://thechibo.github.io/markov/reference/StochMat.md)
  object.

- paths:

  Observed paths in the formats accepted by
  [`fit()`](https://thechibo.github.io/markov/reference/fit.md). Each
  path must have at least as many observations as the model order, and
  its starting state or history must be present in the model. The
  default for a
  [FittedMarkovChain](https://thechibo.github.io/markov/reference/is.FittedMarkovChain.md)
  is its retained training data.

- main:

  Optional plot title. Defaults to no title.

- xlab, ylab:

  Axis labels.

- ...:

  Additional arguments to
  [`graphics::matplot()`](https://rdrr.io/r/graphics/matplot.html), such
  as `ylim`.

- level:

  Confidence level strictly between zero and one. Defaults to `0.95`.

- vcov:

  Optional variance override. Supply one finite nonnegative variance per
  transition, a finite symmetric covariance matrix, or a function
  returning either form. Entries follow the order of the output rows.
  The calculation uses only the diagonal of a matrix. Supply the
  variances on the \\\sqrt{n}\\ asymptotic scale. To use a finite-sample
  covariance estimate, multiply it by
  [`stats::nobs()`](https://rdrr.io/r/stats/nobs.html) of the fitted
  chain. The default `NULL` uses the package variances.

- interval:

  A single logical value. Set to `TRUE` to draw confidence intervals for
  the fitted probabilities using the training count from a fitted chain.

## Value

Invisibly returns a list with `time` (step numbers), `observed` and
`fitted` (time-by-original-state matrices with columns in
[`get_state_names()`](https://thechibo.github.io/markov/reference/state_names.md)
order), and `n` (path counts per step). When requested, `interval`
contains `std.error`, `lower`, and `upper` matrices in the same layout
as `fitted`.

## Details

At each step, compare the observed proportions with fitted probabilities
averaged over paths still observed at that step. Each fitted probability
is conditional on the first \\k\\ observations of its path, where \\k\\
is the order of the model. Time zero is the \\k\\th observation, and
time one is the next observation. For a higher-order chain, fitted
probabilities for an original state sum the probabilities of histories
ending in that state, as in
[`state_prob()`](https://thechibo.github.io/markov/reference/state_prob.md).
The comparison uses a common transition matrix. A `StochMat` with
higher-order metadata uses the same rules.

When requested, additional confidence intervals for fitted probabilities
use the normal approximation in
[`ci_state_prob()`](https://thechibo.github.io/markov/reference/ci_state_prob.md).
At each step, the empirical distribution of starting states or histories
among paths still observed is treated as fixed. The calculation
propagates uncertainty in the shared transition matrix, including
covariance between forecasts for different starts. For positive
horizons, the package variance requires an unrestricted fit to a long
trajectory from an irreducible chain. The intervals are pointwise and
can extend outside the probability range.

## Custom covariance

When confidence intervals are requested, use the variance scale in
[`ci_state_prob()`](https://thechibo.github.io/markov/reference/ci_state_prob.md).
A function is called as `vcov(x, paths, time)` with the original input
paths and the plotted time steps. Supply variances or covariance entries
in time order, then state order within each step.

## See also

[`fit()`](https://thechibo.github.io/markov/reference/fit.md),
[`state_prob()`](https://thechibo.github.io/markov/reference/state_prob.md),
[`ci_state_prob()`](https://thechibo.github.io/markov/reference/ci_state_prob.md),
[`plot_predict()`](https://thechibo.github.io/markov/reference/plot_predict.md)

## Examples

``` r
paths <- list(c("a", "b", "a"), c("b", "b"))
plot_fit(fit(paths), main = "Observed and Fitted Occupancy")


training <- rep(c("a", "a", "b", "b", "a", "b"), 50)
plot_fit(fit(training), paths, interval = TRUE)


paths <- list(rep(c("a", "a", "b", "b"), 3),
              rep(c("b", "b", "a", "a"), 2))
plot_fit(fit(paths, order = 2), paths)
```
