# Plot Observed and Fitted State Occupancy

Plot Observed and Fitted State Occupancy

## Usage

``` r
plot_fit(
  x,
  paths,
  main = "Observed and fitted occupancy",
  xlab = "Step",
  ylab = "State probability",
  ...,
  n = NULL,
  level = 0.95,
  vcov = NULL,
  predictive = TRUE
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
  its starting state or history must be present in the model.

- main:

  Plot title.

- xlab, ylab:

  Axis labels.

- ...:

  Additional arguments to
  [`graphics::matplot()`](https://rdrr.io/r/graphics/matplot.html), such
  as `ylim`.

- n:

  Number of transitions used to fit the transition matrix. Supply a
  single positive integer to show pointwise confidence intervals. The
  default `NULL` omits intervals.

- level:

  Coverage level strictly between zero and one for the predictive limits
  and any confidence intervals. Defaults to `0.95`.

- vcov:

  Optional variance override. Supply one finite nonnegative variance per
  output row, a finite symmetric covariance matrix in the same row and
  column order, or a function that returns either form. A single
  variance is accepted for a single result. Pointwise intervals use only
  the diagonal of a matrix. Entries are matched by position, including
  repeated horizons. Supply variances on the \\\sqrt{n}\\ asymptotic
  scale. For a finite-sample covariance estimate, multiply by `n` before
  supplying it. The default `NULL` uses the package variance.

- predictive:

  A single logical value. The default `TRUE` draws pointwise predictive
  limits for the observed proportions.

## Value

Invisibly returns a list with `time` (step numbers), `observed` and
`fitted` (time-by-original-state matrices with columns in
[`get_state_names()`](https://thechibo.github.io/markov/reference/state_names.md)
order), and `n` (path counts per step). With `predictive = TRUE`,
`predictive` contains `lower` and `upper` matrices in the same layout as
`fitted`. When requested, `interval` contains `std.error`, `lower`, and
`upper` matrices in the same layout as `fitted`.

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

The default predictive limits hold the fitted transition matrix, the
starting histories and the observed follow-up lengths fixed. For each
step and state, the predicted number of paths occupying that state is a
sum of independent Bernoulli variables with path-specific probabilities.
The limits are the lower and upper quantiles of that count divided by
the number of paths observed at that step. They are pointwise across
states and steps, and they stay in the interval \\\[0,1\]\\. A small
number of paths can give wide or discrete limits.

When `n` is supplied, additional confidence intervals for fitted
probabilities use the normal approximation in
[`ci_state_prob()`](https://thechibo.github.io/markov/reference/ci_state_prob.md).
At each step, the empirical distribution of starting states or histories
among paths still observed is treated as fixed. The calculation
propagates uncertainty in the shared transition matrix, including
covariance between forecasts for different starts. For positive
horizons, the package variance requires an unrestricted fit to a long
trajectory from an irreducible chain. The intervals are pointwise and
can extend outside the probability range.

## Custom covariance

When `n` is supplied, use the same variance scale as
[`ci_state_prob()`](https://thechibo.github.io/markov/reference/ci_state_prob.md).
A function is called as `vcov(x, paths, time)` with the original input
paths and the plotted time steps. Supply variances or covariance entries
in time order, then state order within each step.

## References

Hong, Y. (2013). On computing the distribution function for the Poisson
binomial distribution. *Computational Statistics & Data Analysis*, 59,
41–51.
[doi:10.1016/j.csda.2012.10.006](https://doi.org/10.1016/j.csda.2012.10.006)
.

## See also

[`fit()`](https://thechibo.github.io/markov/reference/fit.md),
[`state_prob()`](https://thechibo.github.io/markov/reference/state_prob.md),
[`ci_state_prob()`](https://thechibo.github.io/markov/reference/ci_state_prob.md)

## Examples

``` r
paths <- list(c("a", "b", "a"), c("b", "b"))
plot_fit(fit(paths), paths)


training <- rep(c("a", "a", "b", "b", "a", "b"), 50)
plot_fit(fit(training), paths, n = length(training) - 1L)


paths <- list(rep(c("a", "a", "b", "b"), 3),
              rep(c("b", "b", "a", "a"), 2))
plot_fit(fit(paths, order = 2), paths)
```
