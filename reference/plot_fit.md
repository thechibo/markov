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
  ...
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

## Value

Invisibly returns a list with `time` (step numbers), `observed` and
`fitted` (time-by-original-state matrices with columns in
[`get_state_names()`](https://thechibo.github.io/markov/reference/state_names.md)
order), and `n` (path counts per step).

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

## See also

[`fit()`](https://thechibo.github.io/markov/reference/fit.md),
[`state_prob()`](https://thechibo.github.io/markov/reference/state_prob.md)

## Examples

``` r
paths <- list(c("a", "b", "a"), c("b", "b"))
plot_fit(fit(paths), paths)


paths <- list(rep(c("a", "a", "b", "b"), 3),
              rep(c("b", "b", "a", "a"), 2))
plot_fit(fit(paths, order = 2), paths)
```
