# Plot Cumulative First-Passage Probabilities

Plot Cumulative First-Passage Probabilities

## Usage

``` r
plot_hit(
  x,
  time,
  to,
  from = NULL,
  ...,
  main = NULL,
  xlab = "Step",
  ylab = "Probability"
)
```

## Arguments

- x:

  A valid
  [`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md)
  or
  [`StochMat()`](https://thechibo.github.io/markov/reference/StochMat.md)
  object.

- time:

  A nonempty vector of nonnegative integer steps less than
  `.Machine$integer.max`. Horizons are sorted and duplicates are
  removed.

- to:

  A nonempty character vector of distinct target state names.

- from:

  A nonempty character vector of distinct starting state names, or NULL
  to include all states.

- ...:

  Additional arguments to
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `cex.main` or `xlim`.

- main:

  Optional plot title. Defaults to no title.

- xlab, ylab:

  Axis labels.

## Value

Invisibly returns a data frame with `time`, `from`, and `estimate` (the
probability of first passage by that step), in time and starting state
order.

## Details

A first passage occurs at the first positive step in the target set, as
in [`hit_at()`](https://thechibo.github.io/markov/reference/hitting.md).
For an origin in the target, this counts the first return or transition
into the target set. All curves are zero at step zero. For higher-order
chains, origins and targets are matrix histories. With gaps in `time`,
the plot shows cumulative probabilities only at the requested horizons.

## See also

[`hit_at()`](https://thechibo.github.io/markov/reference/hitting.md),
[`hit_prob()`](https://thechibo.github.io/markov/reference/hitting.md),
[`plot_state_prob()`](https://thechibo.github.io/markov/reference/plot_state_prob.md)

## Examples

``` r
P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE))
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
plot_hit(P, time = 0:10, to = "2", from = "1", main = "First Passage to State 2")
```
