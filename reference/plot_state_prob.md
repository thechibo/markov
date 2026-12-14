# Plot State Occupancy Probabilities

Plot State Occupancy Probabilities

## Usage

``` r
plot_state_prob(
  x,
  time,
  initial = NULL,
  states = NULL,
  interval = FALSE,
  level = 0.95,
  ...,
  main = NULL,
  xlab = "Step",
  ylab = "Probability"
)
```

## Arguments

- x:

  A
  [`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md)
  or
  [`StochMat()`](https://thechibo.github.io/markov/reference/StochMat.md).
  Confidence intervals require a fitted chain returned by
  [`fit()`](https://thechibo.github.io/markov/reference/fit.md) and use
  the assumptions of
  [`ci_state_prob()`](https://thechibo.github.io/markov/reference/ci_state_prob.md).

- time:

  A nonempty vector of nonnegative integer steps less than
  `.Machine$integer.max`. Step zero is the starting state or the last
  observation of the starting history. Step one is the next observation.

- initial:

  A single state name for a first-order chain, a single history name for
  a higher-order chain, or a numeric probability vector over all states
  or histories, respectively. State and history names are
  case-sensitive. Named probabilities are matched to labels, and unnamed
  probabilities follow transition matrix order. The default uses the
  initial distribution of a `MarkovChain` or uniform probabilities over
  the rows of a `StochMat`.

- states:

  A character vector of distinct original state names in display order.
  The default displays all original states.

- interval:

  A single logical value indicating whether to draw pointwise confidence
  intervals.

- level:

  Confidence level strictly between zero and one, used when
  `interval = TRUE`.

- ...:

  Additional arguments to
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `cex.main` or `xlim`.

- main:

  Optional plot title. Defaults to no title.

- xlab, ylab:

  Axis labels.

## Value

Invisibly returns a data frame with `time`, `state`, and `estimate` in
time and requested state order. When requested, `std.error`, `lower`,
and `upper` give the pointwise normal-approximation intervals. The
returned limits retain their original values even if clipped by the
axes.

## Details

Horizons are sorted and duplicates are removed for display. In a
higher-order chain, the starting distribution is over histories and the
plotted curves are over original states.

## See also

[`state_prob()`](https://thechibo.github.io/markov/reference/state_prob.md),
[`ci_state_prob()`](https://thechibo.github.io/markov/reference/ci_state_prob.md),
[`plot_fit()`](https://thechibo.github.io/markov/reference/plot_fit.md)

## Examples

``` r
P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE))
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
plot_state_prob(P, time = 0:10, initial = "1", main = "State Occupancy")
```
