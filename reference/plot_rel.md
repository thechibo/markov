# Plot Reliability and Availability

Plot Reliability and Availability

## Usage

``` r
plot_rel(
  x,
  time,
  up,
  which = "rel",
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
  [`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md).
  Confidence intervals require a fitted chain returned by
  [`fit()`](https://thechibo.github.io/markov/reference/fit.md) and use
  the assumptions of
  [`ci_rel()`](https://thechibo.github.io/markov/reference/ci_rel.md)
  and
  [`ci_avail()`](https://thechibo.github.io/markov/reference/ci_avail.md).

- time:

  A nonempty nonnegative integer vector of discrete time points. Values
  must be less than `.Machine$integer.max`; missing and infinite values
  are not allowed.

- up:

  Integer-valued numeric vector of state positions or character vector
  of state names giving the operational states. Missing values are not
  allowed. Duplicates are ignored; empty and full state sets are valid.
  States are used in their order in `x`. In a higher-order chain,
  positions and names refer to histories.

- which:

  A nonempty character vector containing `"rel"`, `"avail"`, or both, in
  display order. Defaults to reliability.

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

Invisibly returns a data frame with `time`, `curve` (the value from
`which`), and `estimate`. When requested, `std.error`, `lower`, and
`upper` give the pointwise normal-approximation intervals. The returned
limits retain their original values even if clipped by the axes.

## Details

Reliability is the probability of remaining operational through each
step. Availability is the probability of being operational at that step.
Horizons are sorted and duplicates are removed for display.

## See also

[`rel()`](https://thechibo.github.io/markov/reference/rel.md),
[`avail()`](https://thechibo.github.io/markov/reference/avail.md),
[`plot_state_prob()`](https://thechibo.github.io/markov/reference/plot_state_prob.md),
[`plot_hit()`](https://thechibo.github.io/markov/reference/plot_hit.md)

## Examples

``` r
P <- matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE)
x <- MarkovChain(c(1, 0), P)
#> State names were missing from the vector. Assigned sequential names starting at 1.
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
plot_rel(x, time = 0:10, up = 1L, which = c("rel", "avail"),
         main = "Reliability and Availability")
```
