# Plot a Transition Probability Heatmap

Plot a Transition Probability Heatmap

## Usage

``` r
plot_p(
  x,
  k = 1L,
  labels = TRUE,
  palette = NULL,
  ...,
  main = NULL,
  xlab = "To state",
  ylab = "From state"
)
```

## Arguments

- x:

  A
  [`StochMat()`](https://thechibo.github.io/markov/reference/StochMat.md)
  or
  [`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md).

- k:

  A single nonnegative integer horizon less than `.Machine$integer.max`.
  Step zero gives the identity matrix.

- labels:

  A single logical value indicating whether to show percentages.

- palette:

  A character vector of at least two valid R colors, ordered from low to
  high probability. The default is a light-to-dark blue gradient.

- ...:

  Additional arguments to
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `cex.main` or `xlim`.

- main:

  Optional plot title. Defaults to no title.

- xlab, ylab:

  Axis labels.

## Value

Invisibly returns the numeric transition probability matrix at step `k`
with origin and destination labels.

## Details

Rows are origins and columns are destinations. For a higher-order chain,
both axes show the histories in the transition matrix. The color scale
spans zero to one at every horizon.

## See also

[`plot.MarkovChain()`](https://thechibo.github.io/markov/reference/plot.MarkovChain.md),
[`Ppower()`](https://thechibo.github.io/markov/reference/Ppower.md)

## Examples

``` r
P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE))
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
plot_p(P, k = 3, main = "Three-Step Transition Probabilities")
```
