# Plot a Markov Chain Transition Graph

Plot a Markov Chain Transition Graph

## Usage

``` r
# S3 method for class 'MarkovChain'
plot(x, min_prob = 0, labels = TRUE, main = NULL, ..., xlab = "", ylab = "")

# S3 method for class 'StochMat'
plot(x, min_prob = 0, labels = TRUE, main = NULL, ..., xlab = "", ylab = "")
```

## Arguments

- x:

  A valid
  [`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md)
  or
  [`StochMat()`](https://thechibo.github.io/markov/reference/StochMat.md)
  object.

- min_prob:

  A single finite probability between zero and one, inclusive. Include
  only positive transitions with probability at least this value.

- labels:

  A single logical value indicating whether to label arrows with
  transition probabilities.

- main:

  Optional plot title. Defaults to no title.

- ...:

  Additional arguments to
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `cex.main` or `xlim`.

- xlab, ylab:

  Axis labels.

## Value

Invisibly returns the plotted transition data frame.

## Details

All states are shown in a circular layout. Arrows represent the selected
transitions, including self-transitions. Arrow width increases with
transition probability. State names appear beside the circles, and
probability labels are offset from the arrows.

## References

Norris, J. R. (1997). *Markov Chains*. Cambridge University Press,
Section 1.2 (directed graph of positive transitions).
[doi:10.1017/CBO9780511810633](https://doi.org/10.1017/CBO9780511810633)
.

## See also

[`trans_edges()`](https://thechibo.github.io/markov/reference/trans_edges.md),
[`plot_fit()`](https://thechibo.github.io/markov/reference/plot_fit.md)

## Examples

``` r
P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE))
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
plot(P, main = "Transition Graph")
```
