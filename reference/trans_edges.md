# List Transitions in a Markov Chain

List Transitions in a Markov Chain

## Usage

``` r
trans_edges(x, min_prob = 0)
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

## Value

A data frame with character columns `from` and `to` and a numeric column
`prob`. Transitions follow origin and destination order in the matrix.

## References

Norris, J. R. (1997). *Markov Chains*. Cambridge University Press,
Section 1.2 (directed graph of positive transitions).
[doi:10.1017/CBO9780511810633](https://doi.org/10.1017/CBO9780511810633)
.

## See also

[`plot.MarkovChain()`](https://thechibo.github.io/markov/reference/plot.MarkovChain.md)

## Examples

``` r
P <- StochMat(matrix(c(0.8, 0.2, 0, 1), 2, byrow = TRUE))
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
trans_edges(P)
#>   from to prob
#> 1    1  1  0.8
#> 2    1  2  0.2
#> 3    2  2  1.0
```
