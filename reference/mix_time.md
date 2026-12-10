# Total Variation Mixing Time

Total Variation Mixing Time

## Usage

``` r
mix_time(x, eps = 0.25, max_time = 10000L)
```

## Arguments

- x:

  A valid
  [`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md)
  or
  [`StochMat()`](https://thechibo.github.io/markov/reference/StochMat.md)
  object.

- eps:

  A single finite total variation threshold strictly between zero and
  one.

- max_time:

  A single positive integer search limit less than
  .Machine\$integer.max.

## Value

A positive integer, or zero for a one-state chain. A reducible or
periodic chain raises an error, as does exceeding max_time.

## Details

For a finite irreducible aperiodic chain, searches for the first
positive step at which the maximum over all starting states of the total
variation distance to stationarity is at most eps. See Levin and Peres
(2017), section 4.5. The search doubles the horizon until it brackets
the threshold, then uses binary search with cached squared powers.
Comparisons near the threshold are subject to rounding.

## References

Levin, D. A., and Peres, Y. (2017). *Markov Chains and Mixing Times*,
2nd edition, with contributions by E. L. Wilmer. American Mathematical
Society, Section 4.5.
[doi:10.1090/mbk/107](https://doi.org/10.1090/mbk/107) .

## Examples

``` r
P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE))
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
mix_time(P)
#> [1] 2
```
