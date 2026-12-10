# Test State Accessibility

Test State Accessibility

## Usage

``` r
is_accessible(x, from, to)
```

## Arguments

- x:

  A valid
  [`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md)
  or
  [`StochMat()`](https://thechibo.github.io/markov/reference/StochMat.md)
  object.

- from:

  A nonempty character vector of distinct starting state names.

- to:

  A nonempty character vector of distinct destination state names.

## Value

A logical value for one pair, or a logical matrix with origins in rows
and destinations in columns.

## Details

A state is accessible if it can be reached with positive probability in
some number of steps. Zero steps allow each state to reach itself.

## References

Norris, J. R. (1997). *Markov Chains*. Cambridge University Press,
Theorem 1.2.1 (accessibility and directed paths).
[doi:10.1017/CBO9780511810633](https://doi.org/10.1017/CBO9780511810633)
.

## Examples

``` r
P <- StochMat(matrix(c(0.5, 0.5, 0, 1), 2, byrow = TRUE))
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
is_accessible(P, "1", "2")
#> [1] TRUE
```
