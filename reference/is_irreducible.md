# Test Whether a Markov Chain is Irreducible

Determines whether all states of a finite Markov chain communicate.

## Usage

``` r
is_irreducible(x, ...)

# S3 method for class 'MarkovChain'
is_irreducible(x, ...)

# S3 method for class 'StochMat'
is_irreducible(x, ...)

# Default S3 method
is_irreducible(x, ...)
```

## Arguments

- x:

  A valid `MarkovChain` or `StochMat` object.

- ...:

  Additional arguments passed to methods. Currently unused.

## Value

A single logical value: `TRUE` if the chain is irreducible and `FALSE`
otherwise.

## References

Tarjan, R. (1972). Depth-first search and linear graph algorithms. *SIAM
Journal on Computing*, 1(2), 146–160.
[doi:10.1137/0201010](https://doi.org/10.1137/0201010) .

Norris, J. R. (1997). *Markov Chains*. Cambridge University Press,
Sections 1.2 and 1.5 (class structure and recurrence).
[doi:10.1017/CBO9780511810633](https://doi.org/10.1017/CBO9780511810633)
.

## Examples

``` r
is_irreducible(StochMat(rbind(c(0.8, 0.2), c(0.3, 0.7))))
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
#> [1] TRUE
is_irreducible(StochMat(rbind(c(0.8, 0.2), c(0, 1))))
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
#> [1] FALSE
```
