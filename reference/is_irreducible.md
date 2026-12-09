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

## Examples

``` r
is_irreducible(StochMat(rbind(c(0.8, 0.2), c(0.3, 0.7))))
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
#> [1] TRUE
is_irreducible(StochMat(rbind(c(0.8, 0.2), c(0, 1))))
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
#> [1] FALSE
```
