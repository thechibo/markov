# Number of States

Returns the number of states in a Markov chain or stochastic matrix. For
a higher-order chain, this is the number of history states in its
transition matrix. Use
[`get_state_names()`](https://thechibo.github.io/markov/reference/state_names.md)
for the original labels.

## Usage

``` r
nstates(x)

# S3 method for class 'StochVec'
nstates(x)

# S3 method for class 'StochMat'
nstates(x)

# S3 method for class 'MarkovChain'
nstates(x)

# Default S3 method
nstates(x)
```

## Arguments

- x:

  A `StochVec`, a `StochMat`, or a `MarkovChain` object.

## Value

A positive integer giving the number of states.

## Examples

``` r
P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE))
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.

a <- StochVec(c(0.4, 0.6))
#> State names were missing from the vector. Assigned sequential names starting at 1.
x <- MarkovChain(a = a, P = P)
nstates(a)
#> [1] 2
nstates(P)
#> [1] 2
nstates(x)
#> [1] 2
```
