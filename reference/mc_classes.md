# Communicating Classes

Partitions the states of a Markov chain into communicating classes.

## Usage

``` r
mc_classes(x, ...)

# S3 method for class 'MarkovChain'
mc_classes(x, ...)

# S3 method for class 'StochMat'
mc_classes(x, ...)
```

## Arguments

- x:

  A valid `MarkovChain` or `StochMat` object.

- ...:

  Additional arguments passed to methods. Currently unused.

## Value

A list of character vectors containing the state names in each
communicating class.

## Details

The communicating classes are the strongly connected components of the
graph of positive transitions. The implementation uses an iterative form
of Tarjan's algorithm on the transposed graph and checks closure in the
original transition direction.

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
P <- StochMat(matrix(c(0.5, 0.5, 0,
                       0.5, 0.5, 0,
                         0,   0, 1),
                     nrow = 3, byrow = TRUE))
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
mc_classes(P)
#> [[1]]
#> [1] "1" "2"
#> 
#> [[2]]
#> [1] "3"
#> 
```
