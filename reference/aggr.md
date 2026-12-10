# Aggregate Markov Chain States

Combine a partition of the state space into a smaller Markov chain.

## Usage

``` r
aggr(x, groups, force = FALSE, tol = sqrt(.Machine$double.eps))
```

## Arguments

- x:

  A valid
  [`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md)
  or
  [`StochMat()`](https://thechibo.github.io/markov/reference/StochMat.md)
  object.

- groups:

  A named list of nonempty character vectors of state names. Group names
  must be unique and nonempty. Every state must occur once. For a
  higher-order chain, partition its histories.

- force:

  A single logical value. If TRUE, allow approximate aggregation.

- tol:

  A single finite nonnegative absolute tolerance for comparing
  transition probabilities into groups.

## Value

aggr() returns a
[`StochMat()`](https://thechibo.github.io/markov/reference/StochMat.md)
for a StochMat input or a first-order
[`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md)
with the initial probabilities summed over each group for a MarkovChain
input.

## Details

A partition is exactly lumpable when every pair of states in a group has
equal total transition probability into every destination group. aggr()
checks this condition to within tol. The reduced transition
probabilities average the within-group rows. For approximate aggregation
they are weighted by the stationary probabilities within each group.
With multiple closed classes, the stationary weights use their equally
weighted stationary distributions. Groups with zero stationary mass use
uniform weights.

## Numerical tolerance

The default `tol = sqrt(.Machine$double.eps)` is about `1.5e-8`. Groups
can pass the lumpability check even if their members differ on rare
transitions. If such differences matter, choose `tol` below the smallest
difference in group transition probabilities you want to detect. With
`tol = 0`, even differences from floating-point rounding can fail the
check.

## References

Kemeny, J. G., and Snell, J. L. (1960). *Finite Markov Chains*. D. Van
Nostrand, Princeton, NJ, Theorem 6.3.2 (exact lumpability).
<https://link.springer.com/book/9780387901923> (1976 reprint).

## Examples

``` r
P <- StochMat(matrix(c(0.2, 0.3, 0.5,
                       0.4, 0.1, 0.5,
                       0.1, 0.2, 0.7), 3, byrow = TRUE))
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
aggr(P, list(A = c("1", "2"), B = "3"))
#> Stochastic Matrix
#>   dim: 2 x 2 
#>       A   B
#>   A 0.5 0.5
#>   B 0.3 0.7

# The probabilities of moving to group B are 0 from state 1 and p from state 2.
p <- 1e-18
rare <- StochMat(rbind(c(1 - p, p, 0), c(0, 1 - p, p), c(p, 0, 1 - p)))
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
groups <- list(A = c("1", "2"), B = "3")
aggr(rare, groups)
#> Stochastic Matrix
#>   dim: 2 x 2 
#>         A     B
#>   A 1e+00 5e-19
#>   B 1e-18 1e+00
tryCatch(aggr(rare, groups, tol = p / 2), error = conditionMessage)
#> [1] "The partition is not lumpable. Use 'force = TRUE' to approximate."
```
