# Test Detailed Balance

Test Detailed Balance

## Usage

``` r
is_reversible(x, tol = sqrt(.Machine$double.eps))
```

## Arguments

- x:

  A valid
  [`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md)
  or
  [`StochMat()`](https://thechibo.github.io/markov/reference/StochMat.md)
  object.

- tol:

  A single finite nonnegative absolute tolerance.

## Value

A logical value. A reducible chain raises an error.

## Details

Checks whether stationary flows satisfy \\\pi_i P\_{ij}=\pi_j P\_{ji}\\
to within tol for every pair.

## Numerical tolerance

The default `tol = sqrt(.Machine$double.eps)` is about `1.5e-8` and
applies to absolute differences in stationary flow. A rare one-way
transition can pass the check when its stationary flow is below `tol`.
If such differences matter, choose `tol` below the smallest flow
imbalance you want to detect. With `tol = 0`, even differences from
floating-point rounding can fail the check.

## References

Norris, J. R. (1997). *Markov Chains*. Cambridge University Press,
Section 1.9 (detailed balance and time reversal).
[doi:10.1017/CBO9780511810633](https://doi.org/10.1017/CBO9780511810633)
.

## Examples

``` r
P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE))
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
is_reversible(P)
#> [1] TRUE

# The one-way cycle has a stationary flow of p / 3 along each edge.
p <- 1e-18
cycle <- StochMat(rbind(c(1 - p, p, 0), c(0, 1 - p, p), c(p, 0, 1 - p)))
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
is_reversible(cycle)
#> [1] TRUE
is_reversible(cycle, tol = p / 10)
#> [1] FALSE
```
