# Solve a Markov Chain Exit System by Gaussian Elimination

Solve \\(I-Q)X=B\\ for a transient state block \\Q\\, or compute its
fundamental matrix \\(I-Q)^{-1}\\.

## Usage

``` r
solve_exit(x, states, rhs = NULL)
```

## Arguments

- x:

  A
  [`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md)
  or
  [`StochMat()`](https://thechibo.github.io/markov/reference/StochMat.md)
  containing the full transition matrix. For a higher-order chain,
  select history labels in `states`.

- states:

  A nonempty character vector of distinct state or history names. Every
  selected state must be able to reach the complement.

- rhs:

  A numeric vector of length `length(states)` or a numeric matrix with
  that many rows and at least one column. Entries must be finite and
  nonnegative and are matched by position in `states`. The default,
  `NULL`, uses the identity matrix.

## Value

A named numeric vector for a vector `rhs`, or a numeric matrix for a
matrix or `NULL` `rhs`. Solution rows follow `states`. A matrix result
keeps the right-hand-side column names. With `rhs = NULL`, both
dimensions of the fundamental matrix are named by `states`.

## Details

Here \\Q\\ is the block of the transition matrix indexed by `states`. An
all-ones right-hand side gives the expected number of steps to exit the
block from each selected starting state.

The solver first tries
[`base::solve()`](https://rdrr.io/r/base/solve.html) with row scaling.
If that fails or gives a negative or nonfinite result, it uses the
GTH-like Gaussian elimination of Alfa, Xue, and Ye (2002, Section 3.1,
Algorithm 1), specialized to \\I-Q\\. It uses the explicit exit
probabilities as row sums and the internal transitions as negated
off-diagonal entries. The implementation chooses the largest current
diagonal as the pivot and updates all right-hand sides during
elimination. This preserves rare exits that could be lost when
subtracting nearly equal numbers. At extreme scales, exit probabilities
can still underflow and the solution can exceed the range of double
precision.

## References

Alfa, A. S., Xue, J., and Ye, Q. (2002). Accurate computation of the
smallest eigenvalue of a diagonally dominant M-matrix. *Mathematics of
Computation*, 71(237), 217–236.
[doi:10.1090/S0025-5718-01-01325-4](https://doi.org/10.1090/S0025-5718-01-01325-4)
.

## See also

[`abs_mean()`](https://thechibo.github.io/markov/reference/absorption.md),
[`hit_mean()`](https://thechibo.github.io/markov/reference/hitting.md),
[`mttf()`](https://thechibo.github.io/markov/reference/mttf.md)

## Examples

``` r
P <- StochMat(matrix(c(0.5, 0.5, 0, 1), 2, byrow = TRUE))
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
solve_exit(P, "1")
#>   1
#> 1 2
solve_exit(P, "1", rhs = 1)
#> 1 
#> 2 
```
