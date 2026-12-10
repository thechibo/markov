# Period of an Irreducible Chain

Period of an Irreducible Chain

## Usage

``` r
period(x)
```

## Arguments

- x:

  A valid
  [`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md)
  or
  [`StochMat()`](https://thechibo.github.io/markov/reference/StochMat.md)
  object.

## Value

A positive integer. A reducible chain raises an error.

## Details

The period is the greatest common divisor of positive return times with
nonzero probability. The implementation uses distances from a root in
the transition graph and takes the greatest common divisor of
\\d(i)+1-d(j)\\ over directed edges.

## References

Denardo, E. V. (1977). Periods of connected networks and powers of
nonnegative matrices. *Mathematics of Operations Research*, 2(1), 20–24.
[doi:10.1287/moor.2.1.20](https://doi.org/10.1287/moor.2.1.20) .

Norris, J. R. (1997). *Markov Chains*. Cambridge University Press,
Section 1.8.
[doi:10.1017/CBO9780511810633](https://doi.org/10.1017/CBO9780511810633)
.

## See also

[`mix_time()`](https://thechibo.github.io/markov/reference/mix_time.md)

## Examples

``` r
P <- StochMat(matrix(c(0, 1, 1, 0), 2))
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
period(P)
#> [1] 2
```
