# Component-wise Reference for Instantaneous Availability Covariance

Compute asymptotic covariances from the component-wise transition-power
derivatives of Sadek and Limnios (2002).

## Usage

``` r
vcov_avail_sl(x, time, up)
```

## Arguments

- x:

  An irreducible `MarkovChain`. The default covariance applies to the
  unrestricted transition estimator from a fully observed trajectory.

- time:

  A nonempty vector of integer-valued times between zero and
  `.Machine$integer.max`, inclusive. The order and duplicates are
  preserved.

- up:

  Integer-valued numeric vector of state positions or character vector
  of state names giving the operational states. Missing values are not
  allowed. Duplicates are ignored. Empty and full state sets are valid.
  In a higher-order chain, positions and names refer to histories.

## Value

A symmetric numeric matrix with one row and column per requested time,
in the supplied order, including duplicates. A single time returns a
numeric scalar variance. The result is on the \\\sqrt{n}\\ limit scale.
Divide by the number of observed transitions \\n\\ to approximate the
covariance of the estimator itself.

## Details

Theorem 4 (p. 1847) differentiates each entry of \\P^t\\. Theorem 5 (p.
1850) applies these derivatives to the weighted sum of operational
transition probabilities at a single time. This function extends that
calculation across times by contracting the two component-wise
derivatives with the same one-step transition covariance. The initial
and operational weights are summed before forming the covariance,
avoiding a separate covariance matrix for all entries of each transition
power.

## References

Sadek, A., and Limnios, N. (2002). *Asymptotic properties for maximum
likelihood estimators for reliability and failure rates of Markov
chains*. Communications in Statistics - Theory and Methods, 31(10),
1837–1861.
[doi:10.1081/STA-120014916](https://doi.org/10.1081/STA-120014916) . See
Theorem 5 (p. 1850) for availability and Theorem 4 (p. 1847) for the
covariance of transition powers.

## See also

[`avail()`](https://thechibo.github.io/markov/reference/avail.md),
[`vcov_avail()`](https://thechibo.github.io/markov/reference/vcov_avail.md)

## Examples

``` r
P <- matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE)
x <- MarkovChain(c(0.4, 0.6), P)
#> State names were missing from the vector. Assigned sequential names starting at 1.
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
vcov_avail(x, time = 0:3, up = 1L)
#>      [,1]      [,2]      [,3]      [,4]
#> [1,]    0 0.0000000 0.0000000 0.0000000
#> [2,]    0 0.2316667 0.3266667 0.3637500
#> [3,]    0 0.3266667 0.4666667 0.5250000
#> [4,]    0 0.3637500 0.5250000 0.5953125
vcov_avail_sl(x, time = 0:3, up = 1L)
#>      [,1]      [,2]      [,3]      [,4]
#> [1,]    0 0.0000000 0.0000000 0.0000000
#> [2,]    0 0.2316667 0.3266667 0.3637500
#> [3,]    0 0.3266667 0.4666667 0.5250000
#> [4,]    0 0.3637500 0.5250000 0.5953125
```
