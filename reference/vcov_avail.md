# Asymptotic Covariance of Instantaneous Availability

Compute the joint asymptotic covariance of the plug-in availability
estimator for an irreducible finite-state Markov chain, treating the
initial distribution as fixed.

## Usage

``` r
vcov_avail(x, time, up)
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

Equation (29) and Proposition 9 of Gavrilopoulos, Trevezas, and Votsi
(2026) give the entry at times \\t\\ and \\s\\ as \\D_t\Sigma\_{\mathbf
p}D_s^{\mathsf T}\\, where \\D_t\\ is the row-wise derivative of \\a P^t
e_U\\. The matrix implementation contracts the power derivative with the
initial and operational vectors. For the default transition covariance,
each derivative is centered within each transition row before applying
its multinomial factor. Time zero and empty or full operational sets
have zero covariance. Repeated times are evaluated once.

## References

Gavrilopoulos, G., Trevezas, S., and Votsi, I. (2026). *Matrix
asymptotic calculus for plug-in maximum likelihood estimators in finite
Markov chains*. arXiv preprint arXiv:2607.17161v2.
<https://arxiv.org/abs/2607.17161v2>.

## See also

[`avail()`](https://thechibo.github.io/markov/reference/avail.md),
[`vcov_avail_sl()`](https://thechibo.github.io/markov/reference/vcov_avail_sl.md),
[`vcov_p()`](https://thechibo.github.io/markov/reference/vcov_p.md),
[`vcov_pk()`](https://thechibo.github.io/markov/reference/vcov_pk.md)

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
