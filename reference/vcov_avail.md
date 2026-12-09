# Variance of availability

Compute the pointwise asymptotic variance of the plug-in availability
estimator for an irreducible finite-state Markov chain, treating the
initial distribution as fixed.

## Usage

``` r
vcov_avail(x, time, up)
```

## Arguments

- x:

  An object of class `MarkovChain`.

- time:

  A single positive integer giving the time at which the asymptotic
  variance is evaluated.

- up:

  Integer-valued numeric vector of state positions or character vector
  of state names giving the operational states. Missing values are not
  allowed. Duplicates are ignored. Empty and full state sets are valid.
  In a higher-order chain, positions and names refer to histories.

## Value

A numeric scalar containing the variance in the \\\sqrt{m}\\ limit of
the availability estimator, where \\m\\ is the sample size. Divide by
\\m\\ to approximate the variance of the estimator itself. This is a
pointwise variance, not a joint covariance across times.

## Details

This function evaluates the diagonal entry of Equation (29) for the
requested time, using the operational-state indicator specified in
Proposition 9 of Gavrilopoulos, Trevezas, and Votsi (2026). It uses the
derivative of the matrix power computed from
[`Ppower()`](https://thechibo.github.io/markov/reference/Ppower.md).
Each row of the derivative is centered before applying its multinomial
covariance factor. The variance is zero for an empty or full operational
set.

## References

Gavrilopoulos, G., Trevezas, S., and Votsi, I. (2026). *Matrix
asymptotic calculus for plug-in maximum likelihood estimators in finite
Markov chains*. arXiv preprint arXiv:2607.17161.
<https://arxiv.org/abs/2607.17161>.

## See also

[`avail()`](https://thechibo.github.io/markov/reference/avail.md),
[`vcov_p()`](https://thechibo.github.io/markov/reference/vcov_p.md),
[`vcov_pk()`](https://thechibo.github.io/markov/reference/vcov_pk.md)

## Examples

``` r
P <- matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE)
x <- MarkovChain(c(0.4, 0.6), P)
#> State names were missing from the vector. Assigned sequential names starting at 1.
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
avail(x, time = 1:3, up = 1L)
#> [1] 0.500 0.550 0.575
vcov_avail(x, time = 3L, up = 1L)
#> [1] 0.5953125
```
