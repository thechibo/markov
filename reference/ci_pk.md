# Confidence Intervals for k-Step Transition Probabilities

Compute a two-sided, pointwise normal-approximation confidence interval
for each entry of the k-step transition matrix \\P^k\\.

## Usage

``` r
ci_pk(x, k, n, level = 0.95, vcov = NULL)
```

## Arguments

- x:

  A
  [`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md)
  or
  [`StochMat()`](https://thechibo.github.io/markov/reference/StochMat.md)
  containing the transition matrix estimated from a single observed
  trajectory. The package covariance requires an irreducible chain.

- k:

  A single positive integer giving the number of steps.

- n:

  A single finite positive integer giving the number of observed
  one-step transitions used to estimate the transition matrix.

- level:

  A single finite numeric confidence level strictly between zero and
  one. Defaults to `0.95`; missing values are not allowed.

- vcov:

  Optional variance override. Supply one finite nonnegative variance per
  output row, a finite symmetric covariance matrix in the same row and
  column order, or a function that returns either form. A single
  variance is accepted for a single result. Pointwise intervals use only
  the diagonal of a matrix. Entries are matched by position, including
  repeated horizons. Supply variances on the \\\sqrt{n}\\ asymptotic
  scale. For a finite-sample covariance estimate, multiply by `n` before
  supplying it. The default `NULL` uses the package variance.

## Value

A data frame with one row per transition, ordered by origin state and
then by destination state in matrix order. Character columns `from` and
`to` identify the states. Numeric columns `estimate`, `std.error`,
`lower`, and `upper` give the plug-in probability, its estimated
standard error, and its confidence limits.

## Details

The estimates are the entries of the fitted transition matrix raised to
the kth power. The default intervals use the marginal variances of
[`vcov_pk()`](https://thechibo.github.io/markov/reference/vcov_pk.md),
based on Proposition 4, Equation (26), of Gavrilopoulos, Trevezas, and
Votsi (2026). The calculation works one transition row at a time. The
normal approximation follows Remark 3, as in
[`ci_p()`](https://thechibo.github.io/markov/reference/ci_p.md). For
`k = 1`, the two functions give the same intervals.

## Custom covariance

A function is called as `vcov(x, k)`. Supply variances or covariance
entries in origin order, then destination order within each origin.

## Pointwise coverage

The confidence level applies to each entry separately. Bounds may extend
outside \\\[0,1\]\\. A zero estimated variance gives a collapsed
interval. Nominal asymptotic coverage requires a positive limiting
variance.

## References

Gavrilopoulos, G., Trevezas, S., and Votsi, I. (2026). *Matrix
asymptotic calculus for plug-in maximum likelihood estimators in finite
Markov chains*. arXiv preprint arXiv:2607.17161v2.
<https://arxiv.org/abs/2607.17161v2>. See Proposition 4 for the matrix
differential and its Kronecker representation.

Sadek, A., and Limnios, N. (2002). *Asymptotic properties for maximum
likelihood estimators for reliability and failure rates of Markov
chains*. Communications in Statistics - Theory and Methods, 31(10),
1837–1861.
[doi:10.1081/STA-120014916](https://doi.org/10.1081/STA-120014916) . See
Theorem 4 (p. 1847) for the asymptotic covariance matrix of the k-step
transition probabilities.

## See also

[`ci_p()`](https://thechibo.github.io/markov/reference/ci_p.md),
[`vcov_pk()`](https://thechibo.github.io/markov/reference/vcov_pk.md),
[`Ppower()`](https://thechibo.github.io/markov/reference/Ppower.md)

## Examples

``` r
P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE))
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
ci_pk(P, k = 3, n = 1000)
#>   from to estimate  std.error     lower     upper
#> 1    1  1    0.650 0.02387467 0.6032065 0.6967935
#> 2    1  2    0.350 0.02387467 0.3032065 0.3967935
#> 3    2  1    0.525 0.02811250 0.4699005 0.5800995
#> 4    2  2    0.475 0.02811250 0.4199005 0.5300995
```
