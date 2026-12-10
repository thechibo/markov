# Confidence Intervals for Stationary Probabilities

Compute two-sided, pointwise normal-approximation confidence intervals
for the stationary probabilities of a fitted finite-state Markov chain.

## Usage

``` r
ci_stat(x, n, level = 0.95, vcov = NULL)
```

## Arguments

- x:

  A
  [`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md)
  or
  [`StochMat()`](https://thechibo.github.io/markov/reference/StochMat.md)
  containing the unrestricted transition matrix estimate. The chain must
  have a unique stationary distribution. The package covariance also
  requires irreducibility.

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

A data frame with `state`, `estimate`, `std.error`, `lower`, and
`upper`. Rows follow the state or history order of
[`stat()`](https://thechibo.github.io/markov/reference/stat.md).

## Details

The estimates come from
[`stat()`](https://thechibo.github.io/markov/reference/stat.md). Default
standard errors use the diagonal of
[`vcov_stat()`](https://thechibo.github.io/markov/reference/vcov_stat.md)
divided by the number of observed transitions. For a higher-order chain,
the probabilities and intervals refer to its histories.

## Custom covariance

A function is called as `vcov(x)`. Use the state or history order of
[`stat()`](https://thechibo.github.io/markov/reference/stat.md).

## Pointwise coverage

The confidence level applies to each entry separately. Bounds may extend
outside \\\[0,1\]\\. A zero estimated variance gives a collapsed
interval. Nominal asymptotic coverage requires a positive limiting
variance.

## References

Gavrilopoulos, G., Trevezas, S., and Votsi, I. (2026). *Matrix
asymptotic calculus for plug-in maximum likelihood estimators in finite
Markov chains*. arXiv preprint arXiv:2607.17161v2.
<https://arxiv.org/abs/2607.17161v2>. See Proposition 7 for the
stationary differential and covariance.

## See also

[`stat()`](https://thechibo.github.io/markov/reference/stat.md),
[`vcov_stat()`](https://thechibo.github.io/markov/reference/vcov_stat.md),
[`ci_state_prob()`](https://thechibo.github.io/markov/reference/ci_state_prob.md),
[`boot_mc()`](https://thechibo.github.io/markov/reference/boot_mc.md)

## Examples

``` r
P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE))
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
ci_stat(P, n = 1000)
#>   state estimate  std.error     lower     upper
#> 1     1      0.6 0.02683282 0.5474086 0.6525914
#> 2     2      0.4 0.02683282 0.3474086 0.4525914
```
