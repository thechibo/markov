# Confidence Intervals for Stationary Probabilities

Compute two-sided, pointwise normal-approximation confidence intervals
for the stationary probabilities of a fitted finite-state Markov chain.

## Usage

``` r
ci_stat(x, n, level = 0.95)
```

## Arguments

- x:

  A
  [`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md)
  or
  [`StochMat()`](https://thechibo.github.io/markov/reference/StochMat.md)
  containing the unrestricted transition matrix estimate from a long
  trajectory. The chain must be irreducible.

- n:

  A single finite positive integer giving the number of observed
  one-step transitions used to estimate the transition matrix.

- level:

  A single finite numeric confidence level strictly between zero and
  one. Defaults to `0.95`; missing values are not allowed.

## Value

A data frame with `state`, `estimate`, `std.error`, `lower`, and
`upper`. Rows follow the state or history order of
[`stat()`](https://thechibo.github.io/markov/reference/stat.md).

## Details

The estimates come from
[`stat()`](https://thechibo.github.io/markov/reference/stat.md).
Standard errors use the diagonal of
[`vcov_stat()`](https://thechibo.github.io/markov/reference/vcov_stat.md)
divided by the number of observed transitions. For a higher-order chain,
the probabilities and intervals refer to its histories.

## Pointwise coverage

The confidence level applies to each entry separately. Bounds may extend
outside \\\[0,1\]\\. A zero estimated variance gives a collapsed
interval. Nominal asymptotic coverage requires a positive limiting
variance.

## References

Gavrilopoulos, G., Trevezas, S., and Votsi, I. (2026). *Matrix
asymptotic calculus for plug-in maximum likelihood estimators in finite
Markov chains*. arXiv preprint arXiv:2607.17161.
<https://arxiv.org/abs/2607.17161>. See Proposition 7 for the stationary
differential and covariance.

## See also

[`stat()`](https://thechibo.github.io/markov/reference/stat.md),
[`vcov_stat()`](https://thechibo.github.io/markov/reference/vcov_stat.md),
[`ci_state_prob()`](https://thechibo.github.io/markov/reference/ci_state_prob.md),
[`boot_mc()`](https://thechibo.github.io/markov/reference/boot_mc.md)

## Examples

``` r
P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE))
ci_stat(P, n = 1000)
#>   state estimate  std.error     lower     upper
#> 1     1      0.6 0.02683282 0.5474086 0.6525914
#> 2     2      0.4 0.02683282 0.3474086 0.4525914
```
