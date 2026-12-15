# Confidence Intervals for Stationary Probabilities

Compute two-sided, pointwise normal-approximation confidence intervals
for the stationary probabilities of a fitted finite-state Markov chain.

## Usage

``` r
ci_stat(x, level = 0.95, vcov = NULL)
```

## Arguments

- x:

  A fitted chain returned by
  [`fit()`](https://thechibo.github.io/markov/reference/fit.md). The
  chain must have a unique stationary distribution. The package
  covariance also requires irreducibility.

- level:

  A single finite numeric confidence level strictly between zero and
  one. Defaults to `0.95`; missing values are not allowed.

- vcov:

  Optional variance override. Supply one finite nonnegative variance per
  state in the order of the output rows, a finite symmetric covariance
  matrix in the same order, or a function returning either form. The
  calculation uses only the diagonal of a matrix. Supply the variances
  on the \\\sqrt{n}\\ asymptotic scale. To use a finite-sample
  covariance estimate, multiply it by
  [`stats::nobs()`](https://rdrr.io/r/stats/nobs.html) of the fitted
  chain. The default `NULL` uses the package variances.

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
model <- fit(rep(c("a", "a", "b", "b", "a"), 50L))
ci_stat(model)
#>   state  estimate  std.error     lower     upper
#> 1     a 0.5983936 0.03667408 0.5265137 0.6702734
#> 2     b 0.4016064 0.03667408 0.3297266 0.4734863
```
