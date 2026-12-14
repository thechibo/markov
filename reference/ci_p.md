# Confidence Intervals for Transition Probabilities

Compute a two-sided, pointwise normal-approximation confidence interval
for each entry of the fitted transition matrix raised to the power `k`.

## Usage

``` r
ci_p(x, k = 1L, level = 0.95, vcov = NULL)
```

## Arguments

- x:

  A fitted chain returned by
  [`fit()`](https://thechibo.github.io/markov/reference/fit.md). The
  package covariance requires an irreducible chain.

- k:

  A single positive integer giving the number of transition steps.
  Defaults to `1L`.

- level:

  A single finite numeric confidence level strictly between zero and
  one. Defaults to `0.95`; missing values are not allowed.

- vcov:

  Optional variance override. Supply one finite nonnegative variance per
  transition, a finite symmetric covariance matrix, or a function
  returning either form. Entries follow the order of the output rows.
  The calculation uses only the diagonal of a matrix. Supply the
  variances on the \\\sqrt{n}\\ asymptotic scale. To use a finite-sample
  covariance estimate, multiply it by
  [`stats::nobs()`](https://rdrr.io/r/stats/nobs.html) of the fitted
  chain. The default `NULL` uses the package variances.

## Value

A data frame with one row per transition, ordered by origin state and
then by destination state in matrix order. Character columns `from` and
`to` identify the states. Numeric columns `estimate`, `std.error`,
`lower`, and `upper` give the plug-in probability, its estimated
standard error, and its confidence limits.

## Details

The default intervals use the diagonal of the row-wise asymptotic
covariance matrix from
[`vcov_p()`](https://thechibo.github.io/markov/reference/vcov_p.md).
Theorem 1, Equation (2), of Gavrilopoulos, Trevezas, and Votsi (2026)
gives the one-step variances, and Proposition 4, Equation (26), gives
the transition-power covariance. The standard errors divide the square
roots of the variances by \\\sqrt{n}\\ before applying the normal
quantile in Remark 3. The count \\n\\ is
[`stats::nobs()`](https://rdrr.io/r/stats/nobs.html) of the fitted
chain. With incomplete data it counts observed endpoint pairs. The
default covariance requires a complete, unrestricted fit and uses the
long-path asymptotic approximation. Use a covariance appropriate to the
sampling design or estimator when these assumptions do not apply.

## Custom covariance

A function is called as `vcov(x)` when `k` is omitted and as
`vcov(x, k)` when `k` is supplied. Supply variances or covariance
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
<https://arxiv.org/abs/2607.17161v2>.

## See also

[`vcov_p()`](https://thechibo.github.io/markov/reference/vcov_p.md),
[`Ppower()`](https://thechibo.github.io/markov/reference/Ppower.md)

## Examples

``` r
model <- fit(rep(c("a", "a", "b", "b", "a"), 50L))
ci_p(model)
#>   from to  estimate  std.error     lower     upper
#> 1    a  a 0.6644295 0.03868327 0.5886117 0.7402473
#> 2    a  b 0.3355705 0.03868327 0.2597527 0.4113883
#> 3    b  a 0.5000000 0.05000000 0.4020018 0.5979982
#> 4    b  b 0.5000000 0.05000000 0.4020018 0.5979982
ci_p(model, k = 3L)
#>   from to  estimate  std.error     lower     upper
#> 1    a  a 0.6001790 0.03645364 0.5287312 0.6716268
#> 2    a  b 0.3998210 0.03645364 0.3283732 0.4712688
#> 3    b  a 0.5957333 0.03681072 0.5235856 0.6678810
#> 4    b  b 0.4042667 0.03681072 0.3321190 0.4764144
ci_p(model, vcov = vcov_p(model))
#>   from to  estimate  std.error     lower     upper
#> 1    a  a 0.6644295 0.03868327 0.5886117 0.7402473
#> 2    a  b 0.3355705 0.03868327 0.2597527 0.4113883
#> 3    b  a 0.5000000 0.05000000 0.4020018 0.5979982
#> 4    b  b 0.5000000 0.05000000 0.4020018 0.5979982
```
