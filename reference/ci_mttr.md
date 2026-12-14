# Asymptotic Confidence Intervals for Mean Time to Repair

Compute two-sided, pointwise normal-approximation confidence intervals
using [`mttr()`](https://thechibo.github.io/markov/reference/mttr.md)
and
[`var_mttr()`](https://thechibo.github.io/markov/reference/var_mttr.md).

## Usage

``` r
ci_mttr(x, down, level = 0.95, vcov = NULL)
```

## Arguments

- x:

  A fitted chain returned by
  [`fit()`](https://thechibo.github.io/markov/reference/fit.md).

- down:

  Nonempty integer-valued numeric vector of state positions, or
  character vector of state names, giving the non-operational states.
  Entries must be distinct and select a proper subset of the states.
  Input order is ignored; states are used in their order in `x`.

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
  scale. For a finite-sample covariance estimate, multiply by
  [`stats::nobs()`](https://rdrr.io/r/stats/nobs.html) of the fitted
  chain before supplying it. The default `NULL` uses the package
  variance.

## Value

A data frame with numeric columns `estimate`, `std.error`, `lower`, and
`upper`, giving the point estimate, estimated standard error, and
confidence limits. There is one row.

## Details

The asymptotic normality result is Proposition 11 of Gavrilopoulos,
Trevezas, and Votsi (2026). The domain restrictions of
[`var_mttr()`](https://thechibo.github.io/markov/reference/var_mttr.md)
apply when `vcov = NULL`.

## Custom covariance

A function is called as `vcov(x, down)`.

## Normal approximation

The interval uses the first-order normal approximation for a scalar
plug-in estimator described in Remark 3 of Gavrilopoulos, Trevezas, and
Votsi (2026). Supply a chain whose transition matrix is the plug-in
maximum likelihood estimate from the observed trajectory. The package
variance requires an irreducible chain. The initial distribution is
treated as fixed, so its estimation uncertainty is not included. The
variance function returns the variance in the \\\sqrt{n}\\ limit, giving
the interval \$\$\widehat{\theta} \mathbin{\pm}
z\_{(1+\mathrm{level})/2}\sqrt{\widehat{\sigma}^2/n}.\$\$ Bounds are not
clipped to the parameter space. Intervals at multiple times are
pointwise, not a simultaneous confidence band. Nominal asymptotic
coverage requires a positive limiting variance and the assumptions of
the linked variance function. Zero estimated variance produces a
collapsed interval; this does not establish nominal coverage at a
degenerate boundary. Nonfinite estimates or variances and negative
variances produce an error.

## References

Gavrilopoulos, G., Trevezas, S., and Votsi, I. (2026). *Matrix
asymptotic calculus for plug-in maximum likelihood estimators in finite
Markov chains*. arXiv preprint arXiv:2607.17161v2.
<https://arxiv.org/abs/2607.17161v2>.

## See also

[`mttr()`](https://thechibo.github.io/markov/reference/mttr.md),
[`var_mttr()`](https://thechibo.github.io/markov/reference/var_mttr.md),
[`ci_rel()`](https://thechibo.github.io/markov/reference/ci_rel.md)

## Examples

``` r
observed <- rep(c("a", "a", "b", "b", "a"), 50L)
x <- fit(observed, init = c(a = 0.4, b = 0.6))
ci_mttr(x, down = 1L)
#>   estimate std.error    lower    upper
#> 1    1.192 0.1374092 0.922683 1.461317
```
