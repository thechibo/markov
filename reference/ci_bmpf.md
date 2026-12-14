# Asymptotic Confidence Intervals for BMP Failure Rate

Compute two-sided, pointwise normal-approximation confidence intervals
using [`bmpf()`](https://thechibo.github.io/markov/reference/bmpf.md)
and
[`vcov_bmpf()`](https://thechibo.github.io/markov/reference/vcov_bmpf.md).

## Usage

``` r
ci_bmpf(x, time, up, level = 0.95, vcov = NULL)
```

## Arguments

- x:

  A fitted chain returned by
  [`fit()`](https://thechibo.github.io/markov/reference/fit.md).

- time:

  A nonempty nonnegative integer vector of discrete time points. Values
  must be less than `.Machine$integer.max`; missing and infinite values
  are not allowed.

- up:

  Integer-valued numeric vector of state positions or character vector
  of state names giving the operational states. Missing values are not
  allowed. Duplicates are ignored; empty and full state sets are valid.
  States are used in their order in `x`. In a higher-order chain,
  positions and names refer to histories.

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
confidence limits. There is one row per requested time, preserving order
and duplicates.

## Details

The asymptotic normality result is Theorem 7 of Sadek and Limnios
(2002). The domain restrictions of
[`vcov_bmpf()`](https://thechibo.github.io/markov/reference/vcov_bmpf.md)
apply when `vcov = NULL`.

## Custom covariance

A function is called as `vcov(x, time, up)` with the full time vector.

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

Sadek, A., and Limnios, N. (2002). *Asymptotic properties for maximum
likelihood estimators for reliability and failure rates of Markov
chains*. Communications in Statistics - Theory and Methods, 31(10),
1837–1861.
[doi:10.1081/STA-120014916](https://doi.org/10.1081/STA-120014916) .

## See also

[`bmpf()`](https://thechibo.github.io/markov/reference/bmpf.md),
[`vcov_bmpf()`](https://thechibo.github.io/markov/reference/vcov_bmpf.md),
[`ci_rel()`](https://thechibo.github.io/markov/reference/ci_rel.md)

## Examples

``` r
observed <- rep(c("a", "a", "b", "b", "a"), 50L)
x <- fit(observed, init = c(a = 0.4, b = 0.6))
ci_bmpf(x, time = 1:3, up = 1L)
#>    estimate  std.error     lower     upper
#> 1 0.3355705 0.03868327 0.2597527 0.4113883
#> 2 0.3355705 0.03868327 0.2597527 0.4113883
#> 3 0.3355705 0.03868327 0.2597527 0.4113883
```
