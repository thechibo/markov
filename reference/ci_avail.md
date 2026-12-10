# Asymptotic Confidence Intervals for Availability

Compute two-sided, pointwise normal-approximation confidence intervals
using [`avail()`](https://thechibo.github.io/markov/reference/avail.md)
and
[`vcov_avail()`](https://thechibo.github.io/markov/reference/vcov_avail.md).

## Usage

``` r
ci_avail(x, time, up, n, level = 0.95, vcov = NULL)
```

## Arguments

- x:

  An object of class `MarkovChain`.

- time:

  A nonempty vector of integer-valued times between zero and
  `.Machine$integer.max`, inclusive. The order and duplicates are
  preserved.

- up:

  Integer-valued numeric vector of state positions or character vector
  of state names giving the operational states. Missing values are not
  allowed. Duplicates are ignored. Empty and full state sets are valid.
  In a higher-order chain, positions and names refer to histories.

- n:

  A single finite positive integer: the number of observed transitions
  used to estimate `x$P` (a trajectory of length `n + 1`). Missing
  values are not allowed.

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

A data frame with numeric columns `estimate`, `std.error`, `lower`, and
`upper`, giving the point estimate, estimated standard error, and
confidence limits. There is one row per requested time, preserving order
and duplicates.

## Details

The asymptotic normality result is Proposition 9 of Gavrilopoulos,
Trevezas, and Votsi (2026). The domain restrictions of
[`vcov_avail()`](https://thechibo.github.io/markov/reference/vcov_avail.md)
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

## See also

[`avail()`](https://thechibo.github.io/markov/reference/avail.md),
[`vcov_avail()`](https://thechibo.github.io/markov/reference/vcov_avail.md),
[`ci_rel()`](https://thechibo.github.io/markov/reference/ci_rel.md)

## Examples

``` r
P <- matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE)
x <- MarkovChain(c(0.4, 0.6), P)
#> State names were missing from the vector. Assigned sequential names starting at 1.
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
ci_avail(x, time = 1:3, up = 1L, n = 1000)
#>   estimate  std.error     lower     upper
#> 1    0.500 0.01522060 0.4701682 0.5298318
#> 2    0.550 0.02160247 0.5076599 0.5923401
#> 3    0.575 0.02439903 0.5271788 0.6228212
```
