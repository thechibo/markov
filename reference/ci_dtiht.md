# Asymptotic Confidence Intervals for Discrete-Time Intensity

Compute two-sided, pointwise normal-approximation confidence intervals
using [`dtiht()`](https://thechibo.github.io/markov/reference/dtiht.md)
and
[`vcov_dtiht()`](https://thechibo.github.io/markov/reference/vcov_dtiht.md).

## Usage

``` r
ci_dtiht(x, time, up, n, level = 0.95, vcov = NULL)
```

## Arguments

- x:

  An object of class `MarkovChain`.

- time:

  A nonempty positive integer vector of discrete time points, each less
  than `.Machine$integer.max`. Missing and infinite values are not
  allowed.

- up:

  Integer-valued numeric vector of state positions or character vector
  of state names giving the operational states. Missing values are not
  allowed. Duplicates are ignored; empty and full state sets are valid.
  States are used in their order in `x`. In a higher-order chain,
  positions and names refer to histories.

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

The asymptotic normality result is Proposition 12 of Gavrilopoulos,
Trevezas, and Votsi (2026). The domain restrictions of
[`vcov_dtiht()`](https://thechibo.github.io/markov/reference/vcov_dtiht.md)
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

[`dtiht()`](https://thechibo.github.io/markov/reference/dtiht.md),
[`vcov_dtiht()`](https://thechibo.github.io/markov/reference/vcov_dtiht.md),
[`ci_rel()`](https://thechibo.github.io/markov/reference/ci_rel.md)

## Examples

``` r
P <- matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE)
x <- MarkovChain(c(0.4, 0.6), P)
#> State names were missing from the vector. Assigned sequential names starting at 1.
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
ci_dtiht(x, time = 1:3, up = 1L, n = 1000)
#>   estimate   std.error      lower      upper
#> 1     0.08 0.006531973 0.06719757 0.09280243
#> 2     0.10 0.007389181 0.08551747 0.11448253
#> 3     0.11 0.007633261 0.09503908 0.12496092
```
