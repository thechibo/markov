# Confidence Intervals for State Occupancy Forecasts

Compute pointwise normal-approximation confidence intervals for forecast
state or history probabilities with a fixed initial distribution.

## Usage

``` r
ci_state_prob(
  x,
  time,
  level = 0.95,
  initial = NULL,
  type = c("state", "history"),
  vcov = NULL
)
```

## Arguments

- x:

  A fitted chain returned by
  [`fit()`](https://thechibo.github.io/markov/reference/fit.md). For the
  package variance at positive horizons, the transition matrix must come
  from an unrestricted fit of an irreducible finite-state chain to a
  long trajectory.

- time:

  A nonempty vector of nonnegative integer steps less than
  `.Machine$integer.max`. Step zero is the starting state or the last
  observation of the starting history. Step one is the next observation.

- level:

  A single finite numeric confidence level strictly between zero and
  one. Defaults to `0.95`; missing values are not allowed.

- initial:

  A starting state or history name, or a probability vector, as in
  [`state_prob()`](https://thechibo.github.io/markov/reference/state_prob.md).
  The default uses the fitted chain's initial distribution. The
  calculation treats this distribution as fixed.

- type:

  Output columns. Use `"state"` (default) for original states or
  `"history"` for transition matrix histories. The two outputs coincide
  for first-order chains.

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

A data frame with `time`, `state`, `estimate`, `std.error`, `lower`, and
`upper`. Horizons follow the input order, including duplicates, and keep
the integer or double type of `time`. States or histories follow the
column order of
[`state_prob()`](https://thechibo.github.io/markov/reference/state_prob.md).

## Details

For a fixed initial row vector \\a\\ and a destination indicator vector
\\w\\, the estimated probability at horizon \\t\\ is \\a\widehat P^t
w\\. The variance follows from the differential of the matrix power and
the one-step covariance in
[`vcov_p()`](https://thechibo.github.io/markov/reference/vcov_p.md).
This is the scalar Markov-curve construction of Gavrilopoulos, Trevezas,
and Votsi (2026, Proposition 5). For higher-order forecasts on original
states, the indicator includes every history ending in that state, so
the calculation incorporates covariance between their probabilities.

The implementation differentiates the products used in repeated squaring
and contracts the resulting gradient with the row-wise covariance
blocks. At horizon zero the package variance is zero. The standard
errors describe uncertainty in the estimated probabilities from
estimating the transition matrix. They depend on the starting state or
distribution, the transition matrix, and the number of observed
transitions. They can widen over the first few steps and need not
increase monotonically. If the chain is also aperiodic, forecast
probabilities and their standard errors approach the corresponding
stationary quantities.

## Custom covariance

A function is called as `vcov(x, time, initial, type)`, with a named
starting probability vector and all requested horizons in their original
order. Supply variances or covariance entries in horizon order, then in
state or history order within each horizon.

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

[`state_prob()`](https://thechibo.github.io/markov/reference/state_prob.md),
[`predict.MarkovChain()`](https://thechibo.github.io/markov/reference/predict.MarkovChain.md),
[`ci_stat()`](https://thechibo.github.io/markov/reference/ci_stat.md),
[`ci_p()`](https://thechibo.github.io/markov/reference/ci_p.md)

## Examples

``` r
model <- fit(rep(c("a", "a", "b", "b", "a"), 50L))
ci_state_prob(model, time = 0:3, level = 0.9, initial = "a")
#>   time state  estimate  std.error     lower     upper
#> 1    0     a 1.0000000 0.00000000 1.0000000 1.0000000
#> 2    0     b 0.0000000 0.00000000 0.0000000 0.0000000
#> 3    1     a 0.6644295 0.03868327 0.6008012 0.7280578
#> 4    1     b 0.3355705 0.03868327 0.2719422 0.3991988
#> 5    2     a 0.6092518 0.03618775 0.5497283 0.6687754
#> 6    2     b 0.3907482 0.03618775 0.3312246 0.4502717
#> 7    3     a 0.6001790 0.03645364 0.5402181 0.6601399
#> 8    3     b 0.3998210 0.03645364 0.3398601 0.4597819

path <- rep(c("a", "a", "b", "b", "a", "b"), 4L)
higher_order <- fit(path, order = 2L)
ci_state_prob(higher_order, time = 1:2,
              type = "history")
#>   time state  estimate std.error      lower     upper
#> 1    1   a-a 0.0000000 0.0000000 0.00000000 0.0000000
#> 2    1   a-b 1.0000000 0.0000000 1.00000000 1.0000000
#> 3    1   b-b 0.0000000 0.0000000 0.00000000 0.0000000
#> 4    1   b-a 0.0000000 0.0000000 0.00000000 0.0000000
#> 5    2   a-a 0.0000000 0.0000000 0.00000000 0.0000000
#> 6    2   a-b 0.0000000 0.0000000 0.00000000 0.0000000
#> 7    2   b-b 0.5714286 0.1827435 0.21325795 0.9295992
#> 8    2   b-a 0.4285714 0.1827435 0.07040081 0.7867421

# Retain horizons where every state's standard error is at most 0.025.
forecast <- ci_state_prob(model, time = 1:5, initial = "a")
max_se <- tapply(forecast$std.error, forecast$time, max)
keep <- names(max_se)[max_se <= 0.025]
forecast[forecast$time %in% keep, ]
#> [1] time      state     estimate  std.error lower     upper    
#> <0 rows> (or 0-length row.names)
```
