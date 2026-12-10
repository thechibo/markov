# Confidence Intervals for State Occupancy Forecasts

Compute pointwise normal-approximation confidence intervals for forecast
state or history probabilities with a fixed initial distribution.

## Usage

``` r
ci_state_prob(
  x,
  time,
  n,
  level = 0.95,
  initial = NULL,
  type = c("state", "history"),
  vcov = NULL
)
```

## Arguments

- x:

  A
  [`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md)
  or
  [`StochMat()`](https://thechibo.github.io/markov/reference/StochMat.md).
  For the package variance at positive horizons, the transition matrix
  must come from an unrestricted fit of an irreducible finite-state
  chain to a long trajectory.

- time:

  A nonempty vector of nonnegative integer steps less than
  `.Machine$integer.max`. Step zero is the starting state or the last
  observation of the starting history. Step one is the next observation.

- n:

  A single finite positive integer giving the number of observed
  one-step transitions used to estimate the transition matrix.

- level:

  A single finite numeric confidence level strictly between zero and
  one. Defaults to `0.95`; missing values are not allowed.

- initial:

  A starting state or history name, or a probability vector, as in
  [`state_prob()`](https://thechibo.github.io/markov/reference/state_prob.md).
  The default uses the initial distribution stored in a
  [`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md)
  or the uniform distribution for a
  [`StochMat()`](https://thechibo.github.io/markov/reference/StochMat.md).
  The calculation treats this distribution as fixed.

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
  scale. For a finite-sample covariance estimate, multiply by `n` before
  supplying it. The default `NULL` uses the package variance.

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
[`ci_pk()`](https://thechibo.github.io/markov/reference/ci_pk.md)

## Examples

``` r
P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE))
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
ci_state_prob(P, time = 0:3, n = 1000, level = 0.9, initial = "1")
#>   time state estimate  std.error     lower     upper
#> 1    0     1     1.00 0.00000000 1.0000000 1.0000000
#> 2    0     2     0.00 0.00000000 0.0000000 0.0000000
#> 3    1     1     0.80 0.01632993 0.7731397 0.8268603
#> 4    1     2     0.20 0.01632993 0.1731397 0.2268603
#> 5    2     1     0.70 0.02171789 0.6642773 0.7357227
#> 6    2     2     0.30 0.02171789 0.2642773 0.3357227
#> 7    3     1     0.65 0.02387467 0.6107297 0.6892703
#> 8    3     2     0.35 0.02387467 0.3107297 0.3892703

path <- rep(c("a", "a", "b", "b", "a", "b"), 4L)
higher_order <- fit(path, order = 2L)
ci_state_prob(higher_order, time = 1:2, n = length(path) - 2L,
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
forecast <- ci_state_prob(P, time = 1:5, n = 500, initial = "1")
max_se <- tapply(forecast$std.error, forecast$time, max)
keep <- names(max_se)[max_se <= 0.025]
forecast[forecast$time %in% keep, ]
#>   time state estimate  std.error     lower     upper
#> 1    1     1      0.8 0.02309401 0.7547366 0.8452634
#> 2    1     2      0.2 0.02309401 0.1547366 0.2452634
```
