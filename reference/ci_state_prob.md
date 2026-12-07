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
  type = c("state", "history")
)
```

## Arguments

- x:

  A
  [`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md)
  or
  [`StochMat()`](https://thechibo.github.io/markov/reference/StochMat.md).
  For positive horizons, the transition matrix must come from an
  unrestricted fit of an irreducible finite-state chain to a long
  trajectory.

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

## Value

A data frame with `time`, `state`, `estimate`, `std.error`, `lower`, and
`upper`. Horizons follow the input order, including duplicates. States
or histories follow the column order of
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
blocks. At horizon zero the variance is zero.

## Pointwise coverage

The confidence level applies to each entry separately. Bounds may extend
outside \\\[0,1\]\\. A zero estimated variance gives a collapsed
interval. Nominal asymptotic coverage requires a positive limiting
variance.

## References

Gavrilopoulos, G., Trevezas, S., and Votsi, I. (2026). *Matrix
asymptotic calculus for plug-in maximum likelihood estimators in finite
Markov chains*. arXiv preprint arXiv:2607.17161.
<https://arxiv.org/abs/2607.17161>.

## See also

[`state_prob()`](https://thechibo.github.io/markov/reference/state_prob.md),
[`predict.MarkovChain()`](https://thechibo.github.io/markov/reference/predict.MarkovChain.md),
[`ci_stat()`](https://thechibo.github.io/markov/reference/ci_stat.md),
[`ci_pk()`](https://thechibo.github.io/markov/reference/ci_pk.md)

## Examples

``` r
P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE))
ci_state_prob(P, time = 0:3, n = 1000, initial = "1")
#>   time state estimate  std.error     lower     upper
#> 1    0     1     1.00 0.00000000 1.0000000 1.0000000
#> 2    0     2     0.00 0.00000000 0.0000000 0.0000000
#> 3    1     1     0.80 0.01632993 0.7679939 0.8320061
#> 4    1     2     0.20 0.01632993 0.1679939 0.2320061
#> 5    2     1     0.70 0.02171789 0.6574337 0.7425663
#> 6    2     2     0.30 0.02171789 0.2574337 0.3425663
#> 7    3     1     0.65 0.02387467 0.6032065 0.6967935
#> 8    3     2     0.35 0.02387467 0.3032065 0.3967935
```
