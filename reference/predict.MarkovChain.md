# Predict Future States from Observed Paths

Forecast state probabilities conditional on the end of one or more
paths.

## Usage

``` r
# S3 method for class 'MarkovChain'
predict(
  object,
  newdata,
  time = 1L,
  ...,
  level = 0.95,
  vcov = NULL,
  interval = FALSE
)
```

## Arguments

- object:

  A valid
  [`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md)
  object, for example from
  [`fit()`](https://thechibo.github.io/markov/reference/fit.md).

- newdata:

  An indexed
  [`path()`](https://thechibo.github.io/markov/reference/path.md), a
  univariate [`stats::ts()`](https://rdrr.io/r/stats/ts.html) series, an
  aligned
  [`paths()`](https://thechibo.github.io/markov/reference/paths.md)
  collection, a vector or factor of observed states in time order, or a
  nonempty list of such paths. Indexed steps must be consecutive. Each
  path must have at least as many observations as the model's order.
  Only the final observations forming the starting history are used.
  They must be nonmissing, finite states in the model and together must
  form a history present in the model. Other single-trajectory classes
  can supply an
  [`as.path()`](https://thechibo.github.io/markov/reference/path.md)
  method.

- time:

  A nonempty vector of nonnegative integer horizons less than
  `.Machine$integer.max`. The default, step one, forecasts the next
  observation. Step zero returns the last observed state with
  probability one.

- ...:

  Unused.

- level:

  Confidence level used for intervals.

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

- interval:

  A single logical value. Set to `TRUE` to request intervals for a
  fitted chain using its training count.

## Value

For a vector or factor, a numeric matrix with one row per requested
horizon, in input order including duplicates, and columns in
[`get_state_names()`](https://thechibo.github.io/markov/reference/state_names.md)
order. For a list of paths, a list of such matrices in path order, with
the input list's names if present. When intervals are requested, each
forecast is a data frame as returned by
[`ci_state_prob()`](https://thechibo.github.io/markov/reference/ci_state_prob.md).

## Details

The last \\k\\ observations of each path, where \\k\\ is the model
order, determine the starting history for
[`state_prob()`](https://thechibo.github.io/markov/reference/state_prob.md).
The forecast uses this history as its initial condition. For higher
orders, it sums the probabilities of all histories that end in each
state.

## Custom covariance

When intervals are requested, use the same `vcov` convention as
[`ci_state_prob()`](https://thechibo.github.io/markov/reference/ci_state_prob.md).
A function is called as `vcov(object, time, initial, "state")`, with a
named starting probability vector. For multiple paths, a function is
evaluated for each distinct starting history. A supplied vector or
matrix is reused for every path.

## References

Norris, J. R. (1997). *Markov Chains*. Cambridge University Press,
Section 1.1 (Chapman–Kolmogorov equations).
[doi:10.1017/CBO9780511810633](https://doi.org/10.1017/CBO9780511810633)
.

Gavrilopoulos, G., Trevezas, S., and Votsi, I. (2026). *Matrix
asymptotic calculus for plug-in maximum likelihood estimators in finite
Markov chains*. arXiv preprint arXiv:2607.17161v2.
<https://arxiv.org/abs/2607.17161v2>. See Proposition 5 for the optional
confidence intervals.

## See also

[`fit()`](https://thechibo.github.io/markov/reference/fit.md),
[`state_prob()`](https://thechibo.github.io/markov/reference/state_prob.md),
[`ci_state_prob()`](https://thechibo.github.io/markov/reference/ci_state_prob.md),
[`logLik.MarkovChain()`](https://thechibo.github.io/markov/reference/logLik.MarkovChain.md)

## Examples

``` r
path <- rep(c("a", "a", "b", "b"), 4)
model <- fit(c(path, "a", "a"), order = 2L)
predict(model, newdata = c("b", "a", "a", "b"), time = 0:3)
#>   a b
#> 0 0 1
#> 1 0 1
#> 2 1 0
#> 3 1 0
predict(model, newdata = list(first = c("a", "b"), second = c("b", "b")))
#> $first
#>   a b
#> 1 0 1
#> 
#> $second
#>   a b
#> 1 1 0
#> 
```
