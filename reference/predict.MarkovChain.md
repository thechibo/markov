# Predict Future States from Observed Paths

Forecast state probabilities conditional on the end of one or more
paths.

## Usage

``` r
# S3 method for class 'MarkovChain'
predict(object, newdata, time = 1L, ..., n = NULL, level = 0.95)
```

## Arguments

- object:

  A valid
  [`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md)
  object, for example from
  [`fit()`](https://thechibo.github.io/markov/reference/fit.md).

- newdata:

  A vector or factor of observed states in time order, or a nonempty
  list of such paths. Each path must have at least as many observations
  as the model's order. Only the final observations forming the starting
  history are used. They must be nonmissing states in the model and
  together must form a history present in the model.

- time:

  A nonempty vector of nonnegative integer horizons less than
  `.Machine$integer.max`. The default, step one, forecasts the next
  observation. Step zero returns the last observed state with
  probability one.

- ...:

  Unused.

- n:

  Optional number of observed transitions for a pointwise confidence
  interval, as in
  [`ci_state_prob()`](https://thechibo.github.io/markov/reference/ci_state_prob.md).

- level:

  Confidence level used when `n` is supplied.

## Value

For a vector or factor, a numeric matrix with one row per requested
horizon, in input order including duplicates, and columns in
[`get_state_names()`](https://thechibo.github.io/markov/reference/state_names.md)
order. For a list of paths, a list of such matrices in path order, with
the input list's names if present. When `n` is supplied, each forecast
is a data frame as returned by
[`ci_state_prob()`](https://thechibo.github.io/markov/reference/ci_state_prob.md).

## Details

The last \\k\\ observations of each path, where \\k\\ is the model
order, determine the starting history for
[`state_prob()`](https://thechibo.github.io/markov/reference/state_prob.md).
The forecast uses this history as its initial condition. For higher
orders, it sums the probabilities of all histories that end in each
state.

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
