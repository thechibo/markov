# Fitted Discrete-Time Markov Chains

[`fit()`](https://thechibo.github.io/markov/reference/fit.md) returns a
`FittedMarkovChain`, a subclass of
[`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md).

## Usage

``` r
is.FittedMarkovChain(x)

# S3 method for class 'FittedMarkovChain'
nobs(object, ...)
```

## Arguments

- x:

  An object to test for membership in the fitted chain class.

- object:

  A `FittedMarkovChain` returned by
  [`fit()`](https://thechibo.github.io/markov/reference/fit.md).

- ...:

  Unused.

## Value

`is.FittedMarkovChain()` returns a single logical value.
[`stats::nobs()`](https://rdrr.io/r/stats/nobs.html) returns the number
of likelihood contributions as a scalar.

## Details

A fitted chain has components `a` (initial probabilities), `P`
(transition probabilities), and `data` (the original input to
[`fit()`](https://thechibo.github.io/markov/reference/fit.md)). The
retained input preserves path boundaries, indices, and missing
observations. The data are included when the fitted object is saved or
shared. Construct a plain
[`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md)
from the fitted probabilities and order to share the chain without the
training paths.

For complete observations, the number of likelihood contributions is the
total number of within-path transitions after conditioning on the
initial history of each path. At order \\r\\, a path of length \\L\\
contributes \\L - r\\. For incomplete observations, each pair of
successive observed endpoints in a path counts once, regardless of its
step gap.
[`ci_p()`](https://thechibo.github.io/markov/reference/ci_p.md) and
related interval functions use this count. It does not change the
assumptions of the covariance estimator.

## See also

[`fit()`](https://thechibo.github.io/markov/reference/fit.md),
[`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md),
[`logLik.MarkovChain()`](https://thechibo.github.io/markov/reference/logLik.MarkovChain.md),
[`ci_p()`](https://thechibo.github.io/markov/reference/ci_p.md)

## Examples

``` r
recorded <- path("a", "a", "b", "b", "a", step = 0:4)
model <- fit(recorded)
is.FittedMarkovChain(model)
#> [1] TRUE
model$data$step
#> [1] 0 1 2 3 4
nobs(model)
#> [1] 4
ci_p(model)
#>   from to estimate std.error      lower    upper
#> 1    a  a      0.5 0.3535534 -0.1929519 1.192952
#> 2    a  b      0.5 0.3535534 -0.1929519 1.192952
#> 3    b  a      0.5 0.3535534 -0.1929519 1.192952
#> 4    b  b      0.5 0.3535534 -0.1929519 1.192952
```
