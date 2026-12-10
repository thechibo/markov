# Simulate Markov Chain Trajectories

Generate one or more independent sample paths from a finite-state,
time-homogeneous Markov chain.

## Usage

``` r
sim(m, x, n = 1, initial = NULL)
```

## Arguments

- m:

  A positive integer giving the number of observations in every
  trajectory, or a vector giving one length per trajectory. Each length
  includes the entire starting history and must be at least the order of
  `x`.

- x:

  A `MarkovChain` object.

- n:

  A single positive integer giving the number of trajectories. When
  omitted, infer it from `m` and any character vector in `initial`. Each
  of those vectors must have length one or match `n`.

- initial:

  The starting state or distribution. By default (`NULL`), draw each
  start from `x$a`. Supply a character state name (order one) or encoded
  history name such as `"a-b"` (order two) for a fixed start, or one
  name per trajectory. A numeric probability vector specifies a common
  distribution from which each trajectory draws its own start. Supply
  one probability per state or history in
  [`get_histories()`](https://thechibo.github.io/markov/reference/state_names.md)
  order, or name every probability with its state or history to allow
  any order. Probabilities must be finite, nonnegative, and sum to one
  within `1e-12`.

## Value

If `n = 1`, an ordered factor of length `m` with one level per original
state in first-appearance order across the chain's histories. For
multiple paths of equal length, a character matrix with one path per
row. For paths of unequal lengths, a list of character vectors in
request order. Both formats contain the original state labels and can be
passed to [`fit()`](https://thechibo.github.io/markov/reference/fit.md).

## Details

For a higher-order chain, simulation writes the starting history in
full. Each transition samples the next history from the current row of
`x$P` and appends its final label. Simulating multiple paths with a
fixed random seed gives the same draws as successive single-path calls
with that seed.

## References

Norris, J. R. (1997). *Markov Chains*. Cambridge University Press,
Section 1.1 (initial and conditional transition laws).
[doi:10.1017/CBO9780511810633](https://doi.org/10.1017/CBO9780511810633)
.

## See also

[`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md),
[`fit()`](https://thechibo.github.io/markov/reference/fit.md),
[`stat()`](https://thechibo.github.io/markov/reference/stat.md),
[logLik.MarkovChain](https://thechibo.github.io/markov/reference/logLik.MarkovChain.md)

## Examples

``` r
P <- matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE)
x <- MarkovChain(a = c(0.5, 0.5), P = P)
#> State names were missing from the vector. Assigned sequential names starting at 1.
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
set.seed(1)
sim(m = 5, x = x)
#> [1] 2 2 2 1 1
#> Levels: 1 < 2
paths <- sim(m = 20, x = x, n = 10)
fit(paths)
#> Markov Chain
#>   Order: 1 
#>   Number of states: 2 
#>   State names: 1, 2 
#> 
#>   Initial distribution (a):
#>       1   2 
#>     0.2 0.8 
#> 
#>   Transition matrix (P):
#>               1         2
#>     1 0.7634409 0.2365591
#>     2 0.2783505 0.7216495
sim(5, x, n = 3, initial = c("2" = 0.75, "1" = 0.25))
#>      [,1] [,2] [,3] [,4] [,5]
#> [1,] "2"  "2"  "2"  "2"  "1" 
#> [2,] "1"  "1"  "1"  "2"  "1" 
#> [3,] "2"  "2"  "1"  "2"  "2" 
sim(5, x, initial = rep(1 / nstates(x), nstates(x)))
#> [1] 2 2 2 2 1
#> Levels: 1 < 2
sim(5, x, initial = stat(x))  # When the stationary distribution is unique.
#> [1] 1 1 1 1 2
#> Levels: 1 < 2

histories <- c("a-b", "b-a")
P2 <- matrix(c(0, 1, 1, 0), 2, dimnames = list(histories, histories))
x2 <- MarkovChain(c("a-b" = 1, "b-a" = 0), P2, order = 2L)
sim(5, x2, initial = "b-a")
#> [1] b a b a b
#> Levels: a < b
sim(5, x2, initial = c("b-a" = 0.8, "a-b" = 0.2))
#> [1] b a b a b
#> Levels: a < b
paths <- sim(c(4, 6), x2, initial = c("a-b", "b-a"))
logLik(x2, paths, by_path = TRUE)
#> [1] 0 0
```
