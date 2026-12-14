# Simulate and Estimate Markov Chain Functionals

Simulate independent trajectories, fit a Markov chain to each
trajectory, and apply a function to each fit.

## Usage

``` r
fit_parallel(x, fun, k = 1000, m = 500, ..., n_workers = 2L)
```

## Arguments

- x:

  A `MarkovChain` object.

- fun:

  A function accepting a
  [FittedMarkovChain](https://thechibo.github.io/markov/reference/is.FittedMarkovChain.md)
  as argument `x`.

- k:

  A single positive integer giving the number of trajectories.

- m:

  An integer greater than the chain order giving the number of original
  observations per trajectory.

- ...:

  Additional arguments passed to `fun`.

- n_workers:

  A single positive integer giving the maximum number of local PSOCK
  workers. Set to one for sequential execution.

## Value

The results of `fun` combined with
[`c()`](https://rdrr.io/r/base/c.html) in simulation order. For example,
if each call returns a numeric vector of length `p`, the combined result
has length `p * k`, with one consecutive block per trajectory. For one
trajectory, the result of `fun` is returned directly.

## Details

Each fit estimates the transition matrix with
[`fit()`](https://thechibo.github.io/markov/reference/fit.md) at the
order of `x` and retains its initial distribution. A trajectory must
cover all states or histories in `x`. At higher orders every history
must also have an observed departure.

Use [`set.seed()`](https://rdrr.io/r/base/Random.html) before calling
this function for reproducible simulations with a fixed worker count.
Workers use the calling session's library paths. For parallel execution,
`fun` and its arguments must be usable in a fresh R session with the
package installed.

## References

Anderson, T. W., and Goodman, L. A. (1957). Statistical inference about
Markov chains. *The Annals of Mathematical Statistics*, 28(1), 89–110.
[doi:10.1214/aoms/1177707039](https://doi.org/10.1214/aoms/1177707039) .

Norris, J. R. (1997). *Markov Chains*. Cambridge University Press,
Section 1.1 (initial and conditional transition laws).
[doi:10.1017/CBO9780511810633](https://doi.org/10.1017/CBO9780511810633)
.

## See also

[`sim()`](https://thechibo.github.io/markov/reference/sim.md),
[`fit()`](https://thechibo.github.io/markov/reference/fit.md)

## Examples

``` r
P <- matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE)
x <- MarkovChain(c(1, 0), P)
#> State names were missing from the vector. Assigned sequential names starting at 1.
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
set.seed(1)
fit_parallel(x, mttf, k = 4, m = 200, up = 1, n_workers = 1)
#> [1] 5.000000 5.619048 4.346154 4.360000
```
