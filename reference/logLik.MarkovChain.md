# Conditional Likelihood for Markov Chain Trajectories

Conditional Likelihood for Markov Chain Trajectories

## Usage

``` r
# S3 method for class 'MarkovChain'
logLik(object, paths, start = NULL, ..., by_path = FALSE)

# S3 method for class 'MarkovChain'
AIC(object, ..., k = 2, paths, start = NULL)

# S3 method for class 'MarkovChain'
BIC(object, ..., paths, start = NULL)
```

## Arguments

- object:

  A fitted or manually constructed
  [`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md).

- paths:

  Observed paths in the formats accepted by
  [`fit()`](https://thechibo.github.io/markov/reference/fit.md). Each
  path must have at least as many observations as the chain's order. For
  a
  [FittedMarkovChain](https://thechibo.github.io/markov/reference/is.FittedMarkovChain.md),
  the default is its training data. When comparing multiple models
  without `paths`, all must retain identical training data. Supply
  `paths` explicitly to choose a common dataset.

- start:

  A positive integer giving the first observation scored in each path.
  The default starts immediately after the initial history. For several
  models in [`stats::AIC()`](https://rdrr.io/r/stats/AIC.html) or
  [`stats::BIC()`](https://rdrr.io/r/stats/AIC.html), the default is one
  plus the largest order. A path ending before `start` contributes no
  transitions.

- ...:

  For [`stats::AIC()`](https://rdrr.io/r/stats/AIC.html) and
  [`stats::BIC()`](https://rdrr.io/r/stats/AIC.html), additional Markov
  chain objects. For
  [`stats::logLik()`](https://rdrr.io/r/stats/logLik.html), unused.

- by_path:

  A single logical value. If `TRUE`, return a separate conditional
  log-likelihood for each path.

- k:

  A finite numeric penalty per parameter, defaulting to two.

## Value

By default, [`stats::logLik()`](https://rdrr.io/r/stats/logLik.html)
returns the pooled `logLik` object with attributes `df` (free
parameters) and `nobs` (scored transitions). With `by_path = TRUE`, it
returns a numeric vector in path order, using list names or matrix row
names when supplied. A path with no scored transitions contributes zero.
The information criteria require at least one scored transition and
return a numeric scalar for one model or a data frame with columns `df`
and `AIC` or `BIC` for several models.

## Details

The conditional likelihood multiplies the probabilities of the scored
transitions given their preceding histories. It conditions on the
observations before `start` and omits the initial distribution. An
observed transition with probability zero gives log-likelihood minus
infinity. A history missing from the model is an error if it supplies
the context for the first scored transition of a path. Entering a
missing history during scoring is a zero-probability transition. All
observed state labels must belong to the model.

Models fitted with incomplete trajectories score successive observed
endpoints using the transition probability over their full step gap. For
these models, `start` counts supplied positions (including explicit `NA`
values), and `nobs` counts scored observed endpoint pairs. Paths with
fewer than two observations contribute zero.

The information criteria use \\-2\ell + kd\\ for AIC and \\-2\ell +
d\log(N)\\ for BIC, with log-likelihood \\\ell\\ and \\N\\ scored
transitions. For an order-\\r\\ model on \\s\\ original states, the
parameter count is \\d=s^r(s-1)\\, the full conditional model. When the
chain was fitted with constraints, the count is the dimension of the
feasible transition model. The parameter count excludes the initial
distribution. For unrestricted fits it includes unobserved histories and
allowed successors with zero fitted probability. Comparing criteria
assumes that the supplied models all use the same alphabet and were
fitted by maximum likelihood on the same scored transitions. For
different orders, trim the training prefixes of lower-order models
accordingly.

## Numerical precision

For a nearly certain transition,
[`logLik()`](https://rdrr.io/r/stats/logLik.html) uses
[`log1p()`](https://rdrr.io/r/base/Log.html) and sums the probabilities
of the other destinations. This retains the log contribution when the
most likely transition probability has rounded to one.

## References

Anderson, T. W., and Goodman, L. A. (1957). Statistical inference about
Markov chains. *The Annals of Mathematical Statistics*, 28(1), 89–110.
[doi:10.1214/aoms/1177707039](https://doi.org/10.1214/aoms/1177707039) .

Katz, R. W. (1981). On some criteria for estimating the order of a
Markov chain. *Technometrics*, 23(3), 243–249.
[doi:10.2307/1267787](https://doi.org/10.2307/1267787) .

## See also

[`fit()`](https://thechibo.github.io/markov/reference/fit.md),
[`trans_counts()`](https://thechibo.github.io/markov/reference/trans_counts.md),
[`select_order()`](https://thechibo.github.io/markov/reference/select_order.md)

## Examples

``` r
path <- c("a", "b", "a", "b", "b", "a", "b", "a")
mc2 <- fit(path, order = 2L)
logLik(mc2, paths = path)
#> 'log Lik.' -1.909543 (df=4)
logLik(mc2, paths = list(full = path, short = path[1:4]), by_path = TRUE)
#>       full      short 
#> -1.9095425 -0.4054651 

# Fit both models using observations 3 onward as transition outcomes.
mc1 <- fit(path[-1L])
AIC(mc1, mc2, paths = path)
#>   df       AIC
#> 1  2  8.498681
#> 2  4 11.819085
BIC(mc1, mc2, paths = path)
#>   df      BIC
#> 1  2  8.08220
#> 2  4 10.98612

p <- 1e-18
rare <- MarkovChain(c(1, 0), matrix(c(1 - p, p, 0.5, 0.5), 2, byrow = TRUE))
#> State names were missing from the vector. Assigned sequential names starting at 1.
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
logLik(rare, paths = rep("1", 4))
#> 'log Lik.' -3e-18 (df=2)
3 * log1p(-p) # Reference for the three self-transitions
#> [1] -3e-18
```
