# Estimate a Markov Chain from One or More Trajectories

Estimates a time-homogeneous, discrete-time Markov chain from an
observed sequence of states or independent trajectories sharing a
transition matrix.

## Usage

``` r
fit(
  x,
  init = "realized",
  states = NULL,
  order = 1L,
  constraints = NULL,
  direction = c("descending", "ascending")
)
```

## Arguments

- x:

  An indexed
  [`path()`](https://thechibo.github.io/markov/reference/path.md), an
  aligned
  [`paths()`](https://thechibo.github.io/markov/reference/paths.md)
  collection, a univariate
  [`stats::ts()`](https://rdrr.io/r/stats/ts.html) series, a vector of
  states in time order (including dates, date-times, durations and
  factors), an atomic matrix with one independent path per row, or a
  nonempty list of independent paths of possibly different lengths. List
  elements can be indexed paths, univariate series or state vectors.
  Bare vectors and matrix rows must have at least two observations.
  Indexed paths and list elements can have one observation. Empty state
  labels are rejected. Numeric `NaN`, `Inf` and `-Inf` are rejected as
  observations and declared states. To use these strings as labels,
  supply character data. Other single-trajectory classes can supply an
  [`as.path()`](https://thechibo.github.io/markov/reference/path.md)
  method. Path indices must use a regular integer step grid.
  [`path()`](https://thechibo.github.io/markov/reference/path.md)
  describes the conversion of dates, date-times and durations to
  consistent state labels.

- init:

  Initial distribution to attach to the fitted Markov chain. String
  choices are case-sensitive. Supply one of:

  `"uniform"`

  :   Uniform distribution over the state space.

  `"realized"`

  :   Empirical distribution of the initial states or histories across
      paths. This is the default.

  `"stationary"`

  :   The unique stationary distribution of the estimated transition
      matrix (via
      [`stat()`](https://thechibo.github.io/markov/reference/stat.md)).

  Numeric vector or `StochVec`

  :   One finite, nonnegative probability per fitted state (or history),
      summing to one. Supply values in fitted row order, or name all
      states or histories to match by label. The supplied distribution
      leaves the transition estimate unchanged.

- states:

  Optional nonempty vector of distinct state values defining the
  alphabet and its order. It must include every observed state. For
  higher-order chains the matrix includes the histories observed in the
  paths, in first-appearance order.

- order:

  A single positive integer giving the chain's order. For orders greater
  than one, every path must have at least `order` observations and
  original state labels cannot contain `-`.

- constraints:

  Optional named character matrix of transition constraints. Use `NA`
  for a free cell, a string such as `"0"` or `"0.25"` for a fixed
  probability, or an affine expression such as `"p"`, `"3p"`, `"3*p"`,
  `"1 - p"` or `"p + q"`. A shared parameter name has the same value
  wherever it occurs. Use `"p = 0.1"` to fix a cell while linking it to
  other cells. Columns name the next states. Rows name origin states at
  order one and overlapping histories such as `"a-b"` at higher orders.

- direction:

  Display direction for an inherited ordered factor ranking. The
  default, `"descending"`, lists the highest-ranked state first. Use
  `"ascending"` to list the lowest-ranked state first. This leaves the
  factor's ranking and the order of the fitted matrix unchanged.

## Value

A
[FittedMarkovChain](https://thechibo.github.io/markov/reference/is.FittedMarkovChain.md)
at the requested order. It retains the original input in `$data`. Use
[`stats::nobs()`](https://rdrr.io/r/stats/nobs.html) for the number of
likelihood contributions.

## Details

By default, the state space consists of distinct observed values,
reading matrix rows or list elements in order. Numeric and ordered
observations give sorted states. List elements must share a type, with
integer and double values accepted together and factors accepted with
character paths. Ordered factors retain their order when all paths have
the same ordered levels. Otherwise, states follow their first
appearance. A message reports when pooling drops factor levels or their
ordering. Numeric state labels use additional precision when needed to
distinguish values with identical default character representations.

The same transition law is assumed at each observation step. The initial
distribution can differ from the stationary distribution, including when
fitting starts from the observed initial states.
[`test_const()`](https://thechibo.github.io/markov/reference/test_const.md)
checks whether transition probabilities are constant across observation
steps in aligned replicate paths.
[`stat()`](https://thechibo.github.io/markov/reference/stat.md)
addresses the separate question of which distribution is invariant under
the fitted transition matrix. At a stationary start, each state's
indicator has a constant mean and variance, and its covariance with any
other state's indicator depends only on the lag. From a nonstationary
start, both the marginal probabilities and these moments can vary with
the observation step.

The conditional maximum likelihood estimate divides each transition
count by its origin's total departures (Anderson and Goodman, 1957). For
higher orders, the origins and destinations are overlapping histories.
For example, the path `a, b, c` contributes the transition `a-b` to
`b-c` at order two. A path with exactly `order` observations contributes
an initial history and zero transitions. Counts exclude transitions
between paths. An unrestricted fit requires at least one observed
transition.

In an unrestricted fit at order one, a state with no observed departures
is treated as absorbing and triggers a warning. At higher orders, a
history with no observed departures causes an error identifying that
history.

The row-normalized transition matrix is validated by
[`StochMat()`](https://thechibo.github.io/markov/reference/StochMat.md).

## Unindexed and indexed trajectories

Like [`stats::arima()`](https://rdrr.io/r/stats/arima.html), which uses
[`stats::as.ts()`](https://rdrr.io/r/stats/ts.html) to interpret an
unindexed vector as a regular series, `fit()` assigns an index during
preprocessing. A vector represents a single path at consecutive steps
starting at one. For a matrix, each row is an independent path and the
column positions give its steps. A list can hold independent paths of
different lengths. Transition counts and likelihood contributions are
computed separately within each path.

An indexed
[`path()`](https://thechibo.github.io/markov/reference/path.md) keeps
its supplied steps, and a univariate
[`stats::ts()`](https://rdrr.io/r/stats/ts.html) keeps its observation
times and frequency through
[`as.path()`](https://thechibo.github.io/markov/reference/path.md). Each
sampling interval for a `ts` is one model step. Use an explicit index
when observations are separated by gaps, or keep those steps as `NA`
placeholders in an unindexed input.

## Missing observations

When observations are missing, `fit()` reports that it is using the
observed-data likelihood. This requires an unrestricted first-order
chain and assumes the missingness mechanism can be ignored in likelihood
inference. Supply ordinary `NA` values in a vector, matrix, time series
or list, or omit unavailable steps from an indexed path. Use
[`as.path()`](https://thechibo.github.io/markov/reference/path.md) to
preserve `NA` values when creating an indexed path. Given successive
observed states \\i\\ and \\j\\ separated by \\d\\ steps, their
conditional likelihood contribution is \\(P^d)\_{ij}\\. This sums over
every possible intervening state. Each independent path is conditioned
on its first observed state. Leading and trailing missing values and
wholly unobserved paths supply no transition information. With
`init = "realized"`, each path with an observation contributes its first
observed state to the initial distribution. Supply `states` for known
states that never appear among the observations.

The likelihood can have local or multiple maxima. A constrained
optimizer searches from several starting matrices, returns the best
converged solution, and warns if it finds distinct solutions with the
same likelihood. If the gaps leave the one-step matrix weakly
identified, the solution may be sensitive to the data. Use
[`stats::logLik()`](https://rdrr.io/r/stats/logLik.html) to score
incomplete paths with a fitted model. Confidence intervals require a
suitable covariance for the missing-data estimator, supplied through
`vcov` (see
[`ci_p()`](https://thechibo.github.io/markov/reference/ci_p.md)).

## Constrained likelihood

The column names of `constraints` define the state alphabet when
`states` is omitted. When `states` is supplied, names are matched to
that alphabet. At higher orders, include each observed history as a row.
Additional histories can be supplied. A shift to a history outside the
matrix is assigned probability zero.

Fixed values, affine relations, nonnegativity and row sums are imposed
jointly when maximizing the conditional log-likelihood. With fixed
values alone, each row allocates its remaining mass in proportion to the
counts of its free cells. With linked cells, linear programming
determines feasibility and a sequential quadratic programming solver
optimizes the likelihood. An observed transition must have positive
fitted probability. Infeasible constraints and likelihoods with multiple
maximizers give an error. An unobserved row can be estimated if the
constraints and other observed transitions determine it.

[`stats::logLik()`](https://rdrr.io/r/stats/logLik.html),
[`stats::AIC()`](https://rdrr.io/r/stats/AIC.html) and
[`stats::BIC()`](https://rdrr.io/r/stats/AIC.html) use the dimension of
the constrained transition model for fits made with `constraints`. The
package's existing asymptotic covariance and confidence-interval methods
are for unrestricted fits.

## References

Anderson, T. W., and Goodman, L. A. (1957). Statistical inference about
Markov chains. *The Annals of Mathematical Statistics*, 28(1), 89–110.
[doi:10.1214/aoms/1177707039](https://doi.org/10.1214/aoms/1177707039) .

## See also

[`trans_counts()`](https://thechibo.github.io/markov/reference/trans_counts.md),
[`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md),
[`sim()`](https://thechibo.github.io/markov/reference/sim.md),
[`stat()`](https://thechibo.github.io/markov/reference/stat.md)

## Examples

``` r
observed <- c("a", "a", "b", "b", "a")
fitted <- fit(observed)
nobs(fitted)
#> [1] 4
fit(observed, init = c(b = 0.75, a = 0.25))
#> Fitted Markov Chain
#>   Order: 1 
#>   States (2): a, b
#>   Likelihood contributions: 4 
#> 
#>   Initial distribution (a):
#>        a    b 
#>     0.25 0.75 
#> 
#>   Transition matrix (P):
#>         a   b
#>     a 0.5 0.5
#>     b 0.5 0.5
indexed <- path(observed, step = 0:4)
fit(indexed)
#> Fitted Markov Chain
#>   Order: 1 
#>   States (2): a, b
#>   Likelihood contributions: 4 
#> 
#>   Initial distribution (a):
#>     a b 
#>     1 0 
#> 
#>   Transition matrix (P):
#>         a   b
#>     a 0.5 0.5
#>     b 0.5 0.5

paths <- list(c("a", "b", "a", "b"), c("b", "a", "b"))
x <- fit(paths, order = 2L)
trans_counts(paths, order = 2L)
#>     a-b b-a
#> a-b   0   1
#> b-a   2   0
sim(6, x, initial = "a-b")
#> [1] a b a b a b
#> Levels: a < b

# Fit consecutive state codes from a regular time series.
recorded <- stats::ts(c(1L, 1L, 2L, 2L, 1L), start = 2020, frequency = 4)
fit(recorded, states = c(1L, 2L), init = "uniform")
#> Fitted Markov Chain
#>   Order: 1 
#>   States (2): 1, 2
#>   Likelihood contributions: 4 
#> 
#>   Initial distribution (a):
#>       1   2 
#>     0.5 0.5 
#> 
#>   Transition matrix (P):
#>         1   2
#>     1 0.5 0.5
#>     2 0.5 0.5

constraints <- rbind(a = c(a = NA, b = "p"), b = c(a = "p", b = NA))
fit(paths, constraints = constraints)
#> Fitted Markov Chain
#>   Order: 1 
#>   States (2): a, b
#>   Likelihood contributions: 5 
#> 
#>   Initial distribution (a):
#>       a   b 
#>     0.5 0.5 
#> 
#>   Transition matrix (P):
#>                  a            b
#>     a 1.232595e-32 1.000000e+00
#>     b 1.000000e+00 5.551115e-17
#>     attr(,"constraint_df")
#>     [1] 1
fit(c("a", "a", NA, "b", "b", "a", "b"))
#> Missing observations detected. Using the observed-data likelihood.
#> Fitted Markov Chain
#>   Order: 1 
#>   States (2): a, b
#>   Likelihood contributions: 5 
#> 
#>   Initial distribution (a):
#>     a b 
#>     1 0 
#> 
#>   Transition matrix (P):
#>               a         b
#>     a 0.4119458 0.5880542
#>     b 0.3847704 0.6152296
```
