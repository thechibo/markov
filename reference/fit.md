# Estimate a Markov Chain from One or More Trajectories

Estimates a time-homogeneous, discrete-time Markov chain from an
observed sequence of states or independent trajectories sharing a
transition matrix.

## Usage

``` r
fit(x, init = "realized", states = NULL, order = 1L, constraints = NULL)
```

## Arguments

- x:

  An atomic vector or factor of observed states in time order, or an
  atomic matrix with one independent trajectory per row and observation
  times in columns, or a nonempty list of vectors or factors
  representing independent paths of possibly different lengths. Vectors
  and matrix rows must have at least two observations. List elements can
  have one observation. Missing values and empty state labels are not
  allowed.

- init:

  Initial distribution to attach to the fitted Markov chain. Must be
  exactly one of:

  `"uniform"`

  :   Uniform distribution over the state space.

  `"realized"`

  :   Empirical distribution of the initial states or histories across
      paths. This is the default.

  `"stationary"`

  :   The unique stationary distribution of the estimated transition
      matrix (via
      [`stat()`](https://thechibo.github.io/markov/reference/stat.md)).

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

## Value

A `MarkovChain` object at the requested order.

## Details

By default, the state space consists of distinct observed values,
reading matrix rows or list elements in order. Numeric and ordered
observations give sorted states. List elements must share a type, with
integer and double values accepted together and factors accepted with
character paths. Ordered factors retain their order when all paths have
the same ordered levels. Otherwise, states follow their first
appearance. Numeric state labels use additional precision when needed to
distinguish values with identical default character representations.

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
paths <- list(c("a", "b", "a", "b"), c("b", "a", "b"))
x <- fit(paths, order = 2L)
trans_counts(paths, order = 2L)
#>     a-b b-a
#> a-b   0   1
#> b-a   2   0
sim(6, x, initial = "a-b")
#> [1] a b a b a b
#> Levels: a < b

constraints <- rbind(a = c(a = NA, b = "p"), b = c(a = "p", b = NA))
fit(paths, constraints = constraints)
#> Markov Chain
#>   Order: 1 
#>   Number of states: 2 
#>   State names: a, b 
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
```
