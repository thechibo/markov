# Estimate a Markov Chain from One or More Trajectories

Estimates a time-homogeneous, discrete-time Markov chain from an
observed sequence of states or independent trajectories sharing a
transition matrix.

## Usage

``` r
fit(x, init = "realized", states = NULL, order = 1L)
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
      matrix (via [`stat()`](stat.md)).

- states:

  Optional nonempty vector of distinct state values defining the
  alphabet and its order. It must include every observed state. For
  higher-order chains the matrix includes the histories observed in the
  paths, in first-appearance order.

- order:

  A single positive integer giving the chain's order. For orders greater
  than one, every path must have at least `order` observations and
  original state labels cannot contain `-`.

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
an initial history and zero transitions. Counts are pooled within paths,
and estimation requires at least one observed transition.

At order one, a state with no observed departures is treated as
absorbing and triggers a warning. At higher orders, a history with no
observed departures causes an error identifying that history.

The row-normalized transition matrix is validated by
[`StochMat()`](StochMat.md).

## References

Anderson, T. W., and Goodman, L. A. (1957). Statistical inference about
Markov chains. *The Annals of Mathematical Statistics*, 28(1), 89–110.
[doi:10.1214/aoms/1177707039](https://doi.org/10.1214/aoms/1177707039) .

## See also

[`trans_counts()`](trans_counts.md), [`MarkovChain()`](MarkovChain.md),
[`sim()`](sim.md), [`stat()`](stat.md)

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
```
