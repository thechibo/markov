# Count Observed Transitions

Count Observed Transitions

## Usage

``` r
trans_counts(x, states = NULL, order = 1L)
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

A square integer matrix with origins in rows and destinations in
columns. Row sums are observed departure counts, with zero rows for
states or histories with no observed departures.

## Details

Counts adjacent states or overlapping histories within each path. A path
of length `order` contributes zero transitions. Observations must be
complete and consecutive.

## References

Anderson, T. W., and Goodman, L. A. (1957). Statistical inference about
Markov chains. *The Annals of Mathematical Statistics*, 28(1), 89–110.
[doi:10.1214/aoms/1177707039](https://doi.org/10.1214/aoms/1177707039) .

## See also

[`fit()`](https://thechibo.github.io/markov/reference/fit.md)

## Examples

``` r
paths <- list(c("a", "b", "a"), c("b", "b"))
trans_counts(paths, states = c("a", "b", "c"))
#>   a b c
#> a 0 1 0
#> b 1 1 0
#> c 0 0 0
trans_counts(paths, order = 2L)
#>     a-b b-a b-b
#> a-b   0   1   0
#> b-a   0   0   0
#> b-b   0   0   0
```
