# Count Observed Transitions

Count Observed Transitions

## Usage

``` r
trans_counts(x, states = NULL, order = 1L)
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
of length `order` contributes zero transitions.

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
