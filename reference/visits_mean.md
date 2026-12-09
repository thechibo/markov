# Expected State Visits

Expected State Visits

## Usage

``` r
visits_mean(x, time = Inf, from = NULL, to = NULL)
```

## Arguments

- x:

  A valid
  [`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md)
  or
  [`StochMat()`](https://thechibo.github.io/markov/reference/StochMat.md)
  object.

- time:

  A single nonnegative integer horizon less than .Machine\$integer.max,
  or Inf for all future steps.

- from:

  A nonempty character vector of distinct starting state names, or NULL
  to include all states.

- to:

  A nonempty character vector of distinct state names defining one
  target set. NULL, where supported, evaluates each destination
  separately.

## Value

A numeric matrix with starting states in rows and destinations in
columns. NULL selectors include all states.

## Details

Counts visits at times 1 through time, excluding time zero. At infinite
horizons, the expected count is infinite for reachable recurrent
destinations. Counts for transient destinations are computed from the
linear system for expected visits before absorption.

## References

Grinstead, C. M., and Snell, J. L. (1997). *Introduction to
Probability*, 2nd revised edition. American Mathematical Society.
<https://chance.dartmouth.edu/teaching_aids/books_articles/probability_book/pdf.html>

## Examples

``` r
P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE))
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
visits_mean(P, time = 5)
#>         1       2
#> 1 3.38750 1.61250
#> 2 2.41875 2.58125
```
