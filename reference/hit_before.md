# Probability of Reaching One Set Before Another

Probability of Reaching One Set Before Another

## Usage

``` r
hit_before(x, to, before, from = NULL)
```

## Arguments

- x:

  A valid
  [`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md)
  or
  [`StochMat()`](https://thechibo.github.io/markov/reference/StochMat.md)
  object.

- to:

  A nonempty character vector of target state names.

- before:

  A nonempty character vector of competing state names, disjoint from
  `to`.

- from:

  A nonempty character vector of distinct starting state names, or NULL
  to include all states.

## Value

A named numeric vector in starting state order.

## Details

Hitting times include time zero. The result is one when starting in `to`
and zero when starting in `before`. A trajectory that reaches neither
set contributes zero. The first-step equations are solved on the states
where the probability is between zero and one, after classifying
reachability to the two boundaries.

## References

Grinstead, C. M., and Snell, J. L. (1997). *Introduction to
Probability*, 2nd revised edition. American Mathematical Society.
<https://chance.dartmouth.edu/teaching_aids/books_articles/probability_book/pdf.html>

## See also

[`hit_prob()`](https://thechibo.github.io/markov/reference/hitting.md),
[`abs_prob()`](https://thechibo.github.io/markov/reference/absorption.md)

## Examples

``` r
P <- StochMat(matrix(c(0, 0.4, 0.6, 0, 1, 0, 0, 0, 1), 3,
                     byrow = TRUE))
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
hit_before(P, to = "2", before = "3")
#>   1   2   3 
#> 0.4 1.0 0.0 
```
