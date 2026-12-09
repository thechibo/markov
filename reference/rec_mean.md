# Mean Recurrence Time

Mean Recurrence Time

## Usage

``` r
rec_mean(x)
```

## Arguments

- x:

  A valid
  [`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md)
  or
  [`StochMat()`](https://thechibo.github.io/markov/reference/StochMat.md)
  object.

## Value

A named numeric vector of mean steps to return, in transition matrix
order, for recurrent states only.

## Details

The mean positive return time to a recurrent state is \\1/\pi_i\\, using
the stationary distribution normalized within its closed class. A
self-transition is a return at step one.

## References

Grinstead, C. M., and Snell, J. L. (1997). *Introduction to
Probability*, 2nd revised edition. American Mathematical Society.
<https://chance.dartmouth.edu/teaching_aids/books_articles/probability_book/pdf.html>

## Examples

``` r
P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE))
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
rec_mean(P)
#>        1        2 
#> 1.666667 2.500000 
```
