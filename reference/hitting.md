# Hitting Probabilities and Times

Calculate the probability of reaching a target, the probability of first
reaching it at a given step, or the expected time to reach it.

## Usage

``` r
hit_prob(x, from = NULL, to = NULL)

hit_at(x, time, to, from = NULL)

hit_mean(x, to = NULL, from = NULL)
```

## Arguments

- x:

  A valid
  [`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md)
  or
  [`StochMat()`](https://thechibo.github.io/markov/reference/StochMat.md)
  object.

- from:

  A nonempty character vector of distinct starting state names, or NULL
  to include all states.

- to:

  A nonempty character vector of distinct state names defining one
  target set. NULL, where supported, evaluates each destination
  separately.

- time:

  A nonempty vector of positive integer steps less than
  .Machine\$integer.max, in the desired output order.

## Value

With to = NULL, hit_prob() and hit_mean() return numeric matrices with
origins in rows and destinations in columns. For a supplied target set,
they return named numeric vectors indexed by origin. hit_at() returns a
numeric matrix with origins in rows and requested steps in columns.

## Details

Hitting probabilities and the first-passage mass function start counting
at step one. A chain starting in the target therefore has to visit it
again. Mean hitting times count from step zero, so a starting state in
the target has mean zero. If a chain can avoid the target forever with
positive probability, its mean hitting time is infinite.

For a target set with complement B, let Q be the restriction of P to B,
and let b be the vector of transition probabilities into the target. The
first-passage probability at step t from outside the target is the
corresponding entry of \\Q^{t-1}b\\. Eventual probabilities and mean
times use first-step equations after determining reachability. See
Grinstead and Snell (1997), sections 11.2 and 11.5.

## References

Grinstead, C. M., and Snell, J. L. (1997). *Introduction to
Probability*, 2nd revised edition. American Mathematical Society.
<https://chance.dartmouth.edu/teaching_aids/books_articles/probability_book/pdf.html>

## See also

[`rec_mean()`](https://thechibo.github.io/markov/reference/rec_mean.md),
[`abs_prob()`](https://thechibo.github.io/markov/reference/absorption.md),
[`ftp()`](https://thechibo.github.io/markov/reference/ftp.md),
[`mttf()`](https://thechibo.github.io/markov/reference/mttf.md)

## Examples

``` r
P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE))
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
hit_prob(P)
#>   1 2
#> 1 1 1
#> 2 1 1
hit_at(P, time = 1:3, to = "2")
#>     1    2     3
#> 1 0.2 0.16 0.128
#> 2 0.7 0.06 0.048
hit_mean(P, to = "2")
#> 1 2 
#> 5 0 
```
