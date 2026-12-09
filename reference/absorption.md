# Absorption Probabilities and Mean Times

Describe the first entry of a finite Markov chain into any closed class.

## Usage

``` r
abs_prob(x, by_class = FALSE)

abs_mean(x)
```

## Arguments

- x:

  A valid
  [`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md)
  or
  [`StochMat()`](https://thechibo.github.io/markov/reference/StochMat.md)
  object.

- by_class:

  A single logical value. If TRUE, sum the entry probabilities within
  each closed class.

## Value

abs_prob() returns a numeric matrix with transient states in rows and
recurrent destination states in columns, or one column per closed class
(named by its first state). abs_mean() returns a named numeric vector
ordered by transient state. With no transient states, the results have
zero rows or zero length, respectively.

## Details

Let Q be the transition matrix restricted to transient states and R the
block for transitions from transient to recurrent states. The
probability matrix solves \\(I-Q)B=R\\. The mean times solve
\\(I-Q)m=\mathbf{1}\\. These are the absorbing-chain equations of
Grinstead and Snell (1997), section 11.2, with the recurrent states as
the entry targets.

## References

Grinstead, C. M., and Snell, J. L. (1997). *Introduction to
Probability*, 2nd revised edition. American Mathematical Society.
<https://chance.dartmouth.edu/teaching_aids/books_articles/probability_book/pdf.html>

## See also

[`hit_prob()`](https://thechibo.github.io/markov/reference/hitting.md),
[`hit_mean()`](https://thechibo.github.io/markov/reference/hitting.md),
[`rec_classes()`](https://thechibo.github.io/markov/reference/state_classes.md)

## Examples

``` r
P <- StochMat(matrix(c(0.5, 0.5, 0, 1), 2, byrow = TRUE))
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
abs_prob(P)
#>   2
#> 1 1
abs_mean(P)
#> 1 
#> 2 
```
