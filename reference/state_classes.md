# Recurrent, Transient, and Absorbing States

Classify the states and communicating classes of a finite Markov chain.

## Usage

``` r
rec_classes(x)

trans_classes(x)

rec_states(x)

trans_states(x)

abs_states(x)
```

## Arguments

- x:

  A valid
  [`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md)
  or
  [`StochMat()`](https://thechibo.github.io/markov/reference/StochMat.md)
  object.

## Value

rec_classes() and trans_classes() return lists of character vectors.
rec_states(), trans_states(), and abs_states() return character vectors
in transition matrix order. An empty result contains zero classes or
states.

## Details

A recurrent class is a communicating class with no transition to another
class. States in the remaining classes are transient. An absorbing state
forms a recurrent class by itself.

## References

Tarjan, R. (1972). Depth-first search and linear graph algorithms. *SIAM
Journal on Computing*, 1(2), 146–160.
[doi:10.1137/0201010](https://doi.org/10.1137/0201010) .

Norris, J. R. (1997). *Markov Chains*. Cambridge University Press,
Sections 1.2 and 1.5 (class structure and recurrence).
[doi:10.1017/CBO9780511810633](https://doi.org/10.1017/CBO9780511810633)
.

## See also

[`mc_classes()`](https://thechibo.github.io/markov/reference/mc_classes.md),
[`is_rec_class()`](https://thechibo.github.io/markov/reference/is_rec_class.md)

## Examples

``` r
P <- StochMat(matrix(c(0.5, 0.5, 0, 1), 2, byrow = TRUE))
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
rec_classes(P)
#> [[1]]
#> [1] "2"
#> 
trans_classes(P)
#> [[1]]
#> [1] "1"
#> 
rec_states(P)
#> [1] "2"
trans_states(P)
#> [1] "1"
abs_states(P)
#> [1] "2"
```
