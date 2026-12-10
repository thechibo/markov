# Validate a Communicating Class

Checks whether a set of state names forms a communicating class.

## Usage

``` r
is_com_class(P, c)
```

## Arguments

- P:

  A `StochMat` object.

- c:

  A non-empty character or integer vector containing state names.

## Value

`TRUE` if `c` identifies a communicating class; otherwise `FALSE`.
Invalid state names raise an error.

## References

Tarjan, R. (1972). Depth-first search and linear graph algorithms. *SIAM
Journal on Computing*, 1(2), 146–160.
[doi:10.1137/0201010](https://doi.org/10.1137/0201010) .

Norris, J. R. (1997). *Markov Chains*. Cambridge University Press,
Sections 1.2 and 1.5 (class structure and recurrence).
[doi:10.1017/CBO9780511810633](https://doi.org/10.1017/CBO9780511810633)
.

## Examples

``` r
P <- StochMat(matrix(c(0.5, 0.5, 0,
                       0.5, 0.5, 0,
                         0,   0, 1),
                     nrow = 3, byrow = TRUE))
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.

is_com_class(P, c(1L, 3L))
#> [1] FALSE
is_com_class(P, 3L)
#> [1] TRUE
```
