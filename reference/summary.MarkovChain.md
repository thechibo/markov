# Summarize a Markov Chain

Summarize a Markov Chain

## Usage

``` r
# S3 method for class 'MarkovChain'
summary(object, ...)

# S3 method for class 'summary.MarkovChain'
print(x, ...)
```

## Arguments

- object:

  A
  [`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md)
  object.

- ...:

  Additional arguments. Currently unused.

- x:

  A summary returned by
  [`summary()`](https://rdrr.io/r/base/summary.html) for a Markov chain.

## Value

[`summary()`](https://rdrr.io/r/base/summary.html) returns a list of
class `summary.MarkovChain` with `order`, original `states`,
`histories`, and lists of `recurrent_classes` and `transient_classes`.
Classes contain history labels. The logical `stationary_start` indicates
whether the initial distribution is stationary under the transition law.
The print method displays this information and returns `x` invisibly.

## Details

The initial distribution \\a\\ is treated as stationary if every entry
of \\aP - a\\ is within `1e-12` of zero. For models of order greater
than one, the calculation uses the distribution on histories. This
checks stationarity under the supplied transition law. To assess time
homogeneity in aligned observations, use
[`test_const()`](https://thechibo.github.io/markov/reference/test_const.md).

## References

Norris, J. R. (1997). *Markov Chains*. Cambridge University Press,
Sections 1.2, 1.5 and 1.7.
[doi:10.1017/CBO9780511810633](https://doi.org/10.1017/CBO9780511810633)
.

## See also

[`mc_classes()`](https://thechibo.github.io/markov/reference/mc_classes.md),
[`get_histories()`](https://thechibo.github.io/markov/reference/state_names.md)

## Examples

``` r
x <- MarkovChain(c(1, 0), rbind(c(0.7, 0.3), c(0, 1)))
#> State names were missing from the vector. Assigned sequential names starting at 1.
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
summary(x)
#> Markov Chain Summary
#>   Order: 1 
#>   States: 1, 2 
#>   Recurrent classes: 1 
#>   Transient classes: 1 
#>   Stationary initial distribution: no 
```
