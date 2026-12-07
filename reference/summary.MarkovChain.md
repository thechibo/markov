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
Classes contain history labels. The print method displays this
information and returns `x` invisibly.

## See also

[`mc_classes()`](https://thechibo.github.io/markov/reference/mc_classes.md),
[`get_histories()`](https://thechibo.github.io/markov/reference/state_names.md)

## Examples

``` r
x <- MarkovChain(c(1, 0), rbind(c(0.7, 0.3), c(0, 1)))
summary(x)
#> Markov Chain Summary
#>   Order: 1 
#>   States: 1, 2 
#>   Recurrent classes: 1 
#>   Transient classes: 1 
```
