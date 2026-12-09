# Forecast State Occupancy

Forecast State Occupancy

## Usage

``` r
state_prob(x, time, initial = NULL, type = c("state", "history"))
```

## Arguments

- x:

  A valid
  [`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md)
  or
  [`StochMat()`](https://thechibo.github.io/markov/reference/StochMat.md)
  object.

- time:

  A nonempty vector of nonnegative integer steps less than
  `.Machine$integer.max`. Step zero is the starting state or the last
  observation of the starting history. Step one is the next observation.

- initial:

  A single state name for a first-order chain, a single history name for
  a higher-order chain, or a numeric probability vector over all states
  or histories, respectively. State and history names are
  case-sensitive. Named probabilities are matched to labels, and unnamed
  probabilities follow transition matrix order. The default uses the
  initial distribution of a `MarkovChain` or uniform probabilities over
  the rows of a `StochMat`.

- type:

  Output columns. Use `"state"` (default) for original states or
  `"history"` for transition matrix histories. The two outputs coincide
  for first-order chains.

## Value

A numeric matrix with one row per requested time, in input order
including duplicates. Columns follow
[`get_state_names()`](https://thechibo.github.io/markov/reference/state_names.md)
for original states and
[`get_histories()`](https://thechibo.github.io/markov/reference/state_names.md)
for histories.

## Details

For initial row vector \\a\\, the distribution at time \\t\\ is \\a
P^t\\. Successive distributions are propagated in time order, using
repeated squaring across gaps.

For a higher-order chain, this calculation gives a probability for each
history. The original-state probability sums the probabilities of all
histories ending in that state. This also applies at step zero. Use
[`predict.MarkovChain()`](https://thechibo.github.io/markov/reference/predict.MarkovChain.md)
to forecast directly from an observed path. To supply a history name,
join the last \\k\\ observations from oldest to most recent with `"-"`,
where \\k\\ is the model order.

A `StochMat` carrying the order metadata of a higher-order chain follows
the same rules. A standalone matrix without order metadata treats each
row label as a state. Use `type = "history"` to recover the transition
matrix columns returned by earlier versions for higher-order chains.

## References

Grinstead, C. M., and Snell, J. L. (1997). *Introduction to
Probability*, 2nd revised edition. American Mathematical Society.
<https://chance.dartmouth.edu/teaching_aids/books_articles/probability_book/pdf.html>

## See also

[`ci_state_prob()`](https://thechibo.github.io/markov/reference/ci_state_prob.md),
[`visits_mean()`](https://thechibo.github.io/markov/reference/visits_mean.md),
[`stat()`](https://thechibo.github.io/markov/reference/stat.md),
[`sim()`](https://thechibo.github.io/markov/reference/sim.md),
[`plot_fit()`](https://thechibo.github.io/markov/reference/plot_fit.md)

## Examples

``` r
P <- StochMat(matrix(c(0.75, 0.25, 0.5, 0.5), 2, byrow = TRUE))
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
state_prob(P, time = 0:5, initial = "1")
#>           1         2
#> 0 1.0000000 0.0000000
#> 1 0.7500000 0.2500000
#> 2 0.6875000 0.3125000
#> 3 0.6718750 0.3281250
#> 4 0.6679688 0.3320312
#> 5 0.6669922 0.3330078

histories <- c("a-a", "a-b", "b-a", "b-b")
P2 <- matrix(c(0.7, 0.3, 0, 0,
               0, 0, 0.6, 0.4,
               0.2, 0.8, 0, 0,
               0, 0, 0.3, 0.7),
             nrow = 4, byrow = TRUE, dimnames = list(histories, histories))
chain <- MarkovChain(setNames(c(1, 0, 0, 0), histories), P2, order = 2)
path <- c("b", "a", "a", "b")
recent <- paste(tail(path, 2), collapse = "-")
state_prob(chain, time = 0:3, initial = recent)
#>      a    b
#> 0 0.00 1.00
#> 1 0.60 0.40
#> 2 0.24 0.76
#> 3 0.48 0.52
state_prob(chain, time = 0:3, initial = recent, type = "history")
#>     a-a   a-b   b-a   b-b
#> 0 0.000 1.000 0.000 0.000
#> 1 0.000 0.000 0.600 0.400
#> 2 0.120 0.480 0.120 0.280
#> 3 0.108 0.132 0.372 0.388
```
