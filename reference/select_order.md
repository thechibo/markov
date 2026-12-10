# Select the Order of a Markov Chain

Compare conditional maximum likelihood fits for a finite,
time-homogeneous Markov chain by AIC or BIC.

## Usage

``` r
select_order(
  x,
  max_order = 3L,
  criterion = c("BIC", "AIC"),
  start = NULL,
  states = NULL
)
```

## Arguments

- x:

  Observed paths in the formats accepted by
  [`fit()`](https://thechibo.github.io/markov/reference/fit.md). Paths
  may have different lengths.

- max_order:

  A single nonnegative integer. Compare orders zero through `max_order`.
  Order zero models independent observations with a common distribution.

- criterion:

  The information criterion to minimize, `"BIC"` (default) or `"AIC"`.

- start:

  A single positive integer giving the first observation scored in each
  path. Defaults to `max_order + 1` and must be greater than
  `max_order`. Paths ending before `start` supply no outcomes.

- states:

  Optional common alphabet, as in
  [`fit()`](https://thechibo.github.io/markov/reference/fit.md). By
  default, use all states observed in `x`, including those before
  `start`. Labels cannot contain `-` when comparing orders greater than
  one.

## Value

A list with `order` (the selected order, choosing the smallest order in
a tie), `criterion`, `start`, `nobs` (the number of scored outcomes),
and `scores` (a data frame with columns `order`, `logLik`, `df`, `AIC`,
and `BIC`, in ascending order).

## Details

Every candidate uses the same outcomes, from `start` onward in each
path. For order \\r\\, estimate next-state probabilities by dividing
counts of observed history-outcome pairs by the corresponding history
counts. Sum the log probabilities weighted by the pair counts. An
unobserved pair contributes zero, so scoring also works when some
histories have no observed departures. The fit uses no initial
distribution and does not join separate paths.

With \\s\\ states and \\N\\ scored outcomes, the full conditional model
has \\d=s^r(s-1)\\ parameters, including for order zero. AIC is
\\-2\ell+2d\\ and BIC is \\-2\ell+d\log(N)\\, where \\\ell\\ is the
maximized conditional log-likelihood. These use the full model
dimensions of Tong (1975) and Katz (1981), including unobserved
histories. The calculation requires at least one scored outcome across
all paths.

## References

Tong, H. (1975). Determination of the order of a Markov chain by
Akaike's information criterion. *Journal of Applied Probability*, 12(3),
488–497. [doi:10.2307/3212863](https://doi.org/10.2307/3212863) .

Katz, R. W. (1981). On some criteria for estimating the order of a
Markov chain. *Technometrics*, 23(3), 243–249.
[doi:10.2307/1267787](https://doi.org/10.2307/1267787) .

Schwarz, G. (1978). Estimating the dimension of a model. *The Annals of
Statistics*, 6(2), 461–464.
[doi:10.1214/aos/1176344136](https://doi.org/10.1214/aos/1176344136) .

## See also

[logLik.MarkovChain](https://thechibo.github.io/markov/reference/logLik.MarkovChain.md),
[`fit()`](https://thechibo.github.io/markov/reference/fit.md),
[`trans_counts()`](https://thechibo.github.io/markov/reference/trans_counts.md)

## Examples

``` r
path <- rep(c("a", "a", "b", "b"), 20)
result <- select_order(path, max_order = 3)
result$order
#> [1] 2
result$scores
#>   order    logLik df      AIC       BIC
#> 1     0 -53.36584  1 108.7317 111.07548
#> 2     1 -53.35951  2 110.7190 115.40663
#> 3     2   0.00000  4   8.0000  17.37522
#> 4     3   0.00000  8  16.0000  34.75044
```
