# Test the Order of a Markov Chain

Test whether a finite, time-homogeneous Markov chain needs a longer
history to model its next-state probabilities. The default compares
order one with order two.

## Usage

``` r
test_order(
  x,
  order = 1L,
  alternative = order + 1,
  method = c("lr", "pearson"),
  states = NULL
)
```

## Arguments

- x:

  Observed paths in the formats accepted by
  [`fit()`](https://thechibo.github.io/markov/reference/fit.md). Paths
  must be independent and may have different lengths. A path with at
  most `alternative` observations contributes no outcomes.

- order:

  A single nonnegative integer giving the null order. Order zero assumes
  independent observations with a common distribution.

- alternative:

  A single integer greater than `order` giving the order of the larger
  model. Defaults to `order + 1`.

- method:

  `"lr"` (default) for the likelihood-ratio test or `"pearson"` for
  Pearson's chi-squared test. Neither uses a continuity correction.

- states:

  Optional common alphabet, as in
  [`fit()`](https://thechibo.github.io/markov/reference/fit.md).
  Defaults to all states observed in `x`. At least two states are
  required. Labels cannot contain `-` when `alternative` is greater than
  one.

## Value

An object of class `htest` with the statistic, degrees of freedom,
p-value, method and data name. The `null.value` component gives the null
order, `order` gives the alternative order, and `nobs` gives the number
of outcomes used by both models.

## Details

Let \\u\\ and \\r\\ be the null and alternative orders, with \\u\<r\\.
Both models condition on the first \\r\\ observations of each path and
use outcomes from position \\r+1\\ onward. Counts are pooled over time
and across paths, without joining paths. For an \\r\\-state history
\\h\\, its suffix \\s\\ of length \\u\\, and outcome \\j\\, the null
expectation is \\E\_{hj}=N\_{h+}N\_{sj}/N\_{s+}\\, using counts from
that common window. If \\u=0\\, all histories share a single suffix.

The statistics from Anderson and Goodman (1957), Section 3.3, are
\\2\sum\_{h,j} N\_{hj}\log(N\_{hj}/E\_{hj})\\ (Equation 3.24) and
\\\sum\_{h,j}(N\_{hj}-E\_{hj})^2/E\_{hj}\\ (Equation 3.21 summed over
suffixes). Zero observed cells contribute zero to the likelihood-ratio
statistic and \\E\_{hj}\\ to Pearson's statistic. Both use an asymptotic
chi-squared distribution with \\(m^r-m^u)(m-1)\\ degrees of freedom for
\\m\\ states.

The full-support calibration requires positive departure counts for all
alternative histories and positive counts for every outcome in each null
history. Empty margins produce an error. An expected count below five
produces a warning. The approximation is for many independent paths with
adequate history counts or a long positively regular chain (Section 5).

## References

Anderson, T. W., and Goodman, L. A. (1957). Statistical inference about
Markov chains. *The Annals of Mathematical Statistics*, 28(1), 89–110.
[doi:10.1214/aoms/1177707039](https://doi.org/10.1214/aoms/1177707039) .

## See also

[`select_order()`](https://thechibo.github.io/markov/reference/select_order.md),
[`test_const()`](https://thechibo.github.io/markov/reference/test_const.md),
[`test_prob()`](https://thechibo.github.io/markov/reference/test_prob.md)

## Examples

``` r
paths <- as.matrix(expand.grid(old = c("a", "b"), recent = c("a", "b")))
paths <- cbind(paths, next_state = paths[, "old"])
paths <- paths[rep(seq_len(nrow(paths)), each = 20), ]
test_order(paths)
#> 
#>  Anderson-Goodman likelihood-ratio test (order 1 vs 2)
#> 
#> data:  paths
#> G-squared = 110.9, df = 2, p-value < 2.2e-16
#> 
test_order(paths, method = "pearson")
#> 
#>  Anderson-Goodman Pearson test (order 1 vs 2)
#> 
#> data:  paths
#> X-squared = 80, df = 2, p-value < 2.2e-16
#> 
```
