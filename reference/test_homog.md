# Test Homogeneity of Markov Transition Probabilities across Groups

Test whether independent groups share the same transition probabilities
for a specified Markov order.

## Usage

``` r
test_homog(
  x,
  order = 1L,
  ij = NULL,
  states = NULL,
  method = c("pearson", "lr")
)
```

## Arguments

- x:

  A list with at least two independent groups. Each group can be one
  path, a matrix with one independent path per row, or a list of
  independent paths of different lengths, as in
  [`fit()`](https://thechibo.github.io/markov/reference/fit.md). All
  groups must use the same state type. Paths with at most `order`
  observations contribute no transitions.

- order:

  A single positive integer giving the common Markov order.

- ij:

  An optional pair or two-column matrix of distinct pairs, as in
  [`test_const()`](https://thechibo.github.io/markov/reference/test_const.md).
  The first column gives departure states (order one) or encoded
  histories such as `"a-b"` (higher orders). The second gives original
  destination states. Use `NULL` to test every transition.

- states:

  Optional common state alphabet, as in
  [`fit()`](https://thechibo.github.io/markov/reference/fit.md).
  Defaults to the states observed across all groups. At least two states
  are required. State labels cannot contain `-` for higher orders.

- method:

  `"pearson"` (default) for Pearson's chi-squared test or `"lr"` for the
  likelihood-ratio test.

## Value

An `htest` object with the statistic, degrees of freedom, and p-value.
The `estimate`, `observed`, and `expected` components are named lists
indexed by departure history. For each history, `estimate` gives the
pooled destination probabilities, and the count matrices have
destination categories in rows and groups in columns. The pooled
category is labeled `other`, with a suffix if needed for uniqueness.

## Details

Under the null, groups share the distribution of the next state given
the departure history. The test conditions on the first `order`
observations of each path and pools transitions within each group. If
only some destinations for a history are tested, the other destinations
are pooled into one category.

Let \\N\_{hgj}\\ denote counts for departure history \\h\\, group \\g\\,
and destination category \\j\\. The pooled null gives \\E\_{hgj} =
N\_{hg+} N\_{h+j} / N\_{h++}\\. Pearson's statistic sums \\(N\_{hgj} -
E\_{hgj})^2/E\_{hgj}\\ (Anderson and Goodman, 1957, Equation 3.25). The
likelihood-ratio statistic sums \\2N\_{hgj}\log(N\_{hgj}/E\_{hgj})\\
over positive observed counts. With \\s\\ groups and \\k_h\\ tested
categories for a history, that history contributes \\(s-1)(k_h-1)\\
degrees of freedom. The full test has \\m^r(s-1)(m-1)\\ degrees of
freedom for \\m\\ states and order \\r\\. No continuity correction is
used.

Both statistics use an asymptotic chi-squared distribution. The
full-support calibration requires departures from every tested history
in each group and a positive pooled count for every tested category. An
empty margin produces an error and expected counts below five trigger a
warning. The approximation requires adequate counts from many
independent paths or long positively regular chains.

## References

Anderson, T. W., and Goodman, L. A. (1957). Statistical inference about
Markov chains. *The Annals of Mathematical Statistics*, 28(1), 89–110.
[doi:10.1214/aoms/1177707039](https://doi.org/10.1214/aoms/1177707039) .
See Section 3.4, p. 103.

## See also

[`test_const()`](https://thechibo.github.io/markov/reference/test_const.md),
[`test_prob()`](https://thechibo.github.io/markov/reference/test_prob.md),
[`test_order()`](https://thechibo.github.io/markov/reference/test_order.md)

## Examples

``` r
paths <- as.matrix(expand.grid(from = c("a", "b"), to = c("a", "b")))
groups <- list(control = paths[rep(1:4, c(25, 15, 15, 25)), ],
               treatment = paths[rep(1:4, c(15, 25, 25, 15)), ])
test_homog(groups)
#> 
#>  Anderson-Goodman Pearson test of transition homogeneity across groups
#> 
#> data:  groups
#> X-squared = 10, df = 2, p-value = 0.006738
#> sample estimates:
#> $a
#>   a   b 
#> 0.5 0.5 
#> 
#> $b
#>   a   b 
#> 0.5 0.5 
#> 
#> 
test_homog(groups, ij = c("a", "b"), method = "lr")
#> 
#>  Anderson-Goodman likelihood-ratio test of transition homogeneity across
#>  groups
#> 
#> data:  groups
#> G-squared = 5.0534, df = 1, p-value = 0.02458
#> sample estimates:
#> $a
#>     b other 
#>   0.5   0.5 
#> 
#> 
```
