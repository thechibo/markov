# Test Specified Markov Transition Probabilities

Test one or more specified transition probabilities jointly using
Anderson and Goodman's (1957) Pearson chi-squared test.

## Usage

``` r
test_prob(x, ij = NULL, p0)
```

## Arguments

- x:

  An indexed
  [`path()`](https://thechibo.github.io/markov/reference/path.md), an
  aligned
  [`paths()`](https://thechibo.github.io/markov/reference/paths.md)
  collection, a univariate
  [`stats::ts()`](https://rdrr.io/r/stats/ts.html) series, an atomic
  vector or factor of states in time order, or an atomic matrix with one
  independent trajectory per row and common observation times in
  columns. Vectors and matrix rows require at least two observations.
  With a matrix null, `x` can also be a list of independent paths of
  different lengths, as in
  [`fit()`](https://thechibo.github.io/markov/reference/fit.md). Missing
  state observations are excluded from the accepted input formats.

- ij:

  An atomic vector or factor of length two, with no dimensions or
  missing values. Its first entry is the source state and its second is
  the destination state. Both must occur in `x`. Entries are state
  values, not positions in the state space. Equal entries test a
  self-transition. Omit `ij` when supplying a matrix in `p0`.

- p0:

  A finite numeric probability in \\\[0,1\]\\ for `ij`, or a square
  numeric matrix with matching, unique state names on its rows and
  columns, including every state observed in `x`. Use `NA` to leave a
  matrix entry unspecified. Fully specified rows must sum to one.
  Specified entries in a partial row must sum to at most one. Row sums
  allow rounding error of up to \\10^{-12}\\.

## Value

An object of class `htest`, printed using the standard R test format,
with `statistic` (named `X-squared`), `parameter` (degrees of freedom),
`p.value`, `method`, and `data.name`. For a matrix null, `observed` and
`expected` are lists of category counts named by departure state. The
pooled category is labeled `other`, with a suffix if the name duplicates
a specified destination. For a scalar null, those counts are two-element
vectors named `to_j` and `other`, and the result also contains
`estimate`, `null.value`, and `alternative`.

## Details

Section 3.1 (pp. 96–97) of Anderson and Goodman (1957) derives tests for
specified transition probabilities from their multinomial asymptotic
law. Each specified destination forms a category. Unspecified
destinations in a tested row are pooled in one other category with the
remaining null probability. All-`NA` rows are omitted. For each category
\\j\\ in row \\i\\, the expectation is \\E\_{ij}=N_i p\_{0,ij}\\, where
\\N_i\\ is the number of departures from state \\i\\. Equation (3.1)
gives the row statistic as the sum of \\(O\_{ij}-E\_{ij})^2/E\_{ij}\\
over positive expectations. Add the row statistics and their degrees of
freedom for one joint test. A sampled row contributes one fewer degree
of freedom than its number of positive-probability categories. With a
fully specified positive matrix on \\m\\ states and departures from
every state, this is \\m(m-1)\\ degrees of freedom. The test uses no
continuity correction.

Rows with no observed departures contribute zero to the statistic and
its degrees of freedom. At least one tested row must have observed
departures. Any observed count in a zero-probability category yields an
infinite statistic and p-value zero. If the tested rows have zero
degrees of freedom and agree with the null, the statistic is zero and
the p-value is one.

The model is a time-homogeneous, first-order finite Markov chain. For a
single long trajectory, the approximation requires adequate visits to
the source state, as under the ergodic setting discussed in Section 5.
Counts are pooled across independent paths with a common transition
matrix, excluding each path's final observation from departures. For
fixed common path lengths, Section 3.1 uses an increasing number of
independent paths. The chi-squared calibration warns when a positive
expected count in a nondeterministic row is below five.

## References

Anderson, T. W., and Goodman, L. A. (1957). Statistical Inference about
Markov Chains. *The Annals of Mathematical Statistics*, 28(1), 89–110.
[doi:10.1214/aoms/1177707039](https://doi.org/10.1214/aoms/1177707039) .
See Section 3.1 for specified-probability tests and Section 5 for a
single long chain.

## See also

[`fit()`](https://thechibo.github.io/markov/reference/fit.md),
[`stats::chisq.test()`](https://rdrr.io/r/stats/chisq.test.html),
[`stats::prop.test()`](https://rdrr.io/r/stats/prop.test.html)

## Examples

``` r
x <- rep(c("a", "a", "b", "a", "b", "b"), 20)
test_prob(x, ij = c("a", "b"), p0 = 0.5)
#> 
#>  Anderson-Goodman test of a transition probability
#> 
#> data:  x
#> X-squared = 6.6667, df = 1, p-value = 0.009823
#> alternative hypothesis: true p[a, b] is not equal to 0.5
#> sample estimates:
#>   p[a, b] 
#> 0.6666667 
#> 

states <- c("a", "b", "c")
x <- rep(c("a", "b", "b", "c", "c", "a"), 30)
P0 <- matrix(1 / 3, 3, 3, dimnames = list(states, states))
test_prob(x, p0 = P0)
#> 
#>  Anderson-Goodman joint test of transition probabilities
#> 
#> data:  x
#> X-squared = 89.525, df = 6, p-value < 2.2e-16
#> 
P0["a", c("a", "c")] <- NA
P0["c", ] <- NA
test_prob(x, p0 = P0)
#> 
#>  Anderson-Goodman joint test of transition probabilities
#> 
#> data:  x
#> X-squared = 38.144, df = 3, p-value = 2.635e-08
#> 
```
