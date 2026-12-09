# Test Constancy of Markov Transition Probabilities across Time

Test whether independent Markov trajectories share a transition matrix
that is constant across observation times, using the Pearson test in
Section 3.2 of Anderson and Goodman (1957), Equation (3.8).

## Usage

``` r
test_const(x, ij = NULL)
```

## Arguments

- x:

  An atomic matrix with one independent trajectory per row and common
  observation times in columns, an aligned
  [`paths()`](https://thechibo.github.io/markov/reference/paths.md)
  collection, or a list of indexed
  [`path()`](https://thechibo.github.io/markov/reference/path.md)
  objects or univariate `ts` series on a shared grid. Supply at least
  two paths with three observations each. Missing values are rejected.

- ij:

  State values identifying the transitions to test. Supply a length-two
  vector or factor for a single transition, or a two-column matrix with
  one distinct transition per row. The first value is the source and the
  second is the destination. The default `NULL` tests the entire
  transition matrix.

## Value

An object of class `htest`, with components `statistic` (named
`X-squared`), `parameter` (degrees of freedom), `p.value`, `method`, and
`data.name`. When `ij = NULL`, `estimate` is the pooled transition
matrix, and `observed` and `expected` are arrays indexed by source
state, destination state, and transition time. Indexed paths use
destination steps or original observation times as the labels. With
`ij`, these three components are named lists by source state. Each
estimate is a vector of pooled category probabilities, and each count
matrix has categories in rows and transition times in columns. The
pooled category is labeled `other`, with a suffix if needed to keep
names unique. State order is first appearance when reading paths row by
row.

## Details

Write \\T = \mathrm{ncol}(x)-1\\ for the number of transition times and
\\m\\ for the number of observed states. Let \\N\_{ij}(t)\\ count paths
making transition \\i\to j\\ at time \\t\\, and let \\N_i(t-1)=\sum_j
N\_{ij}(t)\\. Under the null, the pooled estimate is \$\$\widehat
p\_{ij} = \frac{\sum_t N\_{ij}(t)}{\sum_t N_i(t-1)}.\$\$ The statistic
is \$\$X^2 = \sum\_{i,j,t} \frac{(N\_{ij}(t)-N_i(t-1)\widehat
p\_{ij})^2} {N_i(t-1)\widehat p\_{ij}}.\$\$ If `ij` specifies only some
destinations for a source state, pool the remaining destinations into an
`other` category and apply Equation (3.6) to the resulting table.
Sources absent from `ij` are omitted. For a tested source with \\k_i\\
categories, the test adds \\(k_i-1)(T-1)\\ degrees of freedom. This
gives \\T-1\\ for a single transition and \\m(m-1)(T-1)\\ for the full
matrix. The alternative allows a different distribution for the tested
categories at each time. Paths must be independent, with dependence
allowed within each path. The approximation is for increasing numbers of
paths with fixed \\m\\ and \\T\\, positive transition probabilities, and
growing origin counts at every transition time.

This implementation requires at least two observed states, a positive
origin count at each transition time for every tested source, and
positive pooled counts for every tested category, including a pooled
`other` category when present. Empty margins cause an error. A warning
is issued when any expected cell count is below five. No continuity
correction is applied. Reject at a chosen significance level when the
p-value is below that level. This tests time homogeneity, not equality
of the initial and stationary distributions.

## References

Anderson, T. W., and Goodman, L. A. (1957). Statistical Inference about
Markov Chains. *The Annals of Mathematical Statistics*, 28(1), 89–110.
[doi:10.1214/aoms/1177707039](https://doi.org/10.1214/aoms/1177707039) .
Section 3.2, especially Equations (3.6) and (3.8).

## See also

[`test_prob()`](https://thechibo.github.io/markov/reference/test_prob.md),
[`fit()`](https://thechibo.github.io/markov/reference/fit.md),
[`stats::chisq.test()`](https://rdrr.io/r/stats/chisq.test.html)

## Examples

``` r
# Repeated copies of all binary paths of length three.
paths <- as.matrix(expand.grid(start = c("a", "b"),
                              middle = c("a", "b"), end = c("a", "b")))
x <- paths[rep(seq_len(nrow(paths)), each = 10), ]
test_const(x)
#> 
#>  Anderson-Goodman test of constant transition probabilities
#> 
#> data:  x
#> X-squared = 0, df = 2, p-value = 1
#> sample estimates:
#>     to
#> from   a   b
#>    a 0.5 0.5
#>    b 0.5 0.5
#> 
test_const(x, ij = c("a", "b"))
#> 
#>  Anderson-Goodman test of constant transition probabilities
#> 
#> data:  x
#> X-squared = 0, df = 1, p-value = 1
#> sample estimates:
#> $a
#>     b other 
#>   0.5   0.5 
#> 
#> 
test_const(x, ij = rbind(c("a", "b"), c("b", "b")))
#> 
#>  Anderson-Goodman test of constant transition probabilities
#> 
#> data:  x
#> X-squared = 0, df = 2, p-value = 1
#> sample estimates:
#> $a
#>     b other 
#>   0.5   0.5 
#> 
#> $b
#>     b other 
#>   0.5   0.5 
#> 
#> 
```
