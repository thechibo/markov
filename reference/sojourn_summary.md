# Summarize Sojourn Times in a Markov Chain

Compare observed runs in one state with the fitted geometric law of a
time-homogeneous first-order Markov chain.

## Usage

``` r
sojourn_summary(x, state)
```

## Arguments

- x:

  An observed trajectory, a matrix with one independent trajectory per
  row, or a list of independent trajectories of possibly unequal
  lengths, as in
  [`fit()`](https://thechibo.github.io/markov/reference/fit.md).
  Observations must be equally spaced and states must be non-missing.

- state:

  A single observed state label.

## Value

A list with `state`, the selected state label, `exit_prob`, the fitted
exit probability, and two data frames.

- `runs` has one row per observed run in path order. `path` is the input
  path index, and `start` and `end` are the first and last observation
  positions within that path, starting at one. `duration` counts
  observed states in the run. `exit_observed` flags runs with an
  observed exit, and `destination` gives the next state label or `NA`
  for a right-censored run.

- `curve` has one row per age with a nonempty risk set. Its columns are
  `age`, `at_risk`, `exits`, `empirical_survivor`, and
  `fitted_survivor`. When stays are observed and there are zero exits,
  `exit_prob` is zero and both survivor curves equal one. When the
  selected state has no observed departures or stays, `exit_prob` is
  `NA` and `curve` is empty.

## Details

A run starts at the first observation in the selected state or when a
path enters that state. Its observed duration counts observations in the
run. An initial run is measured from the first observation. Under the
geometric law, the remaining duration has the same distribution as a new
run. A final run of observed length \\c\\ is right-censored and
contributes \\c-1\\ observed stays. A run with an observed exit at age
\\d\\ contributes \\d-1\\ stays and one exit.

The fitted exit probability \\p\\ is the number of observed exits
divided by all observed transitions from the selected state. At age
\\d\\, the risk set contains runs with an observed stay or exit at that
age. The empirical survivor probability \\\Pr(D \> d)\\ is the
product-limit estimate of Kaplan and Meier (1958), obtained by
multiplying the previous survivor probability by one minus the fraction
of that risk set that exits. The fitted survivor probability is
\\(1-p)^d\\.

[`test_sojourn()`](https://thechibo.github.io/markov/reference/test_sojourn.md)
uses the same fitted and empirical curves to compute its discrepancy
statistic and obtains a p-value by parametric bootstrap. The summary
also describes states with fewer than two observed exits.

## References

Kaplan, E. L., and Meier, P. (1958). Nonparametric estimation from
incomplete observations. *Journal of the American Statistical
Association*, 53(282), 457–481.
[doi:10.1080/01621459.1958.10501452](https://doi.org/10.1080/01621459.1958.10501452)
.

## See also

[`test_sojourn()`](https://thechibo.github.io/markov/reference/test_sojourn.md),
[`fit()`](https://thechibo.github.io/markov/reference/fit.md)

## Examples

``` r
paths <- list(c("a", "a", "b", "a", "b"),
              c("b", "a", "a", "a", "b", "a", "a"))
durations <- sojourn_summary(paths, state = "a")
durations$runs
#>   path start end duration exit_observed destination
#> 1    1     1   2        2          TRUE           b
#> 2    1     4   4        1          TRUE           b
#> 3    2     2   4        3          TRUE           b
#> 4    2     6   7        2         FALSE        <NA>
durations$curve
#>   age at_risk exits empirical_survivor fitted_survivor
#> 1   1       4     1              0.750       0.5714286
#> 2   2       2     1              0.375       0.3265306
#> 3   3       1     1              0.000       0.1865889
```
