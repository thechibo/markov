# Test Geometric Sojourn Times

Test whether consecutive runs in a selected state agree with the
geometric law implied by a time-homogeneous first-order Markov chain.

## Usage

``` r
test_sojourn(x, state, R = 999L)
```

## Arguments

- x:

  An observed trajectory, a matrix with one independent trajectory per
  row, or a list of independent trajectories of possibly unequal
  lengths, as in
  [`fit()`](https://thechibo.github.io/markov/reference/fit.md).
  Observations must be equally spaced and states must be non-missing.

- state:

  A single observed state label. At least two observed exits from this
  state are required.

- R:

  A single positive integer giving the number of bootstrap replicates.
  Use [`set.seed()`](https://rdrr.io/r/base/Random.html) before calling
  for reproducibility.

## Value

An object of class `htest` containing the statistic, the bootstrap
replicate count as `parameter`, the p-value, the fitted exit probability
as `estimate`, the method and data names, and the tested `state`. `nobs`
counts runs with at least one observed transition and `n_exits` counts
observed exits.

## Details

A sojourn is a run of consecutive observations in the same state within
one trajectory. Under the null, the chance of leaving the state at the
next step is a constant \\p=1-P\_{ii}\\. The duration \\D\\ counts
observations starting at 1 and has CDF \\F_p(d)=1-(1-p)^d\\.

The initial run is measured from the first observation. Under the
geometric null, the remaining duration has the same law as a new run.
The final run is right-censored because its exit is unobserved. A
terminal run of observed length \\c\\ contributes \\c-1\\ observed stay
transitions. The fitted exit probability is the number of observed exits
divided by the number of observed stay and exit transitions from the
selected state.

At each observed at-risk age \\d\\, the empirical survivor function
multiplies the preceding survivor probability by \\1-e_d/r_d\\, where
\\e_d\\ counts exits and \\r_d\\ counts runs with an observed stay or
exit at age \\d\\. The Kolmogorov–Smirnov discrepancy is the maximum
absolute gap between the corresponding empirical CDF and the fitted
geometric CDF over those ages, scaled by the square root of the number
of runs with at least one observed transition. Use
[`sojourn_summary()`](https://thechibo.github.io/markov/reference/sojourn_summary.md)
to inspect the runs, risk sets, and survivor probabilities used to
calculate the observed discrepancy.

This adapts the discrete empirical-CDF bootstrap of Henze (1996) and the
sojourn test of Campillo et al. (2014, Section 4.1 and the parametric
bootstrap appendix). The bootstrap simulates whole paths from the fitted
chain with the original starting states and lengths. It re-estimates the
exit probability and recomputes the discrepancy with the same censoring
rules in each replicate. As in
[`fit()`](https://thechibo.github.io/markov/reference/fit.md), a state
seen only at path ends is treated as absorbing in the simulator.
Replicates with no observed exit have discrepancy zero, including
replicates with no observed transitions from the selected state. If
\\b\\ of the \\R\\ bootstrap discrepancies are at least as large as the
observed one, the approximate p-value is \\(b+1)/(R+1)\\. The test
assesses duration fit in one state under the first-order model.

## References

Henze, N. (1996). Empirical-distribution-function goodness-of-fit tests
for discrete models. *The Canadian Journal of Statistics*, 24(1), 81–93.
[doi:10.2307/3315691](https://doi.org/10.2307/3315691) .

Campillo, F., Herve, D., Raherinirina, A., and Rakotozafy, R. (2014).
Markov analysis of land use dynamics: A case study in Madagascar. *Revue
Africaine de Recherche en Informatique et Mathematiques Appliquees*, 17,
1–22. [doi:10.46298/arima.1964](https://doi.org/10.46298/arima.1964) .

## See also

[`sojourn_summary()`](https://thechibo.github.io/markov/reference/sojourn_summary.md),
[`test_order()`](https://thechibo.github.io/markov/reference/test_order.md),
[`fit()`](https://thechibo.github.io/markov/reference/fit.md),
[`sim()`](https://thechibo.github.io/markov/reference/sim.md)

## Examples

``` r
paths <- list(c("a", "a", "b", "a", "b"),
              c("b", "a", "a", "a", "b", "a", "a"))
sojourn_summary(paths, state = "a")$curve
#>   age at_risk exits empirical_survivor fitted_survivor
#> 1   1       4     1              0.750       0.5714286
#> 2   2       2     1              0.375       0.3265306
#> 3   3       1     1              0.000       0.1865889
set.seed(42)
test_sojourn(paths, state = "a", R = 49)
#> 
#>  Geometric sojourn goodness-of-fit test (parametric bootstrap)
#> 
#> data:  paths (state ‘a’)
#> D = 0.37318, R = 49, p-value = 0.52
#> sample estimates:
#> exit probability 
#>        0.4285714 
#> 
```
