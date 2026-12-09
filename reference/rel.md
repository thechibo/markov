# Reliability of a Markov Chain

Compute the probability that a finite-state Markov chain remains in the
operational states from time zero through the requested time.

## Usage

``` r
rel(x, time, up, initial = NULL)
```

## Arguments

- x:

  A `MarkovChain`, `StochMat`, or square transition matrix.

- time:

  A nonempty nonnegative integer vector of discrete time points. Values
  must be less than `.Machine$integer.max`; missing and infinite values
  are not allowed.

- up:

  Integer-valued numeric vector of state positions or character vector
  of state names giving the operational states. Missing values are not
  allowed. Duplicates are ignored; empty and full state sets are valid.
  States are used in their order in `x`. In a higher-order chain,
  positions and names refer to histories.

- initial:

  A probability vector, required when `x` is a transition matrix.
  Unnamed values follow the row order of `x`. Named values are matched
  by state name. A `MarkovChain` supplies its initial distribution.

## Value

A numeric vector of the same length and order as `time` containing the
reliability probabilities.

## Details

Equation (2.5) of Sadek and Limnios (2002) gives \$\$R(t) = a_U Q^t
\mathbf{1}\_r, \qquad Q = P\_{UU},\$\$ where \\a_U\\ is the initial
distribution restricted to the operational states and \\r\\ is their
number. Neither \\a_U\\ nor \\Q\\ is renormalized. In particular, \\R(0)
= \sum\_{i \in U} a_i\\. Paths that leave `up` and subsequently return
do not contribute to reliability. The calculation advances the vector of
surviving state probabilities between requested times. Matrix powers by
squaring handle gaps, while consecutive times use one matrix-vector
product per step.

## References

Sadek, A., and Limnios, N. (2002). *Asymptotic properties for maximum
likelihood estimators for reliability and failure rates of Markov
chains*. Communications in Statistics - Theory and Methods, 31(10),
1837–1861.
[doi:10.1081/STA-120014916](https://doi.org/10.1081/STA-120014916) .

## See also

[`avail()`](https://thechibo.github.io/markov/reference/avail.md),
[`mttf()`](https://thechibo.github.io/markov/reference/mttf.md),
[`vcov_rel()`](https://thechibo.github.io/markov/reference/vcov_rel.md),
[`vcov_rel_sl()`](https://thechibo.github.io/markov/reference/vcov_rel_sl.md)

## Examples

``` r
P <- matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE)
x <- MarkovChain(c(0.4, 0.6), P)
#> State names were missing from the vector. Assigned sequential names starting at 1.
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
rel(x, time = 0:3, up = 1L)
#> [1] 0.4000 0.3200 0.2560 0.2048
vcov_rel(x, time = 3L, up = 1L)
#> [1] 0.1572864
vcov_rel_sl(x, time = 3L, up = 1L)
#> [1] 0.1572864
```
