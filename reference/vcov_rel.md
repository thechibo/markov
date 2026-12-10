# Asymptotic Variance of Reliability

Compute the pointwise asymptotic variance of the plug-in reliability
estimator for an irreducible finite-state Markov chain, treating the
initial distribution as fixed.

## Usage

``` r
vcov_rel(x, time, up)
```

## Arguments

- x:

  An object of class `MarkovChain`.

- time:

  A single nonnegative integer giving the discrete time point. Values
  must be less than `.Machine$integer.max`; missing and infinite values
  are not allowed.

- up:

  Integer-valued numeric vector of state positions or character vector
  of state names giving the operational states. Missing values are not
  allowed. Duplicates are ignored; empty and full state sets are valid.
  States are used in their order in `x`. In a higher-order chain,
  positions and names refer to histories.

## Value

A numeric scalar containing the variance in the \\\sqrt{n}\\ limit of
the reliability estimator. Divide by the number of observed transitions
\\n\\ to approximate the variance of the estimator itself. This is a
pointwise variance, not a joint covariance across times.

## Details

Proposition 10, Equation (52), of Gavrilopoulos, Trevezas, and Votsi
(2026) gives the variance as \\D_t \Sigma_U D_t^{\mathsf T}\\, where
\$\$D_t = \sum\_{i=0}^{t-1} (a_U Q^i) \otimes
(Q^{t-1-i}\mathbf{1}\_r)^{\mathsf T}.\$\$ Here \\Q=P\_{UU}\\ and
\\\Sigma_U\\ selects the operational-transition coordinates from the
full-chain transition covariance in row-wise order. The derivative is
assembled from the operational transition powers. Each derivative row is
extended by zeros for failed destinations and centered before applying
its full-chain multinomial covariance factor. The operational block
keeps its original transition probabilities. At time zero the derivative
and variance are zero.

## References

Gavrilopoulos, G., Trevezas, S., and Votsi, I. (2026). *Matrix
asymptotic calculus for plug-in maximum likelihood estimators in finite
Markov chains*. arXiv preprint arXiv:2607.17161v2.
<https://arxiv.org/abs/2607.17161v2>.

## See also

[`rel()`](https://thechibo.github.io/markov/reference/rel.md),
[`vcov_rel_sl()`](https://thechibo.github.io/markov/reference/vcov_rel_sl.md),
[`vcov_p()`](https://thechibo.github.io/markov/reference/vcov_p.md)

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
