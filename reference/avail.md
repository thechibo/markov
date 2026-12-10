# Instantaneous Availability of a Markov Chain

Compute the discrete-time availability function of a system whose
degradation/repair dynamics are modeled by a finite-state Markov chain.
Availability at time \\t\\ is defined as \$\$ A(t) = \Pr\\ X_t \in
\mathcal{U} \\ \$\$ where \\X_t\\ is the state of the chain at time
\\t\\ and \\\mathcal{U}\\ is the set of *up* (operational) states.

## Usage

``` r
avail(x, time, up, initial = NULL)
```

## Arguments

- x:

  A `MarkovChain`, `StochMat`, or square transition matrix.

- time:

  A nonempty vector of integer-valued times between zero and
  `.Machine$integer.max`, inclusive. The order and duplicates are
  preserved.

- up:

  Integer-valued numeric vector of state positions or character vector
  of state names giving the operational states. Missing values are not
  allowed. Duplicates are ignored. Empty and full state sets are valid.
  In a higher-order chain, positions and names refer to histories.

- initial:

  A probability vector, required when `x` is a transition matrix.
  Unnamed values follow the row order of `x`. Named values are matched
  by state name. A `MarkovChain` supplies its initial distribution.

## Value

A numeric vector of the same length as `time`, where the \\j\\-th
element is the probability that the system is available (in an up state)
at `time[j]`.

## Details

For each time \\t\\, the function computes \$\$ A(t) = a P^t
\mathbf{1}\_{\mathcal{U}}, \$\$ where \\a\\ is the initial distribution,
\\P\\ is the transition matrix, and \\\mathbf{1}\_{\mathcal{U}}\\ is the
indicator vector of the operational states.

At time zero the result is the initial probability of the operational
set. The state probability vector advances by matrix squaring across
gaps and by a single matrix-vector product at consecutive times.

## References

Gavrilopoulos, G., Trevezas, S., and Votsi, I. (2026). *Matrix
asymptotic calculus for plug-in maximum likelihood estimators in finite
Markov chains*. arXiv preprint arXiv:2607.17161v2.
<https://arxiv.org/abs/2607.17161v2>.

## See also

[`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md),
[`state_prob()`](https://thechibo.github.io/markov/reference/state_prob.md),
[`vcov_avail()`](https://thechibo.github.io/markov/reference/vcov_avail.md)

## Examples

``` r
P <- matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE)
x <- MarkovChain(c(0.4, 0.6), P)
#> State names were missing from the vector. Assigned sequential names starting at 1.
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
avail(x, time = 0:3, up = 1L)
#> [1] 0.400 0.500 0.550 0.575
```
