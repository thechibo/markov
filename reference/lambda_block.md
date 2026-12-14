# Row-Wise Asymptotic Covariance Block of Transition Probabilities

Computes the \\m \times m\\ covariance block \$\$ \Lambda_i =
\operatorname{diag}(p\_{i\bullet}) - p\_{i\bullet}p\_{i\bullet}^{\mathsf
T}, \$\$ associated with row \\i\\ of a finite-state Markov chain
transition matrix \\P\\. Here, \\p\_{i\bullet} = (p\_{i1}, \ldots,
p\_{im})^{\mathsf T}\\ is the vector of transition probabilities from
state \\i\\.

## Usage

``` r
lambda_block(p, stationary = 1)
```

## Arguments

- p:

  Numeric probability row vector \\p\_{i\bullet}\\. Should be
  non-negative and sum to 1 (row of a row-stochastic transition matrix).

- stationary:

  Stationary probability of the origin state. The default of one returns
  the unscaled multinomial covariance.

## Value

A numeric matrix of dimension \\s \times s\\, where \\s =
\mathrm{length}(p)\\ is the number of states.

## Details

This matrix is the covariance matrix of a single multinomial trial with
category-probability vector \\p\_{i\bullet}\\ when `stationary = 1`. For
a positive stationary probability \\\pi_i\\, it returns \\\Lambda_i /
\pi_i\\, the \\i\\-th diagonal block of the asymptotic covariance matrix
of the empirical transition-probability MLE. A stationary probability
that underflows to zero gives nonfinite entries.

The \\(j,k)\\ entry before stationary scaling is \$\$ \Lambda_i(j,k) =
p\_{ij}\left(\delta\_{jk} - p\_{ik}\right), \qquad j,k = 1,\ldots,m,
\$\$ where \\\delta\_{jk}\\ is the Kronecker delta.

## References

Anderson, T. W., and Goodman, L. A. (1957). Statistical inference about
Markov chains. *The Annals of Mathematical Statistics*, 28(1), 89–110.
[doi:10.1214/aoms/1177707039](https://doi.org/10.1214/aoms/1177707039) .
See Section 5 for one long trajectory.

Gavrilopoulos, G., Trevezas, S., and Votsi, I. (2026). *Matrix
asymptotic calculus for plug-in maximum likelihood estimators in finite
Markov chains*. arXiv preprint arXiv:2607.17161v2.
<https://arxiv.org/abs/2607.17161v2>. See Theorem 1 for the row-wise
transition covariance and Proposition 4 for the matrix differential and
Kronecker representation.

Sadek, A., and Limnios, N. (2002). *Asymptotic properties for maximum
likelihood estimators for reliability and failure rates of Markov
chains*. Communications in Statistics - Theory and Methods, 31(10),
1837–1861.
[doi:10.1081/STA-120014916](https://doi.org/10.1081/STA-120014916) . See
Proposition 1 (p. 1846) for the asymptotic covariance matrix of the
transition probabilities and Theorem 4 (p. 1847) for transition powers.

## See also

[`vcov_p()`](https://thechibo.github.io/markov/reference/vcov_p.md)
