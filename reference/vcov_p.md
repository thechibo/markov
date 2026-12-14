# Asymptotic Covariance of Transition Probabilities

Computes the asymptotic covariance of the row-wise vectorized estimator
of the transition matrix \\P^k\\ for an irreducible finite-state Markov
chain.

## Usage

``` r
vcov_p(x, k = 1L, ...)

# S3 method for class 'MarkovChain'
vcov_p(x, k = 1L, ...)

# S3 method for class 'StochMat'
vcov_p(x, k = 1L, ...)

# Default S3 method
vcov_p(x, k = 1L, ...)
```

## Arguments

- x:

  A `MarkovChain` or `StochMat` object representing an \\s \times s\\
  row-stochastic transition matrix. The Markov chain must be
  irreducible.

- k:

  A single positive integer giving the number of transition steps.
  Defaults to `1L`.

- ...:

  Additional arguments passed to methods.

## Value

A numeric covariance matrix of dimension \\s^2 \times s^2\\, where \\s\\
is the number of states. Entries follow origin order, then destination
order within each origin. The matrix is block diagonal for `k = 1`.

## Details

Let \\\widehat{\mathbf P}(n)\\ be the empirical transition matrix
estimated from a trajectory of length \\n\\, and let \\\widehat{\mathbf
p}(n)\\ be its row-wise vectorization. Under irreducibility, the
empirical transition matrix is strongly consistent and asymptotically
normal: \$\$ \sqrt{n} \left\\ \widehat{\mathbf p}(n) - \mathbf p
\right\\ \xrightarrow\[n\to\infty\]{d} \mathbf W\_{\mathbf p}, \qquad
\mathbf W\_{\mathbf p} \sim \mathcal N\_{s^2} \left( \mathbf 0\_{s^2},
\Sigma\_{\mathbf p} \right). \$\$

For `k = 1`, this function calculates \\\Sigma\_{\mathbf p}\\.
Specifically, if \\\boldsymbol{\pi} = (\pi_1,\ldots,\pi_s)^{\mathsf T}\\
is the unique stationary distribution, then the asymptotic covariance
matrix is \$\$ \Sigma\_{\mathbf p} = \begin{pmatrix} \pi_1^{-1}\Lambda_1
& 0 & \cdots & 0 \\ 0 & \pi_2^{-1}\Lambda_2 & \cdots & 0 \\ \vdots &
\vdots & \ddots & \vdots \\ 0 & 0 & \cdots & \pi_s^{-1}\Lambda_s
\end{pmatrix}, \$\$

where \$\$ \Lambda_i = \operatorname{diag}(p\_{i\bullet}) -
p\_{i\bullet}p\_{i\bullet}^{\mathsf T}, \qquad i = 1,\ldots,s. \$\$

For a fixed \\k \> 1\\, the covariance of the row-wise vectorized
plug-in estimator on the same \\\sqrt{n}\\ scale is \$\$M_k
\Sigma\_{\mathbf p} M_k^{\mathsf T}, \qquad M_k = \sum\_{i=0}^{k-1} P^i
\otimes (P^{k-1-i})^{\mathsf T},\$\$ where \\\otimes\\ denotes the
Kronecker product. The calculation propagates factors of the one-step
covariance blocks through \\M_k\\. For fitted chains, the package
covariance requires a complete, unrestricted fit and uses the
long-trajectory asymptotic approximation.

## Numerical underflow

Each row's covariance block is divided by its stationary probability. A
stationary probability below the representable range can round to zero
even after the log-space retry in
[`stat()`](https://thechibo.github.io/markov/reference/stat.md).
Dividing by a zero or very small stationary probability can produce
nonfinite covariance entries.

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

[`ci_p()`](https://thechibo.github.io/markov/reference/ci_p.md),
[`Ppower()`](https://thechibo.github.io/markov/reference/Ppower.md)

## Examples

``` r
P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE))
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
Sigma <- vcov_p(P)
dim(Sigma) # Four transition probabilities in row-wise order
#> [1] 4 4
vcov_p(P, k = 2L)
#>            [,1]       [,2]  [,3]  [,4]
#> [1,]  0.4716667 -0.4716667  0.23 -0.23
#> [2,] -0.4716667  0.4716667 -0.23  0.23
#> [3,]  0.2300000 -0.2300000  0.78 -0.78
#> [4,] -0.2300000  0.2300000 -0.78  0.78
```
