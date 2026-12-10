# Powers of a Transition Matrix

Raises a transition matrix to each of the requested powers.

## Usage

``` r
Ppower(x, k, ...)

x %^% k

# S3 method for class 'eigen'
Ppower(x, k, ...)

# S3 method for class 'matrix'
Ppower(x, k, ...)
```

## Arguments

- x:

  A nonempty square numeric, complex, or logical matrix with finite
  entries, or an `"eigen"` object returned by
  [`Pdecomp()`](https://thechibo.github.io/markov/reference/Pdecomp.md).

- k:

  A numeric vector of finite exponents. For Markov-chain transition
  matrices, these are normally nonnegative integers.

- ...:

  Additional arguments passed to methods.

## Value

An unnamed list of numeric or complex matrices in the order specified by
`k`, with one matrix per exponent. A single exponent returns a
one-element list, and an empty numeric vector returns an empty list. For
a matrix input, the results preserve its row and column names.

## Details

For nonnegative integer exponents and a matrix input, the function
computes the powers in increasing order and reuses powers of two to
advance from one exponent to the next. Consecutive powers are obtained
by multiplying by `x`. Power zero is the identity matrix. Different
multiplication orders can produce small floating-point differences.

For negative or fractional exponents of matrix inputs, the function
computes the eigendecomposition of `t(x)` using
[`Pdecomp()`](https://thechibo.github.io/markov/reference/Pdecomp.md).
An `"eigen"` input supplies that decomposition directly. If

\$\$P^\mathsf{T} = V D V^{-1},\$\$

then the result is calculated as

\$\$P^k = \left(V D^k V^{-1}\right)^\mathsf{T}.\$\$

This method requires an invertible eigenvector matrix. Complex results
may be returned when the decomposition has complex eigenvalues or
eigenvectors. Fractional powers of negative real eigenvalues can give
`NaN`. Very small transitions can be lost in the eigendecomposition.
Supply the matrix directly for integer powers when those probabilities
matter.

`x %^% k` returns a single matrix for a single nonnegative integer
exponent. Real and logical dense matrices use compiled multiplication by
squaring. Complex matrices use the matrix method of `Ppower()`.

## References

Norris, J. R. (1997). *Markov Chains*. Cambridge University Press,
Section 1.1 (Chapman–Kolmogorov equations).
[doi:10.1017/CBO9780511810633](https://doi.org/10.1017/CBO9780511810633)
.

Higham, N. J. (2008). *Functions of Matrices: Theory and Computation*.
Society for Industrial and Applied Mathematics, Section 1.2 (matrix
functions via diagonalization).
[doi:10.1137/1.9780898717778](https://doi.org/10.1137/1.9780898717778) .

## See also

[`Pdecomp()`](https://thechibo.github.io/markov/reference/Pdecomp.md)

## Examples

``` r
P <- matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE)

powers <- Ppower(P, k = c(0, 2, 5))
powers[[2]] # P^2
#>      [,1] [,2]
#> [1,] 0.70 0.30
#> [2,] 0.45 0.55
Ppower(P, k = 2)[[1]]
#>      [,1] [,2]
#> [1,] 0.70 0.30
#> [2,] 0.45 0.55

decomposition <- Pdecomp(P)
Ppower(decomposition, k = c(0.5, 2))
#> [[1]]
#>           [,1]      [,2]
#> [1,] 0.8828427 0.1171573
#> [2,] 0.1757359 0.8242641
#> 
#> [[2]]
#>      [,1] [,2]
#> [1,] 0.70 0.30
#> [2,] 0.45 0.55
#> 
```
