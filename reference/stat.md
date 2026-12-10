# Stationary Distribution of a Markov Chain

Computes stationary distribution(s) of a finite-state, time-homogeneous
Markov chain.

## Usage

``` r
stat(x, ...)
```

## Arguments

- x:

  A square transition matrix, a `StochMat`, or a `MarkovChain`.

- ...:

  Additional arguments passed to methods. Currently unused.

## Value

A `StochVec` (unique recurrent class), or a list of `StochVec` objects.

## Details

For a transition matrix \\P\\, a stationary distribution \\\pi\\
satisfies \$\$\pi^\top P = \pi^\top,\qquad \sum_i \pi_i = 1,\\ \pi_i \ge
0.\$\$ For a `MarkovChain`, both components are validated and the
stationary distribution depends only on the transition matrix. A plain
matrix is checked using the same probability and state-name rules as
[`StochMat()`](https://thechibo.github.io/markov/reference/StochMat.md).
Supply the matrix directly when only the transition probabilities are
available.

If the chain has a single closed communicating class, the stationary
distribution is unique (though the chain may be periodic). If there are
multiple closed communicating classes, stationary distributions are not
unique. Every stationary distribution is a convex combination of the
extremal ones, each supported on one closed class.

The Grassmann, Taksar and Heyman (1985) algorithm, also known as GTH,
computes the stationary probabilities within each closed class using
off-diagonal transitions.

This function returns:

- a single `StochVec` if the stationary distribution is unique;

- otherwise a list of `StochVec` objects, containing extremal stationary
  distributions of the corresponding recurrent classes.

## Numerical underflow

The solver retries the GTH calculation in log space when it detects a
risk of underflow in intermediate arithmetic. It converts the final
probabilities back to double precision. True probabilities below the
representable range can still round to zero, which can lead to nonfinite
covariance estimates from
[`vcov_p()`](https://thechibo.github.io/markov/reference/vcov_p.md).

In this example, the stationary weight of state 3 is `p / (1 + p)`. The
log-space retry preserves this probability even when the intermediate
product of two probabilities of size `p` would round to zero.

    p <- 1e-200
    rare <- StochMat(rbind(c(1 - p, p, 0), c(1 - p, 0, p), c(0, p, 1 - p)))
    stat(rare)[3L]

## References

Grassmann, W. K., Taksar, M. I., and Heyman, D. P. (1985). Regenerative
Analysis and Steady State Distributions for Markov Chains. *Operations
Research*, 33(5), 1107–1116.
[doi:10.1287/opre.33.5.1107](https://doi.org/10.1287/opre.33.5.1107) .

Norris, J. R. (1997). *Markov Chains*. Cambridge University Press,
Section 1.7 (invariant distributions).
[doi:10.1017/CBO9780511810633](https://doi.org/10.1017/CBO9780511810633)
.

## See also

[`ci_stat()`](https://thechibo.github.io/markov/reference/ci_stat.md),
[`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md),
[`sim()`](https://thechibo.github.io/markov/reference/sim.md),
[`fit()`](https://thechibo.github.io/markov/reference/fit.md)

## Examples

``` r
# Choose the transition probability matrix and the initial law of the MC
a <- c(0.5, 0.5, 0)
P <- matrix(c(0.3, 0.7, 0,
              0.6, 0.1, 0.3,
              0.5, 0,   0.5), nrow = 3, ncol = 3, byrow = TRUE)

# Create a Markov Chain
x <- MarkovChain(a = a, P = P)
#> State names were missing from the vector. Assigned sequential names starting at 1.
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.

# Find Stationary distribution
pi_vec <- stat(x)

# Simulate a single trajectory of length m
m <- 1e4
traj <- sim(m, x)

# Estimate the transition probability matrix
y <- fit(traj)

# Make a list of Markov Chains
L <- MarkovChainList(list(x, y))
L[[1]]
#> Markov Chain
#>   Order: 1 
#>   Number of states: 3 
#>   State names: 1, 2, 3 
#> 
#>   Initial distribution (a):
#>       1   2   3 
#>     0.5 0.5 0.0 
#> 
#>   Transition matrix (P):
#>         1   2   3
#>     1 0.3 0.7 0.0
#>     2 0.6 0.1 0.3
#>     3 0.5 0.0 0.5

# An order-two chain on a and b. Zeros mark impossible history shifts.
histories <- c("a-a", "a-b", "b-a", "b-b")
P2 <- matrix(c(0.9, 0.1, 0,   0,
               0,   0,   0.2, 0.8,
               0.7, 0.3, 0,   0,
               0,   0,   0.4, 0.6), nrow = 4, byrow = TRUE,
             dimnames = list(histories, histories))
x2 <- MarkovChain(a = setNames(rep(0.25, 4), histories), P = P2, order = 2L)
attr(x2, "order")
#> [1] 2
get_state_names(x2)
#> [1] "a" "b"
get_histories(x2)
#> [1] "a-a" "a-b" "b-a" "b-b"
print(x2)
#> Markov Chain
#>   Order: 2 
#>   Number of states: 2 
#>   State names: a, b 
#>   Number of histories: 4 
#> 
#>   Initial distribution (a):
#>      a-a  a-b  b-a  b-b 
#>     0.25 0.25 0.25 0.25 
#> 
#>   Transition matrix (P):
#>         a-a a-b b-a b-b
#>     a-a 0.9 0.1 0.0 0.0
#>     a-b 0.0 0.0 0.2 0.8
#>     b-a 0.7 0.3 0.0 0.0
#>     b-b 0.0 0.0 0.4 0.6
```
