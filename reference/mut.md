# Mean Up Time, Mean Down Time, and Mean Time Between Failures

Compute the stationary mean duration of a complete operational spell, a
complete failed spell, or a full cycle from one failure to the next,
respectively.

## Usage

``` r
mut(x, up)

mdt(x, up)

mtbf(x, up)
```

## Arguments

- x:

  An irreducible finite-state `MarkovChain`.

- up:

  Integer-valued numeric vector of state positions or character vector
  of state names giving the operational states. Select a nonempty proper
  subset. Duplicates are ignored and missing values are invalid. In a
  higher-order chain, positions and names refer to histories.

## Value

A numeric scalar giving the mean duration in discrete-time steps.
Returns `Inf` if the mean exceeds the range of double-precision numbers.

## Details

Let \\\pi\\ be the stationary distribution, \\U\\ the up states, and
\\D\\ the remaining states. Stationary flow into and out of \\U\\ is
equal. With \\q = \sum\_{i\in U,j\in D}\pi_i P\_{ij}\\, the three means
are \$\$\mathrm{MUT} = \frac{\pi(U)}{q},\qquad \mathrm{MDT} =
\frac{\pi(D)}{q},\qquad \mathrm{MTBF} = \frac{1}{q} = \mathrm{MUT} +
\mathrm{MDT}.\$\$ These are the discrete-time Markov specializations of
Proposition 5.6 and the cycle definition in Section 5.1.5 of Barbu and
Limnios (2008). For a spell, the computation first conditions the
stationary distribution on the spell's state set and then takes the
reciprocal of the mean exit probability from that set. The chain's
initial distribution does not enter these means. Periodic chains are
supported. A spell mean requires positive representable stationary mass
on its state set and signals an error if that mass underflows to zero.

## References

Barbu, V. S., and Limnios, N. (2008). Reliability Theory for
Discrete-Time Semi-Markov Systems. In *Semi-Markov Chains and Hidden
Semi-Markov Models toward Applications*, pp. 101–130. Lecture Notes in
Statistics, vol. 191. Springer, New York.
[doi:10.1007/978-0-387-73173-5_5](https://doi.org/10.1007/978-0-387-73173-5_5)
.

## See also

[`mttf()`](https://thechibo.github.io/markov/reference/mttf.md),
[`mttr()`](https://thechibo.github.io/markov/reference/mttr.md),
[`savail()`](https://thechibo.github.io/markov/reference/savail.md)

## Examples

``` r
P <- matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2, byrow = TRUE,
            dimnames = list(c("up", "down"), c("up", "down")))
x <- MarkovChain(c(up = 1, down = 0), P)
mut(x, up = "up")
#> [1] 5
mdt(x, up = "up")
#> [1] 3.333333
mtbf(x, up = "up")
#> [1] 8.333333
```
