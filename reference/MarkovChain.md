# Markov Chain (S3) Class

Construct and validate a finite-state, discrete-time Markov chain,
represented by an initial distribution vector `a` and a row-stochastic
transition probability matrix `P`. Both are validated and coerced to
classes
[`StochVec`](https://thechibo.github.io/markov/reference/StochVec.md)
and
[`StochMat`](https://thechibo.github.io/markov/reference/StochMat.md).

## Usage

``` r
new_MarkovChain(a, P, order = 1L)

validate_MarkovChain(x)

MarkovChain(
  a,
  P,
  order = 1L,
  ordered = FALSE,
  direction = c("descending", "ascending")
)

is.MarkovChain(x)

# S3 method for class 'MarkovChain'
print(x, digits = getOption("digits"), ...)

new_MarkovChainList(x)

validate_MarkovChainList(x)

MarkovChainList(x)

# S3 method for class 'MarkovChainList'
x[i]
```

## Arguments

- a:

  Numeric vector of initial state probabilities, one per row of `P`.

- P:

  Square numeric row-stochastic matrix of transition probabilities. See
  [`set_state_names()`](https://thechibo.github.io/markov/reference/state_names.md)
  for the default names assigned during construction.

- order:

  A single positive integer giving the chain's order. Defaults to one.
  Higher-order chains require named histories in both `a` and `P`.

- x:

  An object to check with `is.MarkovChain()`, a `MarkovChain` to
  validate or print, a list of valid chains to construct a
  `MarkovChainList`, or a `MarkovChainList` to subset.

- ordered:

  A single logical value. If `TRUE`, record the original states as
  ordered. At order one, use the row order of `P`. At higher orders, use
  the first appearance of each original state when reading the history
  labels in matrix row order, from oldest to newest within a history.
  Defaults to `FALSE`. This argument leaves the probabilities and matrix
  row and column order unchanged.

- direction:

  State ranking when `ordered = TRUE`. The default, `"descending"`,
  ranks earlier states higher (e.g., `good > bad`). Use `"ascending"` to
  rank earlier states lower.

- digits:

  Number of significant digits used to round displayed values. Defaults
  to `getOption("digits")`.

- ...:

  Additional arguments passed to
  [`base::print()`](https://rdrr.io/r/base/print.html) for the initial
  distribution and transition matrix.

- i:

  A numeric, character, or logical index for list subsetting. If
  omitted, all elements are selected.

## Value

`MarkovChain()` returns a list of class `"MarkovChain"` with elements
`a` and `P` and an integer `order` attribute. `is.MarkovChain()` returns
a single logical value. The print method shows the original state names
and their count on one line. When states are declared ordered or a fit
retains ordered factor levels, the attribute `ordered_state_levels`
records the labels in display order. The print method uses `>` for
descending order and `<` for ascending order.
[`sim()`](https://thechibo.github.io/markov/reference/sim.md) preserves
this ranking in its ordered factors. The print method invisibly returns
the validated chain.

`MarkovChainList()` and its subsetting method return an object of class
`"MarkovChainList"`.

## Structure

A `MarkovChain` is a list with two named elements:

- a:

  initial distribution, of class `StochVec`

- P:

  transition matrix, of class `StochMat`

The integer `order` attribute records the chain's order. Objects created
before this attribute was introduced are interpreted as order one.
Higher-order components also carry the order so they can be inspected on
their own with
[`get_state_names()`](https://thechibo.github.io/markov/reference/state_names.md)
and
[`get_histories()`](https://thechibo.github.io/markov/reference/state_names.md).

## Higher-order chains

For order greater than one, the states are overlapping histories. Each
state name contains exactly `order` original labels separated by `-`,
from oldest to newest. Original labels in these histories must be
nonempty and cannot contain `-`. Each positive transition drops the
oldest label and appends one new label. The initial distribution is over
histories, and matrix-based analysis uses those history states. At order
one, state names are used as literal labels.

## Validation

A valid `MarkovChain` must satisfy:

- has exactly two elements named `"a"` and `"P"`

- `a` validates as `StochVec`

- `P` validates as `StochMat`

- `length(a)` equals `nrow(P)`

- the names of `a` and the row and column names of `P` are identical, in
  the same order

## MarkovChainList

`MarkovChainList()` constructs a container of multiple `MarkovChain`
objects. All elements must be of class `"MarkovChain"`. Subsetting
preserves the class. Subsets containing invalid elements, including
`NULL` from `NA` or out-of-range indices, are rejected. Empty subsets
are allowed.

## References

Norris, J. R. (1997). *Markov Chains*. Cambridge University Press,
Section 1.1 (initial and conditional transition laws).
[doi:10.1017/CBO9780511810633](https://doi.org/10.1017/CBO9780511810633)
.

## See also

[`StochVec()`](https://thechibo.github.io/markov/reference/StochVec.md),
[`StochMat()`](https://thechibo.github.io/markov/reference/StochMat.md),
`is.MarkovChain()`,
[FittedMarkovChain](https://thechibo.github.io/markov/reference/is.FittedMarkovChain.md)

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
#>   States (3): 1, 2, 3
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
#>   States (2): a, b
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
