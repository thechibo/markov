# Get State or History Names

Utilities for assigning and retrieving the state names associated with
stochastic vectors, stochastic matrices, and Markov chains.

`set_state_names()` assigns default sequential state names when names
are missing and reports the assignment. Existing names are preserved.

`get_state_names()` returns the original state labels. `get_histories()`
returns the labels used to index the vector or matrix.

## Usage

``` r
set_state_names(x, ...)

# S3 method for class 'StochVec'
set_state_names(x, ...)

# S3 method for class 'StochMat'
set_state_names(x, ...)

# Default S3 method
set_state_names(x, ...)

get_state_names(x, ...)

# S3 method for class 'StochVec'
get_state_names(x, ...)

# S3 method for class 'StochMat'
get_state_names(x, ...)

# S3 method for class 'MarkovChain'
get_state_names(x, ...)

get_histories(x, ...)

# S3 method for class 'StochVec'
get_histories(x, ...)

# S3 method for class 'StochMat'
get_histories(x, ...)

# S3 method for class 'MarkovChain'
get_histories(x, ...)

# Default S3 method
get_histories(x, ...)

# Default S3 method
get_state_names(x, ...)
```

## Arguments

- x:

  A `StochVec`, `StochMat`, or for the accessors, a `MarkovChain`.

- ...:

  Additional arguments passed to methods. Currently unused.

## Value

`set_state_names()` returns `x` with state names assigned where
necessary.

Both accessors return character vectors.

## Details

For an unnamed `StochVec`, `set_state_names()` assigns the names `"1"`,
`"2"`, ..., according to the vector length.

For a `StochMat`, missing row or column names are assigned as `"1"`,
`"2"`, ..., according to the matrix dimensions. After assignment, the
row and column names must be identical. An error is raised when they
differ.

State names must be unique, non-missing, and non-empty.

For a higher-order chain and its components, `get_state_names()` decodes
histories and returns unique original labels in their first appearance
order. `get_histories()` returns the encoded history names in matrix or
vector order. At order one, both accessors return the literal state
labels. Standalone vectors and matrices without order metadata are
treated as order one.

## Examples

``` r
a <- StochVec(c(0.4, 0.6))
#> State names were missing from the vector. Assigned sequential names starting at 1.
get_state_names(a)
#> [1] "1" "2"

P <- StochMat(matrix(c(0.8, 0.2,
                       0.3, 0.7),
                     nrow = 2, byrow = TRUE))
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
get_state_names(P)
#> [1] "1" "2"

named_a <- StochVec(c(low = 0.4, high = 0.6))
get_state_names(named_a)
#> [1] "low"  "high"

named_P <- StochMat(
  matrix(c(0.8, 0.2,
           0.3, 0.7),
         nrow = 2, byrow = TRUE,
         dimnames = list(c("low", "high"), c("low", "high")))
)
get_state_names(named_P)
#> [1] "low"  "high"

mc <- MarkovChain(a = named_a, P = named_P)
get_state_names(mc)
#> [1] "low"  "high"

histories <- c("a-b", "b-a")
P <- matrix(c(0, 1, 1, 0), 2, dimnames = list(histories, histories))
mc <- MarkovChain(c("a-b" = 1, "b-a" = 0), P, order = 2L)
get_state_names(mc)
#> [1] "a" "b"
get_state_names(mc$P)
#> [1] "a" "b"
get_histories(mc)
#> [1] "a-b" "b-a"
get_histories(mc$a)
#> [1] "a-b" "b-a"
get_histories(mc$P)
#> [1] "a-b" "b-a"
```
