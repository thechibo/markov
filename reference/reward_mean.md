# Expected Cumulative State Reward

Expected Cumulative State Reward

## Usage

``` r
reward_mean(x, time, rewards, from = NULL)
```

## Arguments

- x:

  A valid
  [`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md)
  or
  [`StochMat()`](https://thechibo.github.io/markov/reference/StochMat.md)
  object.

- time:

  A single nonnegative integer horizon less than .Machine\$integer.max.

- rewards:

  A finite numeric vector with one reward per state. An unnamed vector
  follows state order. A named vector must name each state once.

- from:

  A nonempty character vector of distinct starting state names, or NULL
  to include all states.

## Value

A named numeric vector of cumulative expectations indexed by starting
state.

## Details

The cumulative reward includes time zero through time, so time = 0
returns the reward of the starting state.

## Examples

``` r
P <- StochMat(matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE))
#> State labels were missing from the matrix rows and columns. Assigned sequential labels starting at 1.
reward_mean(P, time = 5, rewards = c(0, 1))
#>       1       2 
#> 1.61250 3.58125 
```
