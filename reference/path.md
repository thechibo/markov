# Indexed Markov Chain Path

Indexed Markov Chain Path

## Usage

``` r
path(..., step = NULL)

as.path(x, ...)

# Default S3 method
as.path(x, ..., step = NULL)

# S3 method for class 'markov_path'
as.path(x, ..., step = NULL)

# S3 method for class 'ts'
as.path(x, ..., step = NULL)

# S3 method for class 'markov_path'
x[i]

# S3 method for class 'markov_path'
length(x)

# S3 method for class 'markov_path'
as.ts(x, ...)
```

## Arguments

- ...:

  A nonempty vector of observed states, or individual scalar states
  supplied as separate arguments. Multiple arguments are unnamed and
  combined with [`base::c()`](https://rdrr.io/r/base/c.html). Factor
  scalars must share the same levels and ordering. An existing path can
  be supplied on its own, as can a univariate
  [`stats::ts()`](https://rdrr.io/r/stats/ts.html) object. For
  `as.path()`, additional arguments are passed to the method. The
  built-in methods ignore them. The
  [`as.ts()`](https://rdrr.io/r/stats/ts.html) method also ignores them.

- step:

  Optional numeric vector of strictly increasing whole-number
  observation steps, one per state. Steps must be finite and have
  absolute values less than `2^53`. By default numbering starts at one,
  or an existing path keeps its steps. A time-indexed path or `ts`
  supplies its own index.

- x:

  For `as.path()`, a nonempty state vector, an existing path, or a
  univariate `ts`. For the other methods, a path.

- i:

  An ordinary vector subscript. The selected steps must still be
  nonempty and strictly increasing.

## Value

`path()`, `as.path()` and `[` return a list of class `markov_path` with
components `states` and `step`. A path made from a `ts` also has `time`
and `frequency`. [`length()`](https://rdrr.io/r/base/length.html)
returns the number of states.
[`as.ts()`](https://rdrr.io/r/stats/ts.html) returns a univariate time
series.

## Details

Use a named list of paths for independent trajectories, including
trajectories of different lengths. Subsetting keeps the original steps.
A path can record a gap, such as steps one and three.
[`fit()`](https://thechibo.github.io/markov/reference/fit.md) uses the
observed-data likelihood to account for the full distance across the
gap.
[`trans_counts()`](https://thechibo.github.io/markov/reference/trans_counts.md)
requires consecutive steps. With a univariate `ts`, each sample is one
model step. The original observation times and frequency are retained,
including after subsetting. Date states use ISO dates, date-times use
UTC, and durations (`difftime`) use seconds with an `" s"` suffix.
Equivalent instants or durations share a label across paths. A message
reports the conversion to character labels. Fractional dates or
date-times include their precise numeric value to distinguish states.
ISO date labels contain hyphens, so higher-order fits require
alternative labels. Factor levels and character labels are preserved.
Other classed inputs can supply an `as.path()` method that returns
supported state values. Use ordinary integers or whole-number doubles
for `step`. [`stats::as.ts()`](https://rdrr.io/r/stats/ts.html) converts
a path with consecutive steps to a regular time series. Use explicitly
chosen columns to convert a multivariate series into separate paths.
`as.path()` is an S3 generic. Its default method numbers unindexed
observations from one and reports the added index. Coercion can retain
missing observations. Functions such as
[`fit()`](https://thechibo.github.io/markov/reference/fit.md) validate
the observations they use.

## See also

[`paths()`](https://thechibo.github.io/markov/reference/paths.md),
[`fit()`](https://thechibo.github.io/markov/reference/fit.md),
[`trans_counts()`](https://thechibo.github.io/markov/reference/trans_counts.md)

## Examples

``` r
first <- path("up", "up", "down", step = 0:2)
second <- path(c("down", "up"))
#> No observation steps supplied. Numbered the path from step 1.
first[2:3]
#> $states
#> [1] "up"   "down"
#> 
#> $step
#> [1] 1 2
#> 
#> attr(,"class")
#> [1] "markov_path"
trans_counts(list(first = first, second = second))
#>      up down
#> up    1    1
#> down  1    0
fit(list(first = first, second = second))
#> Markov Chain
#>   Order: 1 
#>   Number of states: 2 
#>   State names: up, down 
#> 
#>   Initial distribution (a):
#>       up down 
#>      0.5  0.5 
#> 
#>   Transition matrix (P):
#>           up down
#>     up   0.5  0.5
#>     down 1.0  0.0
series <- stats::ts(c(1, 2, 1), start = c(2020, 2), frequency = 4)
stats::as.ts(as.path(series))
#>      Qtr2 Qtr3 Qtr4
#> 2020    1    2    1
```
