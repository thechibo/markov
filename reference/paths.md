# Aligned Markov Chain Paths

Aligned Markov Chain Paths

## Usage

``` r
paths(..., step = NULL)

# S3 method for class 'markov_paths'
x[i, j, drop = FALSE]

# S3 method for class 'markov_paths'
x[[i]]

# S3 method for class 'markov_paths'
as.list(x, ...)

# S3 method for class 'markov_paths'
as.matrix(x, ...)

# S3 method for class 'markov_paths'
dim(x)

# S3 method for class 'markov_paths'
dimnames(x)

# S3 method for class 'markov_paths'
length(x)

# S3 method for class 'markov_paths'
print(x, ...)

# S3 method for class 'markov_paths'
rbind(..., deparse.level = 1)
```

## Arguments

- ...:

  An atomic matrix with one path per row, or indexed
  [`path()`](https://thechibo.github.io/markov/reference/path.md)
  objects, univariate [`stats::ts()`](https://rdrr.io/r/stats/ts.html)
  series and aligned collections. These can be supplied separately or in
  one list. Names of individual arguments, list names and matrix row
  names identify trajectories. The print method passes additional
  arguments to [`base::print()`](https://rdrr.io/r/base/print.html).

- step:

  Optional shared integer steps for a matrix. Defaults to its column
  positions.

- x:

  An aligned collection.

- i, j:

  Row and column subscripts. Use `[[` with a single row position or name
  to extract a path.

- drop:

  Unused. Subsetting retains both dimensions.

- deparse.level:

  Unused. Supply names explicitly when binding rows.

## Value

`paths()`, `[` and [`rbind()`](https://rdrr.io/r/base/cbind.html) return
an object of class `markov_paths`. Its `step` component holds the shared
grid or, for time series, the first row's step numbers. Time-indexed
collections also expose `time` and `frequency`. `[[` returns a single
path. [`as.list()`](https://rdrr.io/r/base/list.html) retains each path
object. [`as.matrix()`](https://rdrr.io/r/base/matrix.html) returns
state values, using character labels for factors, with ordinary row and
column names. A message reports the loss of the observation index and
any factor levels. A matrix passed to `paths()` without `step` receives
sequential steps with a message.
[`dim()`](https://rdrr.io/r/base/dim.html) and
[`length()`](https://rdrr.io/r/base/length.html) follow matrix
conventions. The print method displays index values above the columns
and invisibly returns `x`.

## Details

All rows must share the same index. For time series the observation
times and frequency must agree. Each row remains a separate trajectory.
Use an ordinary list of
[`path()`](https://thechibo.github.io/markov/reference/path.md) objects
for paths with different grids or lengths.

## See also

[`path()`](https://thechibo.github.io/markov/reference/path.md),
[`fit()`](https://thechibo.github.io/markov/reference/fit.md),
[`test_const()`](https://thechibo.github.io/markov/reference/test_const.md)

## Examples

``` r
first <- path("up", "up", "down", step = 0:2)
second <- path("down", "up", "up", step = 0:2)
panel <- paths(first = first, second = second)
panel[, 2:3]
#>        1    2     
#> first  "up" "down"
#> second "up" "up"  
panel[["first"]]
#> $states
#> [1] "up"   "up"   "down"
#> 
#> $step
#> [1] 0 1 2
#> 
#> attr(,"class")
#> [1] "markov_path"
fit(panel)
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
#>                 up      down
#>     up   0.6666667 0.3333333
#>     down 1.0000000 0.0000000
paths(matrix(c("up", "up", "down", "down", "up", "up"), 2, byrow = TRUE))
#> No shared steps supplied. Numbered the matrix columns from step 1.
#>      1      2    3     
#> [1,] "up"   "up" "down"
#> [2,] "down" "up" "up"  
```
