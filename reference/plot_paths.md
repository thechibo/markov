# Plot Observed or Simulated Paths

Plot Observed or Simulated Paths

## Usage

``` r
plot_paths(
  x,
  palette = NULL,
  ...,
  lwd = 9,
  main = NULL,
  xlab = "Step",
  ylab = "Path"
)
```

## Arguments

- x:

  A [`path()`](https://thechibo.github.io/markov/reference/path.md),
  [`paths()`](https://thechibo.github.io/markov/reference/paths.md)
  collection, nonempty state vector, or nonempty list of paths or state
  vectors. Paths may have different lengths and observation steps. Plain
  vectors are numbered from step one.

- palette:

  A character vector of valid R colors. Supply one unnamed color per
  observed state in order of first appearance, or name colors by state.
  A named palette may include additional states. By default, colors use
  muted teal, ochre, and purple for up to three states, and the
  `"Dark 3"` HCL palette for larger state sets.

- ...:

  Additional arguments to
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `cex.main` or `xlim`.

- lwd:

  A single positive line width for the path marks. Defaults to `9`.

- main:

  Optional plot title. Defaults to no title.

- xlab, ylab:

  Axis labels.

## Value

Invisibly returns a data frame with one row per mark, giving the path
row (`path`), first and last observed steps (`start`, `end`), state
label (`state`), and display color (`color`). Row one is at the top.

## Details

Each path occupies a row. Thin horizontal marks cover observed steps,
and consecutive steps in the same state share a mark. Missing states and
gaps in the step index leave blank space. For time series the axis uses
observation step numbers.

## See also

[`plot_fit()`](https://thechibo.github.io/markov/reference/plot_fit.md),
[`sim()`](https://thechibo.github.io/markov/reference/sim.md)

## Examples

``` r
plot_paths(list(first = c("up", "up", "down"), second = c("down", "up")),
           palette = c(up = "#007C78", down = "#6350A7"),
           main = "Observed Paths")
```
