# Plot State Probability Forecasts from a Fitted Path

Plot State Probability Forecasts from a Fitted Path

## Usage

``` r
plot_predict(
  x,
  n,
  ...,
  path = NULL,
  level = 0.95,
  vcov = NULL,
  main = NULL,
  xlab = "Step",
  ylab = "Probability",
  ylim = c(0, 1)
)
```

## Arguments

- x:

  A fitted chain returned by
  [`fit()`](https://thechibo.github.io/markov/reference/fit.md) with
  retained training paths.

- n:

  A single positive integer giving the number of steps to forecast.

- ...:

  Additional arguments to
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `xlim` or `cex.axis`.

- path:

  A retained path's positive integer position or unique name. Required
  when the fit contains more than one path.

- level:

  Confidence level strictly between zero and one. Defaults to `0.95`.

- vcov:

  Optional variance override using the scale and output order of
  [`ci_state_prob()`](https://thechibo.github.io/markov/reference/ci_state_prob.md).
  A function receives the fitted chain, forecast horizons, named
  starting probability vector, and `"state"` as in
  [`predict.MarkovChain()`](https://thechibo.github.io/markov/reference/predict.MarkovChain.md).

- main:

  Optional plot title. Defaults to no title.

- xlab, ylab:

  Axis labels.

- ylim:

  Numeric axis limits of length two. Defaults to `c(0, 1)`.

## Value

Invisibly returns the interval data frame from
[`predict.MarkovChain()`](https://thechibo.github.io/markov/reference/predict.MarkovChain.md)
for horizons one through `n`, with a `step` column on the original
index.

## Details

The horizontal axis uses the original integer observation steps. Plain
vectors and matrix rows start at step one. The first forecast is one
step after the last nonmissing observation. The final model-order
history must consist of consecutive, observed steps, as in
[`predict.MarkovChain()`](https://thechibo.github.io/markov/reference/predict.MarkovChain.md).

Forecast lines show conditional state probabilities with pointwise
confidence ribbons. The ribbons reflect uncertainty in the estimated
probabilities, as in
[`ci_state_prob()`](https://thechibo.github.io/markov/reference/ci_state_prob.md).
They use the training transition count and inherit the covariance
assumptions of that function. The return value retains the original
interval bounds.

## References

Norris, J. R. (1997). *Markov Chains*. Cambridge University Press,
Section 1.1 (Chapman–Kolmogorov equations).
[doi:10.1017/CBO9780511810633](https://doi.org/10.1017/CBO9780511810633)
.

Gavrilopoulos, G., Trevezas, S., and Votsi, I. (2026). *Matrix
asymptotic calculus for plug-in maximum likelihood estimators in finite
Markov chains*. arXiv preprint arXiv:2607.17161v2.
<https://arxiv.org/abs/2607.17161v2>. See Proposition 5 for the optional
confidence intervals.

## See also

[`plot_fit()`](https://thechibo.github.io/markov/reference/plot_fit.md),
[`predict.MarkovChain()`](https://thechibo.github.io/markov/reference/predict.MarkovChain.md),
[`ci_state_prob()`](https://thechibo.github.io/markov/reference/ci_state_prob.md)

## Examples

``` r
training <- path(rep(c("a", "a", "b", "b", "a"), 10), step = 0:49)
plot_predict(fit(training), n = 5L, main = "State Probability Forecast")
```
