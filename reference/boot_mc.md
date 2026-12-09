# Bootstrap Confidence Intervals for a Markov Chain

Estimate uncertainty in transition probabilities or other statistics of
a finite, time-homogeneous Markov chain using
[`boot::boot()`](https://rdrr.io/pkg/boot/man/boot.html).

## Usage

``` r
boot_mc(
  x,
  statistic = NULL,
  R = 999L,
  sim = c("parametric", "multinomial", "ordinary"),
  initial = "realized",
  type = "percentile",
  level = 0.95,
  order = 1L,
  states = NULL,
  parallel = c("no", "multicore", "snow"),
  ncpus = 1L,
  constraints = NULL,
  vcov = NULL
)
```

## Arguments

- x:

  One observed trajectory, a matrix with one independent trajectory per
  row, or a list of independent trajectories of possibly unequal
  lengths, as in
  [`fit()`](https://thechibo.github.io/markov/reference/fit.md).

- statistic:

  `NULL` to estimate every transition probability, or a deterministic
  function of one fitted `MarkovChain` returning a numeric vector of
  fixed length. A named result must use unique, nonempty names;
  replicate vectors are aligned to the names from the original fit.
  Return `NA` for an undefined component. Errors in the function
  propagate.

- R:

  A single integer of at least two giving the number of replicates.

- sim:

  Resampling method: `"parametric"` (default), `"multinomial"`, or
  `"ordinary"`.

- initial:

  Starting rule for parametric resampling. `"realized"` (default) reuses
  the observed starting state or history of each path. `"uniform"` draws
  uniformly over the fitted states or histories, and `"stationary"`
  draws from the unique stationary distribution of the fit. A numeric
  probability vector supplies a common distribution, in fitted history
  order or named with all fitted histories, as in
  [`sim()`](https://thechibo.github.io/markov/reference/sim.md). Omit
  this argument for `"multinomial"` and `"ordinary"`.

- type:

  One or more interval methods: `"percentile"` (default), `"basic"`, or
  `"normal"`.

- level:

  A single confidence level strictly between zero and one.

- order:

  A single positive integer giving the fixed Markov order.

- states:

  Optional common alphabet, as in
  [`fit()`](https://thechibo.github.io/markov/reference/fit.md).

- parallel, ncpus:

  Parallel mode (`"no"`, `"multicore"`, or `"snow"`) and positive
  integer worker count passed to
  [`boot::boot()`](https://rdrr.io/pkg/boot/man/boot.html). Defaults to
  sequential execution. Use
  [`set.seed()`](https://rdrr.io/r/base/Random.html) before calling for
  reproducibility.

- constraints:

  Optional named character matrix of transition constraints, as in
  [`fit()`](https://thechibo.github.io/markov/reference/fit.md). The
  original fit and every replicate use the same matrix.

- vcov:

  Optional variance override for `type = "normal"`. Supply a vector of
  variances, a covariance matrix, or a function called as `vcov(boot)`,
  where `boot` is the resampling result returned in the `boot`
  component. Use the order of `boot$t0` and the estimator's variance
  scale. Normal bootstrap intervals use the square root without dividing
  by the number of transitions or replicates. The default `NULL` uses
  the empirical bootstrap standard error.

## Value

A list with `summary`, a data frame giving the statistic label (or
`from` and `to`), interval `type`, `estimate`, `boot_mean`, `std.error`,
`lower`, and `upper` for each component and interval type. `boot` is the
underlying [`boot::boot()`](https://rdrr.io/pkg/boot/man/boot.html)
result with the original statistic in `t0` and one row per replicate in
`t`. `sim` records the Markov resampling method, and `level` the
confidence level. The Markov summaries implement the interval formulas
above.

## Details

Counts are pooled across paths with path boundaries preserved. All
replicates use the same order and state or history labels as the
original fit. Without constraints, the estimate divides each transition
count by the number of departures from its state or history.

- `"parametric"` simulates one replacement path for each observed path
  from the original-data fit, using the original lengths and the chosen
  starting rule, then refits the chain. This is the plug-in procedure
  studied by Kulperger and Prakasa Rao (1989) and Fuh (1989, Section
  2.3).

- `"multinomial"` fixes the original number of departures from each
  history and independently redraws destination counts from that row's
  fitted multinomial distribution (Basawa et al., 1990).

- `"ordinary"` samples whole paths with replacement, then refits on the
  pooled within-path counts. It requires at least two independent,
  exchangeable paths and resamples their starts and lengths together.
  This applies Efron's ordinary bootstrap at the trajectory level.

For custom statistics, the fitted chain's initial distribution is the
empirical distribution of the starts in the corresponding dataset. The
multinomial method uses the original empirical initial distribution. For
unrestricted fits, parametric resampling and custom statistics require
every fitted state or history to have at least one original departure.
In a replicate with an unrestricted fit, a row with no departures is
`NA`. The default statistic retains the estimates in the other rows. A
custom statistic receives only complete fits, with `NA` recorded for
every component if any row cannot be fitted. Intervals use finite
replicates and require at least two per component and a finite
original-data estimate. A warning reports the number of replicates with
any non-finite component. No smoothing is applied, so a fitted zero
cannot generate a positive count under model-based resampling.

With `constraints`, the parametric and multinomial methods sample from
the constrained transition matrix. All three methods refit using the
same constraints. A row with no departures is estimable if the
constraints and other observations identify it. A replicate with
multiple maximizers contributes `NA` for every component. Numerical
solver errors propagate. Binding constraints at the true parameter can
change the sampling law, so the usual bootstrap interval coverage need
not hold on a boundary.

With \\\alpha=1-\mathrm{level}\\ and bootstrap quantiles \\q_L,q_U\\ at
\\\alpha/2\\ and \\1-\alpha/2\\, the percentile interval is
\\\[q_L,q_U\]\\, and the basic interval is
\\\[2\hat\theta-q_U,2\hat\theta-q_L\]\\. Quantiles use R's type 7. The
normal interval is centered on the bootstrap mean and uses the normal
critical value times the bootstrap standard deviation. The reported
point estimate is always the original-data estimate. Intervals are
pointwise and approximate. Basic and normal bounds are reported on their
calculated scale and can extend beyond the parameter space.

## References

Efron, B. (1979). Bootstrap methods: Another look at the jackknife. *The
Annals of Statistics*, 7(1), 1–26.
[doi:10.1214/aos/1176344552](https://doi.org/10.1214/aos/1176344552) .

Kulperger, R. J., and Prakasa Rao, B. L. S. (1989). Bootstrapping a
finite state Markov chain. *Sankhya, Series A*, 51(2), 178–191.
<https://www.jstor.org/stable/25050735>.

Fuh, C.-D. (1989). *The Bootstrap Method for Markov Chains*. PhD
dissertation, Iowa State University, 9038.
[doi:10.31274/RTD-180813-11210](https://doi.org/10.31274/RTD-180813-11210)
.

Basawa, I. V., Green, T. A., McCormick, W. P., and Taylor, R. L. (1990).
Asymptotic bootstrap validity for finite Markov chains. *Communications
in Statistics: Theory and Methods*, 19(4), 1493–1510.
[doi:10.1080/03610929008830275](https://doi.org/10.1080/03610929008830275)
.

Andreou, P. (2023). *The Bootstrap Method for Discrete-Time Markov
Chains and Applications*. MSc thesis, National and Kapodistrian
University of Athens, Section 3.1.
<https://pergamos.lib.uoa.gr/uoa/dl/object/3332508/file.pdf>.

Canty, A., and Ripley, B. (2025). *boot: Bootstrap Functions*. R
package.
[doi:10.32614/CRAN.package.boot](https://doi.org/10.32614/CRAN.package.boot)
.

Davison, A. C., and Hinkley, D. V. (1997). *Bootstrap Methods and Their
Application*. Cambridge University Press, Chapter 5.
[doi:10.1017/CBO9780511802843](https://doi.org/10.1017/CBO9780511802843)
.

## See also

[`fit()`](https://thechibo.github.io/markov/reference/fit.md),
[`sim()`](https://thechibo.github.io/markov/reference/sim.md),
[`trans_counts()`](https://thechibo.github.io/markov/reference/trans_counts.md),
[`ci_p()`](https://thechibo.github.io/markov/reference/ci_p.md),
[`ci_stat()`](https://thechibo.github.io/markov/reference/ci_stat.md),
[`ci_state_prob()`](https://thechibo.github.io/markov/reference/ci_state_prob.md),
[`boot::boot.ci()`](https://rdrr.io/pkg/boot/man/boot.ci.html)

## Examples

``` r
x <- rep(c("a", "a", "b", "a", "b", "b"), 25)
set.seed(34)
boot_mc(x, R = 30, initial = c(a = 0.25, b = 0.75))$summary
#>   from to       type  estimate boot_mean  std.error     lower     upper
#> 1    a  a percentile 0.3333333 0.3293566 0.05536526 0.2276993 0.4274854
#> 2    a  b percentile 0.6666667 0.6706434 0.05536526 0.5725146 0.7723007
#> 3    b  a percentile 0.6621622 0.6571101 0.05989171 0.5600430 0.7489208
#> 4    b  b percentile 0.3378378 0.3428899 0.05989171 0.2510792 0.4399570
boot_mc(x, R = 30, sim = "multinomial", type = c("basic", "normal"))$summary
#>   from to   type  estimate boot_mean  std.error     lower     upper
#> 1    a  a  basic 0.3333333 0.3462222 0.06394282 0.1830000 0.4170000
#> 2    a  a normal 0.3333333 0.3462222 0.06394282 0.2208966 0.4715479
#> 3    a  b  basic 0.6666667 0.6537778 0.06394282 0.5830000 0.8170000
#> 4    a  b normal 0.6666667 0.6537778 0.06394282 0.5284521 0.7791034
#> 5    b  a  basic 0.6621622 0.6855856 0.04903714 0.5675676 0.7297297
#> 6    b  a normal 0.6621622 0.6855856 0.04903714 0.5894746 0.7816966
#> 7    b  b  basic 0.3378378 0.3144144 0.04903714 0.2702703 0.4324324
#> 8    b  b normal 0.3378378 0.3144144 0.04903714 0.2183034 0.4105254

paths <- sim(c(120L, 135L, 150L), fit(x))
boot_mc(paths, statistic = function(mc) c(p_ab = mc$P["a", "b"]),
        R = 30, sim = "ordinary")$summary
#>   statistic       type  estimate boot_mean  std.error     lower     upper
#> 1      p_ab percentile 0.7180851 0.7180681 0.02646857 0.6716418 0.7513812

constraints <- rbind(a = c(a = NA, b = "p"), b = c(a = "p", b = NA))
boot_mc(x, R = 20, constraints = constraints)$summary
#>   from to       type  estimate boot_mean  std.error     lower     upper
#> 1    a  a percentile 0.3355705 0.3275168 0.04174839 0.2818792 0.4062081
#> 2    a  b percentile 0.6644295 0.6724832 0.04174839 0.5937919 0.7181208
#> 3    b  a percentile 0.6644295 0.6724832 0.04174839 0.5937919 0.7181208
#> 4    b  b percentile 0.3355705 0.3275168 0.04174839 0.2818792 0.4062081
```
