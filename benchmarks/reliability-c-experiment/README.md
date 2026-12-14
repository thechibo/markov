# Reliability variance in R and C

This experiment compares `markov` 0.8.0 at revision `9898353` with two
standalone C prototypes. Each prototype keeps the formula used by the
corresponding package function.

| Method | Package implementation | Standalone C implementation |
|---|---|---|
| Gavrilopoulos–Trevezas–Votsi | `vcov_rel()` | Computes the scalar reliability gradient and applies the row-wise multinomial variance. |
| Sadek–Limnios | `markov:::vcov_rel_sl()` | Builds the full componentwise Jacobian and its covariance, then sums the weighted variances and covariances. |

The C versions use a single native call per variance calculation and use
R's BLAS for matrix products. Both keep package validation and the shared
stationary-probability calculation in the timed call. Chain construction
is outside the timer for all variants.

The first six cases match the models and horizons in the package's
benchmark. Two cases add a sparse 16-state ring with a noncontiguous
operational set. Before timing, the script checks all four estimates
against an independent complex-step derivative and stationary balance
solve. It also checks zero variance, a one-step example with repeated
state labels, and a nearly reducible chain with an analytical reference.

The script interleaves 40 timed calls per implementation in randomized
order within each case. The [timing summary](timings.csv) gives elapsed
medians and quartiles in milliseconds. The [individual timings](raw-timings.csv)
are in nanoseconds. [Session details](session.txt) record the R and package
versions and the BLAS environment.

## Reproduce on Windows

Install the indicated version of `markov` and `microbenchmark` and put
the matching Rtools on the path. Run these commands from this directory.

```powershell
R.exe CMD SHLIB reliability.c -lRblas
Rscript.exe --vanilla benchmark.R reliability.dll
```
