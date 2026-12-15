# Reproduce the execution-time comparison

The benchmark compares shared operations in **markov** and **markovchain**.
It also uses **DTMCPack**, **expm**, **igraph**, and **Matrix** where they provide a
comparable operation. The report describes the workloads, checks outputs before
timing, and records the R and package versions, hardware, BLAS, and repetitions.

Run the commands below from the root of this repository. Rendering the report
with the saved [results](benchmark-results.rds) requires R,
`knitr`, `rmarkdown`, and Pandoc.

The saved results are the archived measurements used in the JSS manuscript.
The report lists the package versions and environment for those measurements.

```r
rmarkdown::render("benchmarks/benchmark.Rmd")
```

To collect fresh timings, install the comparison packages and build **markov**
from this checkout. Building from source requires an R compiler toolchain.

```r
install.packages(c("boot", "fastmatrix", "Matrix", "nloptr", "markovchain",
                   "DTMCPack", "expm", "igraph", "microbenchmark",
                   "knitr", "rmarkdown"))
install.packages(".", repos = NULL, type = "source")
rmarkdown::render("benchmarks/benchmark.Rmd", params = list(refresh = TRUE))
```

Each scenario uses 100 separately timed repetitions per method.

Compare methods within the same scenario. Timing ratios depend on the
workload, hardware, and installed versions. The report gives medians and
interquartile ranges for elapsed time per call.

The [reliability C experiment](reliability-c-experiment/README.md) preserves
the prototype code and its original measurements.
