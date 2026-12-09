# Reproduce the execution-time comparison

The benchmark compares shared operations in **markov** and **markovchain**.
It also uses **DTMCPack**, **expm**, and **igraph** where they provide a
comparable operation. The report describes the workloads, checks outputs before
timing, and records the R and package versions, hardware, BLAS, and repetitions.

Run the commands below from the root of this repository. Rendering the report
with the saved [full results](benchmark-results-full.rds) requires R,
`knitr`, `rmarkdown`, and Pandoc.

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

The full profile uses 20 repetitions per method in most scenarios and 200
for the three-state single power and stationary distribution. The quick
profile runs the same scenarios with three repetitions per method and writes
a separate results file.

```r
rmarkdown::render("benchmarks/benchmark.Rmd",
                  params = list(profile = "quick", refresh = TRUE),
                  output_file = "benchmark-quick.html")
```

Compare methods within the same scenario. Timing ratios depend on the
workload, hardware, and installed versions. The report gives medians and
interquartile ranges for elapsed time per call.
