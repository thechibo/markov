
<!-- README.md is generated from README.Rmd. Please edit that file -->

# markov <img src="man/figures/logo.png" align="right" width="120" alt="markov package logo" />

<!-- badges: start -->

[![License: GPL \>=
3](https://img.shields.io/badge/License-GPL%20%3E%3D%203-blue.svg)](https://www.gnu.org/licenses/gpl-3.0.html)
[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![R-CMD-check](https://github.com/thechibo/markov/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/thechibo/markov/actions/workflows/R-CMD-check.yaml)
[![Codecov test
coverage](https://codecov.io/gh/thechibo/markov/graph/badge.svg)](https://app.codecov.io/gh/thechibo/markov)
<!-- badges: end -->

## Introduction

The `markov` R package provides tools for statistical inference on
finite, discrete-time Markov chains and the analysis of system
reliability.

### Key Features

- Construct and work with a markov chain (simulation, estimation,
  computation of stationary distribution and others).
- Calculate reliability measures, their asymptotic variance, and
  construct asymptotic confidence intervals.
- Perform hypothesis testing.

## Installation

You can install the development version of `markov` from github by
running the following line of code:

``` r
 pak::pak("thechibo/markov")
```

More details can be found in the [markov Github
repository](https://github.com/thechibo/markov "markov Github repository").

## Documentation

Detailed documentation, along with reproducible examples, can be found
in the package vignette
`vignette(topic = "markov", package = "markov")`.

The `benchmarks/` directory in the [source repository](https://github.com/thechibo/markov)
contains reproduction instructions and timing results for comparisons with other R packages.

## Team

The `markov` package is developed and maintained by:

- [Irene
  Votsi](https://votsiire.jimdofree.com/ "Irene Votsi Homepage") - LIEC,
  CNRS, Université de Lorraine
- [Samis
  Trevezas](http://scholar.uoa.gr/strevezas/ "Samis Trevezas Homepage") -
  Department of Mathematics, National and Kapodistrian University of
  Athens
- [Ioannis
  Oikonomidis](http://users.uoa.gr/~goikon/ "Ioannis Oikonomidis Homepage") -
  Department of Mathematics, National and Kapodistrian University of
  Athens
