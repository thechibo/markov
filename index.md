# markov

The `markov` R package fits and analyzes finite, discrete-time Markov
chains and quantifies uncertainty in their estimated characteristics.

## Features

- **Model fitting and simulation.** Fit first- and higher-order chains
  from one or more trajectories, select the model order, and simulate
  new trajectories.
- **Forecasting and diagnostics.** Forecast state occupancy from
  observed paths and compare fitted occupancy with observed frequencies.
- **Chain properties.** Analyze communicating classes, stationary
  distributions, mixing, hitting and absorption times, cumulative
  rewards, and state aggregation.
- **Reliability and availability.** Estimate reliability, availability,
  maintainability, failure rates, and mean times to failure and repair.
- **Statistical inference.** Test assumptions about order, transition
  probabilities, time homogeneity, and sojourn times. Use asymptotic
  covariance and confidence intervals or bootstrap inference for chain
  characteristics.

## Installation

Install the development version of `markov` from GitHub.

``` r

pak::pak("thechibo/markov")
```

## Documentation

- [Package
  vignette](https://thechibo.github.io/markov/articles/markov.html)
- [Function
  reference](https://thechibo.github.io/markov/reference/index.html)
- [Execution-time
  benchmarks](https://thechibo.github.io/markov/articles/benchmark.html)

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
