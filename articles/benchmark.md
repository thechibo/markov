# Execution-time benchmarks

## Benchmark design

We compare execution times for `markov` functions with those of the
corresponding functions in `markovchain`, `DTMCPack`, `expm`, `igraph`,
and `Matrix`. We also time operations specific to `markov`.

We consider the following types of transition matrices:

- **Dense.** Most transitions have positive probability.
- **Ring.** We order the states in a circle. In one step, a state can
  stay put or move to the previous or next state in that order. The
  first and last states are neighbors.

We use small 3-state chains to measure the cost of short calls and
larger 64-state chains to see how execution time changes with size. We
use intermediate sizes where the workload calls for them. We use labels
to indicate the matrix type and state number. For example,
`dense16 | 1 x 10001 observations` denotes one simulated trajectory of
10,001 observations, including the starting state, on the dense 16-state
chain.

We vary the number and length of trajectories or the number of time
steps requested. Within each scenario, we give the methods the same
inputs and time any preparation, validation, and output conversion. We
check the results before timing. We calculate the median and quartiles
from 100 independently timed repetitions per method in each experiment.

> **Reading the tables.** To assess `markov`’s performance, look at the
> last column of the comparison tables. It divides each method’s median
> time by the reference median, usually `markov`’s. A ratio of 2 means
> the method took twice as long as the reference. A ratio below 1 means
> it was faster. The heading identifies the reference, and we omit the
> ratio when every value is 1.

We cover the exported reliability indicators and their available
inference routines. We leave parallel fitting, sparse powers, plotting,
and further inference workloads for future comparisons. A comparison
with `dtms` would require matching time grids, starting states, and
reward conventions. [dtms
documentation](https://cran.r-project.org/package=dtms).

The site and JSS manuscript report the archived measurements. The report
records the timed version of `markov` under session details. The
benchmark code uses the current package interface and can collect a
fresh set of timings.

## Simulation and fitting

### Simulation

We time any conversion needed to return one row of state labels per
path. The saved measurements predate indexed simulation returns. A
refreshed run includes conversion from the current indexed classes to
comparable label outputs.

| Scenario | Method | Median (ms) | P25 (ms) | P75 (ms) | Times markov median |
|----|----|----|----|----|----|
| dense16 \| 1 x 10001 observations | markov | 0.83 | 0.7744 | 0.8867 | 1 |
|  | markovchain | 10.22 | 9.985 | 10.56 | 12.31 |
|  | DTMCPack | 282.4 | 279.9 | 286.4 | 340.2 |
| dense16 \| 200 x 51 observations | markov | 0.8278 | 0.7643 | 0.9093 | 1 |
|  | markovchain | 27.4 | 26.89 | 28.46 | 33.11 |
|  | DTMCPack | 312.8 | 305.9 | 317.7 | 377.8 |
| ring64 \| 200 x 51 observations | markov | 1.04 | 0.9239 | 1.097 | 1 |
|  | markovchain | 44.76 | 43.72 | 48.63 | 43.04 |
|  | DTMCPack | 503.6 | 497.4 | 512.3 | 484.3 |

Path simulation. {.table .table .benchmark-table}

### Maximum-likelihood fitting

We fit one long path or 100 shorter independent paths for a 16-state
chain. We check the estimates against direct counts of within-path
transitions.

| Scenario | Method | Median (ms) | P25 (ms) | P75 (ms) | Times markov median |
|----|----|----|----|----|----|
| 1 x 100001 observations | markov | 12.91 | 10.59 | 13.44 | 1 |
|  | markovchain | 141.3 | 138.8 | 143.6 | 10.94 |
| 100 x 1001 observations | markov | 9.134 | 7.661 | 10.53 | 1 |
|  | markovchain | 77.21 | 73.92 | 81.37 | 8.453 |

First-order maximum-likelihood fitting on the 16-state chain. {.table
.table .benchmark-table}

## Stationarity calculations

### Transition-matrix powers

We compute $`P^{512}`$ and the consecutive powers $`P^0`$ through
$`P^{32}`$ for 3- and 64-state matrices.

| Scenario | Method | Median (ms) | P25 (ms) | P75 (ms) | Times markov median |
|----|----|----|----|----|----|
| 3 states \| single | markov | 0.0068 | 0.0042 | 0.0101 | 1 |
|  | markovchain | 0.9708 | 0.8666 | 0.9966 | 142.8 |
|  | expm | 0.0076 | 0.0059 | 0.0105 | 1.118 |
| 3 states \| consecutive | markov | 0.03235 | 0.01947 | 0.03623 | 1 |
|  | markovchain | 16.68 | 15.94 | 17.48 | 515.7 |
|  | expm | 0.0803 | 0.07268 | 0.08765 | 2.482 |
| 64 states \| single | markov | 1.425 | 1.384 | 1.475 | 1 |
|  | markovchain | 11.45 | 11.14 | 11.73 | 8.039 |
|  | expm | 2.519 | 2.475 | 2.704 | 1.768 |
| 64 states \| consecutive | markov | 5.13 | 4.709 | 5.224 | 1 |
|  | markovchain | 174.8 | 172.6 | 177.2 | 34.07 |
|  | expm | 27.78 | 27.23 | 28.35 | 5.416 |

Transition-matrix powers. {.table .table .benchmark-table}

### Stationary distribution

| Scenario | Method      | Median (ms) | P25 (ms) | P75 (ms) | Times markov median |
|----------|-------------|-------------|----------|----------|---------------------|
| dense3   | markov      | 0.0579      | 0.04845  | 0.06252  | 1                   |
|          | markovchain | 0.4846      | 0.4638   | 0.5272   | 8.37                |
|          | DTMCPack    | 0.05175     | 0.04197  | 0.0566   | 0.8938              |
| dense64  | markov      | 0.2473      | 0.2201   | 0.2801   | 1                   |
|          | markovchain | 4.806       | 4.631    | 5.751    | 19.43               |
|          | DTMCPack    | 0.49        | 0.464    | 0.5512   | 1.981               |
| ring64   | markov      | 0.2141      | 0.1807   | 0.2279   | 1                   |
|          | markovchain | 4.7         | 4.588    | 4.834    | 21.95               |
|          | DTMCPack    | 0.4998      | 0.4616   | 0.5761   | 2.334               |

Stationary distributions. {.table .table .benchmark-table}

### Transition and stationary covariance

We compare the covariance estimates on a 16-state chain. The one-step
covariance in
[`vcov_p()`](https://thechibo.github.io/markov/reference/vcov_p.md)
appears in both Gavrilopoulos et al. (2026) and Sadek and Limnios
(2002). The timed `vcov_p(k = 4L)` and
[`vcov_stat()`](https://thechibo.github.io/markov/reference/vcov_stat.md)
implement the matrix delta method of Gavrilopoulos et al. (2026),
Propositions 4 and 7, respectively. [Gavrilopoulos et
al. (2026)](https://arxiv.org/abs/2607.17161), [Sadek and Limnios
(2002)](https://doi.org/10.1081/STA-120014916).

| Scenario                 | Method | Median (ms) | P25 (ms) | P75 (ms) |
|--------------------------|--------|-------------|----------|----------|
| one-step probabilities   | markov | 0.4422      | 0.3736   | 0.4641   |
| four-step probabilities  | markov | 6.352       | 6.237    | 6.528    |
| stationary probabilities | markov | 0.5398      | 0.5253   | 0.5685   |

One-step, four-step, and stationary covariance. {.table .table
.benchmark-table}

## Chain structure and inference

### Mean first-passage time

We use two targets in a 16-state chain and report a mean for each
remaining starting state.

| Scenario | Method | Median (ms) | P25 (ms) | P75 (ms) | Times markov median |
|----|----|----|----|----|----|
| 16 states \| 2 targets | markov | 0.5395 | 0.5192 | 0.5705 | 1 |
|  | markovchain | 0.7904 | 0.755 | 0.8514 | 1.465 |

Mean first-passage time to two target states. {.table .table
.benchmark-table}

### Communicating classes and absorption probabilities

We use 3-, 16-, and 64-state chains with one transient class and two
absorbing states. The `igraph` timing includes graph construction and
conversion to state labels.

| Scenario | Method | Median (ms) | P25 (ms) | P75 (ms) | Times markov median |
|----|----|----|----|----|----|
| 3 states \| 3 classes | markov | 0.2009 | 0.1717 | 0.2245 | 1 |
|  | markovchain | 0.5127 | 0.4756 | 0.5736 | 2.553 |
|  | igraph | 0.9758 | 0.9192 | 1.068 | 4.858 |
| 16 states \| 3 classes | markov | 0.2188 | 0.194 | 0.2492 | 1 |
|  | markovchain | 0.8274 | 0.7359 | 0.8978 | 3.782 |
|  | igraph | 1.087 | 0.9611 | 1.174 | 4.969 |
| 64 states \| 3 classes | markov | 0.4469 | 0.4106 | 0.5014 | 1 |
|  | markovchain | 4.486 | 4.337 | 4.774 | 10.04 |
|  | igraph | 1.58 | 1.463 | 1.791 | 3.534 |

Communicating classes. {.table .table .benchmark-table}

| Scenario | Method | Median (ms) | P25 (ms) | P75 (ms) | Times markov median |
|----|----|----|----|----|----|
| 3 states \| 2 absorbing states | markov | 0.2679 | 0.2468 | 0.3014 | 1 |
|  | markovchain | 0.4835 | 0.4617 | 0.5436 | 1.805 |
| 16 states \| 2 absorbing states | markov | 0.3153 | 0.2913 | 0.3402 | 1 |
|  | markovchain | 0.737 | 0.7121 | 0.811 | 2.338 |
| 64 states \| 2 absorbing states | markov | 0.7224 | 0.6414 | 0.7567 | 1 |
|  | markovchain | 4.588 | 4.449 | 4.83 | 6.351 |

Absorption probabilities. {.table .table .benchmark-table}

### Additional chain and inference workloads

We time recurrence, mixing, occupation, rewards, and aggregation. We
also examine higher-order models and inference. For the 256-state sparse
solve, we include conversion to sparse storage in the `Matrix` timing.

We compare fixed-partition aggregation, expected visits and rewards, and
the Pearson order test with `markovchain`. We also use it to simulate
unequal-length paths and to simulate and forecast on the history chain.
Its higher-order fitting routine estimates a mixture transition
distribution model, while this benchmark fits a separate transition law
for each history. Its homogeneity test splits a single path into blocks.
We report standalone timings for the full-history fit, the test across
independent paths, model selection, and the multinomial bootstrap.

| Scenario | Method | Median (ms) | P25 (ms) | P75 (ms) | Times markov median |
|----|----|----|----|----|----|
| Mean recurrence time \| 16 states | markov | 0.2069 | 0.1771 | 0.2238 | 1 |
|  | markovchain | 0.7679 | 0.7433 | 0.8132 | 3.712 |
| Mixing time \| 16 states \| epsilon = 0.25 | markov | 0.6027 | 0.5624 | 0.6483 | 1 |
|  | markovchain | 1.276 | 1.203 | 1.357 | 2.117 |
| Aggregation \| 4 states \| 2 groups | markov | 0.4381 | 0.3998 | 0.4787 | 1 |
|  | markovchain | 0.9938 | 0.9738 | 1.105 | 2.268 |
| Expected visits \| 16 states \| step 32 | markov | 0.2303 | 0.208 | 0.2714 | 1 |
|  | markovchain | 1.357 | 1.303 | 1.522 | 5.892 |
| Expected rewards \| 16 states \| step 32 | markov | 0.1972 | 0.1726 | 0.2184 | 1 |
|  | markovchain | 0.7295 | 0.7023 | 0.7913 | 3.698 |
| Sparse exit solve \| 256 states \| sparse ring | markov | 8.919 | 8.539 | 9.951 | 1 |
|  | Matrix | 2.201 | 1.979 | 2.333 | 0.2468 |
| Unequal-length simulation \| 3 trajectories | markov | 0.4257 | 0.3849 | 0.4765 | 1 |
|  | markovchain | 1.752 | 1.551 | 1.933 | 4.115 |
| Higher-order simulation \| order 2 \| 1024 observations | markov | 0.4169 | 0.3909 | 0.4766 | 1 |
|  | markovchain | 1.916 | 1.859 | 2.017 | 4.596 |
| Higher-order fitting \| order 2 \| 3 trajectories | markov | 2.125 | 1.975 | 2.377 | 1 |
| Higher-order forecasting \| order 2 \| 4 steps | markov | 0.9857 | 0.8947 | 1.115 | 1 |
|  | markovchain | 3.034 | 2.684 | 3.433 | 3.078 |
| Model order selection \| BIC \| orders 0 to 2 | markov | 1.22 | 1.179 | 1.34 | 1 |
| Model order test \| Pearson \| order 1 versus 2 | markov | 1.059 | 0.9944 | 1.147 | 1 |
|  | markovchain | 1.119 | 1.078 | 1.199 | 1.057 |
| Homogeneity test \| 3 trajectories | markov | 1.077 | 1.044 | 1.189 | 1 |
| Bootstrap confidence intervals \| 8 multinomial resamples | markov | 4.089 | 3.829 | 4.475 | 1 |

Additional chain, simulation, and inference workloads. {.table .table
.benchmark-table}

## Reliability

### Point estimates across packages

We compare reliability and availability at step 128 and over consecutive
steps through 64 on 3- and 64-state chains.

| Scenario | Method | Median (ms) | P25 (ms) | P75 (ms) | Times markov median |
|----|----|----|----|----|----|
| dense3 \| single | markov | 0.01095 | 0.006475 | 0.01218 | 1 |
|  | markovchain | 1.03 | 0.9204 | 1.049 | 94.09 |
|  | expm | 0.0183 | 0.0134 | 0.02 | 1.671 |
| dense3 \| consecutive | markov | 0.0214 | 0.01245 | 0.02353 | 1 |
|  | markovchain | 32.41 | 31.73 | 33.46 | 1515 |
|  | expm | 0.275 | 0.2665 | 0.2976 | 12.85 |
|  | markovchain (first passage) | 0.7273 | 0.6945 | 0.7841 | 33.99 |
| dense64 \| single | markov | 0.1961 | 0.1866 | 0.2038 | 1 |
|  | markovchain | 10.5 | 10.33 | 10.86 | 53.52 |
|  | expm | 0.3232 | 0.3115 | 0.3302 | 1.648 |
| dense64 \| consecutive | markov | 0.09385 | 0.08052 | 0.1077 | 1 |
|  | markovchain | 351.3 | 349.1 | 354.6 | 3743 |
|  | expm | 10.87 | 10.76 | 10.99 | 115.8 |
|  | markovchain (first passage) | 313.7 | 311.5 | 316.4 | 3342 |

Reliability at a single step and over consecutive steps. {.table .table
.benchmark-table}

| Scenario | Method | Median (ms) | P25 (ms) | P75 (ms) | Times markov median |
|----|----|----|----|----|----|
| dense3 \| single | markov | 0.012 | 0.0081 | 0.0131 | 1 |
|  | markovchain | 0.9978 | 0.8825 | 1.018 | 83.15 |
|  | expm | 0.01405 | 0.01188 | 0.01723 | 1.171 |
| dense3 \| consecutive | markov | 0.02195 | 0.0095 | 0.0249 | 1 |
|  | markovchain | 32.56 | 31.8 | 33.51 | 1483 |
|  | expm | 0.3035 | 0.2877 | 0.3188 | 13.83 |
| dense64 \| single | markov | 1.189 | 1.097 | 1.205 | 1 |
|  | markovchain | 10.41 | 10.27 | 10.64 | 8.75 |
|  | expm | 2.009 | 1.916 | 2.102 | 1.689 |
| dense64 \| consecutive | markov | 0.2325 | 0.2174 | 0.2414 | 1 |
|  | markovchain | 347.5 | 344.9 | 350.2 | 1495 |
|  | expm | 69.98 | 69.48 | 71.02 | 301 |

Instantaneous availability at a single step and over consecutive steps.
{.table .table .benchmark-table}

| Scenario | Method      | Median (ms) | P25 (ms) | P75 (ms) | Times markov median |
|----------|-------------|-------------|----------|----------|---------------------|
| dense3   | markov      | 0.3779      | 0.3679   | 0.3992   | 1                   |
|          | markovchain | 0.5681      | 0.5185   | 0.5866   | 1.504               |
| dense64  | markov      | 0.6418      | 0.6142   | 0.7142   | 1                   |
|          | markovchain | 4.416       | 4.309    | 4.536    | 6.881               |

Mean time to failure. {.table .table .benchmark-table}

We also compare maintainability, down-state survival, and the
failure-time probability using `markovchain::firstPassageMultiple()`.
For stationary availability and mean time to repair, we use the
corresponding stationary-distribution and absorption-time routines. The
time-dependent indicators below use steps 1, 3, and 12 on 3- and
16-state chains. We report standalone timings for the remaining
indicators, for which we found no matching package function in this
comparison.

| Indicator | Scenario | Method | Median (ms) | P25 (ms) | P75 (ms) | Times markov median |
|----|----|----|----|----|----|----|
| main | dense3 | markov | 0.4756 | 0.4518 | 0.5133 | 1 |
|  |  | markovchain | 0.6241 | 0.5808 | 0.6569 | 1.312 |
|  | dense16 | markov | 0.5703 | 0.5232 | 0.623 | 1 |
|  |  | markovchain | 1.524 | 1.449 | 1.7 | 2.672 |
| dssc | dense3 | markov | 0.4092 | 0.3852 | 0.4374 | 1 |
|  |  | markovchain | 0.5936 | 0.5735 | 0.6546 | 1.451 |
|  | dense16 | markov | 0.4677 | 0.4248 | 0.549 | 1 |
|  |  | markovchain | 1.514 | 1.433 | 1.719 | 3.236 |
| ftp | dense3 | markov | 0.495 | 0.4675 | 0.5434 | 1 |
|  |  | markovchain | 0.6547 | 0.6208 | 0.7318 | 1.323 |
|  | dense16 | markov | 0.5474 | 0.5093 | 0.6335 | 1 |
|  |  | markovchain | 1.491 | 1.412 | 1.665 | 2.723 |
| savail | dense3 | markov | 0.3784 | 0.3546 | 0.4193 | 1 |
|  |  | markovchain | 0.5124 | 0.4866 | 0.564 | 1.354 |
|  |  | DTMCPack | 0.06005 | 0.05488 | 0.06978 | 0.1587 |
|  | dense16 | markov | 0.4103 | 0.3844 | 0.434 | 1 |
|  |  | markovchain | 0.7692 | 0.7416 | 0.825 | 1.875 |
|  |  | DTMCPack | 0.08135 | 0.0738 | 0.09443 | 0.1983 |
| mttr | dense3 | markov | 0.3861 | 0.3553 | 0.4294 | 1 |
|  |  | markovchain | 0.5445 | 0.5201 | 0.5991 | 1.41 |
|  | dense16 | markov | 0.4106 | 0.3859 | 0.4542 | 1 |
|  |  | markovchain | 0.7806 | 0.7592 | 0.8356 | 1.901 |
| dtiht | dense3 | markov | 0.5091 | 0.5018 | 0.5408 | 1 |
|  | dense16 | markov | 0.5859 | 0.5493 | 0.6041 | 1 |
| bmpf | dense3 | markov | 0.4093 | 0.4059 | 0.4322 | 1 |
|  | dense16 | markov | 0.4495 | 0.4393 | 0.4814 | 1 |
| rgf | dense3 | markov | 0.4214 | 0.4088 | 0.4505 | 1 |
|  | dense16 | markov | 0.4655 | 0.4451 | 0.4876 | 1 |

Additional reliability indicator point estimates. {.table .table
.benchmark-table}

### Kronecker-product method

The package implements the Kronecker-product method of Gavrilopoulos,
Trevezas, and Votsi (GTV) and the component-wise method of Sadek and
Limnios (SL) in
[`vcov_rel()`](https://thechibo.github.io/markov/reference/vcov_rel.md)
and `markov:::vcov_rel_sl()`, respectively. We compare the two methods
at steps 3 and 12 on 3-, 7-, and 16-state chains with a fixed initial
distribution. [Gavrilopoulos et
al. (2026)](https://arxiv.org/abs/2607.17161), [Sadek and Limnios
(2002)](https://doi.org/10.1081/STA-120014916).

| Scenario | Method | Median (ms) | P25 (ms) | P75 (ms) | Times GTV median |
|----|----|----|----|----|----|
| 3 states \| 2 up \| t = 3 | GTV | 0.55 | 0.5254 | 0.5845 | 1 |
|  | SL | 2.068 | 1.94 | 2.184 | 3.76 |
| 7 states \| 5 up \| t = 3 | GTV | 0.5975 | 0.5737 | 0.6573 | 1 |
|  | SL | 6.277 | 6.055 | 6.42 | 10.5 |
| 16 states \| 12 up \| t = 3 | GTV | 0.7779 | 0.6676 | 0.846 | 1 |
|  | SL | 94.73 | 93.78 | 95.5 | 121.8 |
| 3 states \| 2 up \| t = 12 | GTV | 0.7693 | 0.7269 | 0.8248 | 1 |
|  | SL | 2.31 | 2.219 | 2.463 | 3.003 |
| 7 states \| 5 up \| t = 12 | GTV | 0.8788 | 0.7552 | 0.9212 | 1 |
|  | SL | 13.38 | 13.24 | 13.72 | 15.23 |
| 16 states \| 12 up \| t = 12 | GTV | 1.048 | 0.943 | 1.128 | 1 |
|  | SL | 338.5 | 337.5 | 339.6 | 322.9 |

Reliability variance by covariance method. {.table .table
.benchmark-table}

| Scenario | GTV variance | GTV absolute error | SL absolute error |
|:---|:---|:---|:---|
| 3 states / 2 up / t = 3 | 4.784399e-01 | 1.11e-16 | 1.67e-16 |
| 7 states / 5 up / t = 3 | 1.588915e-01 | 0.00e+00 | 8.33e-17 |
| 16 states / 12 up / t = 3 | 5.274797e-01 | 1.11e-16 | 3.33e-16 |
| 3 states / 2 up / t = 12 | 2.576861e-02 | 3.47e-18 | 6.94e-18 |
| 7 states / 5 up / t = 12 | 1.508747e+00 | 2.22e-16 | 0.00e+00 |
| 16 states / 12 up / t = 12 | 2.239885e+00 | 4.44e-16 | 1.33e-15 |

Reliability variance and absolute error against the independent
reference. {.table style="width:100%;"}

![Runtime ratio by number of operational states with a separate line for
each
horizon.](benchmark_files/figure-html/reliability-variance-plot-1.png)

### Stationary spell and cycle means and joint availability covariance

We time spell and cycle means on 3-, 16-, and 64-state chains. On the
two smaller chains, we compare joint availability covariance at steps 0,
1, 3, and 12.

| Scenario        | Method | Median (ms) | P25 (ms) | P75 (ms) |
|-----------------|--------|-------------|----------|----------|
| dense3 \| MUT   | markov | 0.3411      | 0.3306   | 0.3651   |
| dense3 \| MDT   | markov | 0.3424      | 0.3338   | 0.3682   |
| dense3 \| MTBF  | markov | 0.3584      | 0.3263   | 0.364    |
| dense16 \| MUT  | markov | 0.3884      | 0.3718   | 0.4095   |
| dense16 \| MDT  | markov | 0.3727      | 0.366    | 0.3856   |
| dense16 \| MTBF | markov | 0.3847      | 0.3708   | 0.4086   |
| dense64 \| MUT  | markov | 0.8303      | 0.8147   | 0.8558   |
| dense64 \| MDT  | markov | 0.7071      | 0.6862   | 0.7266   |
| dense64 \| MTBF | markov | 0.7083      | 0.6906   | 0.729    |

Stationary spell and cycle means. {.table .table .benchmark-table}

| Scenario | Method | Median (ms) | P25 (ms) | P75 (ms) | Times Kronecker method median |
|----|----|----|----|----|----|
| dense3 | markov | 0.6585 | 0.6495 | 0.7046 | 1 |
|  | Sadek-Limnios | 0.6602 | 0.6516 | 0.6817 | 1.003 |
| dense16 | markov | 0.8859 | 0.8224 | 0.9419 | 1 |
|  | Sadek-Limnios | 1.498 | 1.414 | 1.726 | 1.691 |

Joint instantaneous availability covariance. {.table .table
.benchmark-table}

### Additional indicators and inference

We use the 3- and 16-state chains. We evaluate curves and intervals at
steps 1, 3, and 12 and time-dependent scalar variances at step 3. We
compare both variance methods where a Sadek–Limnios implementation is
available.

| Indicator | Scenario | Method | Median (ms) | P25 (ms) | P75 (ms) | Times markov median |
|----|----|----|----|----|----|----|
| main | dense3 | markov | 0.5899 | 0.5346 | 0.6316 | 1 |
|  |  | Sadek-Limnios | 2.215 | 1.94 | 2.317 | 3.755 |
|  | dense16 | markov | 0.754 | 0.6236 | 0.7969 | 1 |
|  |  | Sadek-Limnios | 24.12 | 23.72 | 24.81 | 31.99 |
| dssc | dense3 | markov | 0.5929 | 0.5504 | 0.6386 | 1 |
|  |  | Sadek-Limnios | 2.251 | 2.043 | 2.374 | 3.796 |
|  | dense16 | markov | 0.7384 | 0.6281 | 0.8083 | 1 |
|  |  | Sadek-Limnios | 24.07 | 23.72 | 24.67 | 32.6 |
| dtiht | dense3 | markov | 0.5513 | 0.5057 | 0.5649 | 1 |
|  | dense16 | markov | 1.819 | 1.79 | 1.93 | 1 |
| ftp | dense3 | markov | 0.5288 | 0.5221 | 0.5621 | 1 |
|  | dense16 | markov | 1.426 | 1.384 | 1.503 | 1 |
| bmpf | dense3 | markov | 0.6154 | 0.6028 | 0.6605 | 1 |
|  | dense16 | markov | 0.8755 | 0.8439 | 0.9349 | 1 |
| rgf | dense3 | markov | 0.8554 | 0.8438 | 0.916 | 1 |
|  | dense16 | markov | 1.184 | 1.102 | 1.224 | 1 |
| savail | dense3 | markov | 0.6328 | 0.6152 | 0.6819 | 1 |
|  | dense16 | markov | 0.7208 | 0.7095 | 0.7414 | 1 |
| mttf | dense3 | markov | 0.4834 | 0.4767 | 0.4964 | 1 |
|  | dense16 | markov | 0.6143 | 0.5884 | 0.6341 | 1 |
| mttr | dense3 | markov | 0.4619 | 0.4537 | 0.4718 | 1 |
|  | dense16 | markov | 0.5928 | 0.5742 | 0.6321 | 1 |

Additional reliability indicator variances. {.table .table
.benchmark-table}

| Indicator | Scenario | Method | Median (ms) | P25 (ms) | P75 (ms) |
|-----------|----------|--------|-------------|----------|----------|
| rel       | dense3   | markov | 1.387       | 1.353    | 1.493    |
|           | dense16  | markov | 1.684       | 1.618    | 1.796    |
| avail     | dense3   | markov | 1.109       | 1.059    | 1.178    |
|           | dense16  | markov | 1.249       | 1.215    | 1.361    |
| main      | dense3   | markov | 2.057       | 2.009    | 2.146    |
|           | dense16  | markov | 2.513       | 2.377    | 2.668    |
| dssc      | dense3   | markov | 1.936       | 1.903    | 2.077    |
|           | dense16  | markov | 2.378       | 2.273    | 2.507    |
| dtiht     | dense3   | markov | 2.235       | 2.01     | 2.399    |
|           | dense16  | markov | 6.159       | 5.984    | 6.591    |
| ftp       | dense3   | markov | 2.067       | 2.015    | 2.252    |
|           | dense16  | markov | 4.783       | 4.514    | 5.021    |
| bmpf      | dense3   | markov | 2.608       | 2.365    | 2.748    |
|           | dense16  | markov | 3.54        | 3.275    | 3.916    |
| rgf       | dense3   | markov | 3.353       | 3.104    | 3.761    |
|           | dense16  | markov | 4.31        | 4.051    | 4.812    |
| savail    | dense3   | markov | 1.172       | 1.147    | 1.248    |
|           | dense16  | markov | 1.281       | 1.256    | 1.376    |
| mttf      | dense3   | markov | 0.8664      | 0.8537   | 0.944    |
|           | dense16  | markov | 0.972       | 0.9546   | 1.024    |
| mttr      | dense3   | markov | 0.9857      | 0.9742   | 1.052    |
|           | dense16  | markov | 1.131       | 1.107    | 1.194    |

Asymptotic confidence intervals for reliability indicators. {.table
.table .benchmark-table}

## Fastest implementations

We count a win for each method with the lowest median in a scenario.
Ties count for both methods. We omit scenarios with only one timed
method.

| Category | Scenarios | Fastest implementations |
|:---|---:|:---|
| Simulation | 3 | markov (3) |
| Transition-matrix powers | 4 | markov (4) |
| Maximum-likelihood fitting | 2 | markov (2) |
| Stationary distribution | 3 | markov (2), DTMCPack (1) |
| Reliability | 4 | markov (4) |
| Instantaneous availability | 4 | markov (4) |
| Joint availability covariance | 2 | markov (Gavrilopoulos-Trevezas-Votsi) (2) |
| Additional reliability indicators | 10 | markov (8), DTMCPack (2) |
| Additional reliability indicator variances | 4 | markov (Gavrilopoulos-Trevezas-Votsi) (4) |
| Mean time to failure | 2 | markov (2) |
| Mean first-passage time | 1 | markov (1) |
| Communicating classes | 3 | markov (3) |
| Absorption probabilities | 3 | markov (3) |
| Reliability variance | 6 | markov (Gavrilopoulos–Trevezas–Votsi) (6) |
| Mean recurrence time | 1 | markov (1) |
| Mixing time | 1 | markov (1) |
| Aggregation | 1 | markov (1) |
| Expected visits | 1 | markov (1) |
| Expected rewards | 1 | markov (1) |
| Sparse exit solve | 1 | Matrix (1) |
| Unequal-length simulation | 1 | markov (1) |
| Higher-order simulation | 1 | markov (1) |
| Higher-order forecasting | 1 | markov (1) |
| Model order test | 1 | markov (1) |

Fastest implementations by benchmark category. {.table}

## References

- Gavrilopoulos, G., Trevezas, S., and Votsi, I. (2026). *Matrix
  asymptotic calculus for plug-in maximum likelihood estimators in
  finite Markov chains*. arXiv preprint 2607.17161v2.
  [Preprint](https://arxiv.org/abs/2607.17161v2).

- Sadek, A., and Limnios, N. (2002). *Asymptotic properties for maximum
  likelihood estimators for reliability and failure rates of Markov
  chains*. Communications in Statistics – Theory and Methods, 31(10),
  1837–1861. [Article](https://doi.org/10.1081/STA-120014916).

- Oikonomidis, I., Trevezas, S., and Votsi, I. (2026). *markov: Discrete
  Time Markov Chains*. R package. [Package
  site](https://thechibo.github.io/markov/).

- Spedicato, G. A. (2017). *Discrete Time Markov Chains with R*. The R
  Journal, 9(2), 84–104.
  [Article](https://doi.org/10.32614/RJ-2017-036).

- Nicholson, W. (2022). *DTMCPack: Suite of Functions Related to
  Discrete-Time Discrete-State Markov Chains*. R package. [Package
  record](https://doi.org/10.32614/CRAN.package.DTMCPack).

- Maechler, M., Dutang, C., and Goulet, V. (2026). *expm: Matrix
  Exponential, Log, ‘etc’*. R package. [Package
  record](https://doi.org/10.32614/CRAN.package.expm).

- Csardi, G. and Nepusz, T. (2006). *The igraph software package for
  complex network research*. InterJournal, Complex Systems, 1695.
  [Citation information](https://r.igraph.org/authors.html#citation).

- Bates, D., Maechler, M., and Jagan, M. (2026). *Matrix: Sparse and
  Dense Matrix Classes and Methods*. R package. [Package
  record](https://doi.org/10.32614/CRAN.package.Matrix).

- Mersmann, O. et al. (2024). *microbenchmark: Accurate Timing
  Functions*. R package. [Package
  record](https://doi.org/10.32614/CRAN.package.microbenchmark).

- Xie, Y. (2015). *Dynamic Documents with R and knitr*. Second edition.
  Chapman and Hall/CRC. [Package
  citation](https://yihui.org/knitr/#citation).

- Allaire, J. J. et al. (2026). *rmarkdown: Dynamic Documents for R*. R
  package. [Package
  record](https://doi.org/10.32614/CRAN.package.rmarkdown).

- Cheng, J. et al. (2025). *htmltools: Tools for HTML*. R package.
  [Package record](https://doi.org/10.32614/CRAN.package.htmltools).

- Osorio, F. and Ogueda, A. (2026). *fastmatrix: Fast Computation of
  Some Matrices Useful in Statistics*. R package. [Package
  record](https://doi.org/10.32614/CRAN.package.fastmatrix).

- Ushey, K. et al. (2026). *RcppParallel: Parallel Programming Tools for
  ‘Rcpp’*. R package. [Package
  record](https://doi.org/10.32614/CRAN.package.RcppParallel).

## Reproduction

We render from the `markov` repository root using the saved results. To
collect new timings, we set `refresh = TRUE`. [Benchmark source and
saved results](https://github.com/thechibo/markov/tree/main/benchmarks)

``` r

# Render the saved results.
rmarkdown::render("benchmarks/benchmark.Rmd")

# Install the benchmark dependencies and this checkout before remeasuring.
install.packages(c("boot", "fastmatrix", "Matrix", "nloptr", "markovchain",
                   "DTMCPack", "expm", "igraph", "microbenchmark",
                   "knitr", "rmarkdown"))
install.packages(".", repos = NULL, type = "source")
rmarkdown::render("benchmarks/benchmark.Rmd", params = list(refresh = TRUE))
```

Show or hide session details

| Setting | Value |
|:---|:---|
| Repetitions per method and scenario | 100 |
| Timed inputs | Raw transition matrix and initial distribution, or observed trajectories |
| Run started (UTC) | 2026-12-10 19:43:23 |
| markov native simulation registered | yes |
| markov native class finder registered | yes |
| markov native GTH registered | yes |
| markov native power registered | yes |
| markov native scalar power registered | yes |
| markov native operational curves | yes |
| markov native covariance and exit assembly | yes |
| OS | Windows 10 x64 build 26300 |
| Processor | Intel64 Family 6 Model 158 Stepping 10, GenuineIntel |
| Logical CPUs | 6 |
| OMP_NUM_THREADS | (unset) |
| OPENBLAS_NUM_THREADS | (unset) |
| MKL_NUM_THREADS | (unset) |
| VECLIB_MAXIMUM_THREADS | (unset) |
| BLIS_NUM_THREADS | (unset) |
| RCPP_PARALLEL_NUM_THREADS | (unset) |

Benchmark environment. {.table}

|                | Package        | Version |
|:---------------|:---------------|:--------|
| markov         | markov         | 0.8.0   |
| markovchain    | markovchain    | 1.2.1   |
| DTMCPack       | DTMCPack       | 0.1-3   |
| expm           | expm           | 1.0-1   |
| igraph         | igraph         | 2.3.4   |
| Matrix         | Matrix         | 1.7-5   |
| microbenchmark | microbenchmark | 1.5.0   |
| knitr          | knitr          | 1.51    |
| rmarkdown      | rmarkdown      | 2.31    |
| fastmatrix     | fastmatrix     | 0.6-6   |
| RcppParallel   | RcppParallel   | 6.2.1   |

Package versions used for the benchmark. {.table}

    ## R version 4.6.2 (2026-10-29 ucrt)
    ## Platform: x86_64-w64-mingw32/x64
    ## Running under: Windows 11 x64 (build 26300)
    ## 
    ## Matrix products: default
    ##   LAPACK version 3.12.1
    ## 
    ## locale:
    ## [1] LC_COLLATE=English_United States.utf8 
    ## [2] LC_CTYPE=English_United States.utf8   
    ## [3] LC_MONETARY=English_United States.utf8
    ## [4] LC_NUMERIC=C                          
    ## [5] LC_TIME=English_United States.utf8    
    ## 
    ## time zone: Europe/Athens
    ## tzcode source: internal
    ## 
    ## attached base packages:
    ## [1] stats     graphics  grDevices utils     datasets  methods   base     
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] Matrix_1.7-5         gtable_0.3.6         expm_1.0-1          
    ##  [4] jsonlite_2.0.0       dplyr_1.2.1          compiler_4.6.2      
    ##  [7] fastmatrix_0.6-6     tidyselect_1.2.1     Rcpp_1.1.1-1.1      
    ## [10] parallel_4.6.2       jquerylib_0.1.4      scales_1.4.0        
    ## [13] boot_1.3-32          yaml_2.3.12          fastmap_1.2.0       
    ## [16] lattice_0.23-1       ggplot2_4.0.3        R6_2.6.1            
    ## [19] microbenchmark_1.5.0 generics_0.1.4       igraph_2.3.4        
    ## [22] markov_0.8.0         knitr_1.51           tibble_3.3.1        
    ## [25] pillar_1.11.1        bslib_0.11.0         RColorBrewer_1.1-3  
    ## [28] rlang_1.2.0          cachem_1.1.0         xfun_0.58           
    ## [31] sass_0.4.10          S7_0.2.2             RcppParallel_6.2.1  
    ## [34] otel_0.2.0           cli_3.6.6            magrittr_2.0.5      
    ## [37] markovchain_1.2.1    digest_0.6.39        grid_4.6.2          
    ## [40] lifecycle_1.0.5      vctrs_0.7.3          evaluate_1.0.5      
    ## [43] glue_1.8.1           farver_2.1.2         DTMCPack_0.1-3      
    ## [46] stats4_4.6.2         rmarkdown_2.31       tools_4.6.2         
    ## [49] pkgconfig_2.0.3      htmltools_0.5.9
    ## 
    ## Most recent comparison additions (UTC): 2026-12-10 21:45:08
    ## R version 4.6.2 (2026-10-29 ucrt)
    ## Platform: x86_64-w64-mingw32/x64
    ## Running under: Windows 11 x64 (build 26300)
    ## 
    ## Matrix products: default
    ##   LAPACK version 3.12.1
    ## 
    ## locale:
    ## [1] LC_COLLATE=English_United States.utf8 
    ## [2] LC_CTYPE=English_United States.utf8   
    ## [3] LC_MONETARY=English_United States.utf8
    ## [4] LC_NUMERIC=C                          
    ## [5] LC_TIME=English_United States.utf8    
    ## 
    ## time zone: Europe/Athens
    ## tzcode source: internal
    ## 
    ## attached base packages:
    ## [1] stats     graphics  grDevices utils     datasets  methods   base     
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] Matrix_1.7-5         gtable_0.3.6         expm_1.0-1          
    ##  [4] jsonlite_2.0.0       dplyr_1.2.1          compiler_4.6.2      
    ##  [7] tidyselect_1.2.1     Rcpp_1.1.1-1.1       parallel_4.6.2      
    ## [10] jquerylib_0.1.4      scales_1.4.0         boot_1.3-32         
    ## [13] yaml_2.3.12          fastmap_1.2.0        lattice_0.23-1      
    ## [16] ggplot2_4.0.3        R6_2.6.1             microbenchmark_1.5.0
    ## [19] generics_0.1.4       igraph_2.3.4         markov_0.8.0        
    ## [22] knitr_1.51           tibble_3.3.1         pillar_1.11.1       
    ## [25] bslib_0.11.0         RColorBrewer_1.1-3   rlang_1.2.0         
    ## [28] cachem_1.1.0         xfun_0.58            sass_0.4.10         
    ## [31] S7_0.2.2             RcppParallel_6.2.1   otel_0.2.0          
    ## [34] cli_3.6.6            magrittr_2.0.5       markovchain_1.2.1   
    ## [37] digest_0.6.39        grid_4.6.2           lifecycle_1.0.5     
    ## [40] vctrs_0.7.3          evaluate_1.0.5       glue_1.8.1          
    ## [43] farver_2.1.2         DTMCPack_0.1-3       stats4_4.6.2        
    ## [46] rmarkdown_2.31       tools_4.6.2          pkgconfig_2.0.3     
    ## [49] htmltools_0.5.9
