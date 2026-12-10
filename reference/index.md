# Package index

## Models, fitting and simulation

- [`new_MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md)
  [`validate_MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md)
  [`MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md)
  [`is.MarkovChain()`](https://thechibo.github.io/markov/reference/MarkovChain.md)
  [`print(`*`<MarkovChain>`*`)`](https://thechibo.github.io/markov/reference/MarkovChain.md)
  [`new_MarkovChainList()`](https://thechibo.github.io/markov/reference/MarkovChain.md)
  [`validate_MarkovChainList()`](https://thechibo.github.io/markov/reference/MarkovChain.md)
  [`MarkovChainList()`](https://thechibo.github.io/markov/reference/MarkovChain.md)
  [`` `[`( ``*`<MarkovChainList>`*`)`](https://thechibo.github.io/markov/reference/MarkovChain.md)
  : Markov Chain (S3) Class
- [`new_StochMat()`](https://thechibo.github.io/markov/reference/StochMat.md)
  [`validate_StochMat()`](https://thechibo.github.io/markov/reference/StochMat.md)
  [`StochMat()`](https://thechibo.github.io/markov/reference/StochMat.md)
  [`is.StochMat()`](https://thechibo.github.io/markov/reference/StochMat.md)
  [`print(`*`<StochMat>`*`)`](https://thechibo.github.io/markov/reference/StochMat.md)
  : Stochastic Matrix Class
- [`new_StochVec()`](https://thechibo.github.io/markov/reference/StochVec.md)
  [`validate_StochVec()`](https://thechibo.github.io/markov/reference/StochVec.md)
  [`StochVec()`](https://thechibo.github.io/markov/reference/StochVec.md)
  [`is.StochVec()`](https://thechibo.github.io/markov/reference/StochVec.md)
  [`print(`*`<StochVec>`*`)`](https://thechibo.github.io/markov/reference/StochVec.md)
  : Stochastic Vector Class
- [`fit()`](https://thechibo.github.io/markov/reference/fit.md) :
  Estimate a Markov Chain from One or More Trajectories
- [`path()`](https://thechibo.github.io/markov/reference/path.md)
  [`as.path()`](https://thechibo.github.io/markov/reference/path.md)
  [`` `[`( ``*`<markov_path>`*`)`](https://thechibo.github.io/markov/reference/path.md)
  [`length(`*`<markov_path>`*`)`](https://thechibo.github.io/markov/reference/path.md)
  [`as.ts(`*`<markov_path>`*`)`](https://thechibo.github.io/markov/reference/path.md)
  : Indexed Markov Chain Path
- [`paths()`](https://thechibo.github.io/markov/reference/paths.md)
  [`` `[`( ``*`<markov_paths>`*`)`](https://thechibo.github.io/markov/reference/paths.md)
  [`` `[[`( ``*`<markov_paths>`*`)`](https://thechibo.github.io/markov/reference/paths.md)
  [`as.list(`*`<markov_paths>`*`)`](https://thechibo.github.io/markov/reference/paths.md)
  [`as.matrix(`*`<markov_paths>`*`)`](https://thechibo.github.io/markov/reference/paths.md)
  [`dim(`*`<markov_paths>`*`)`](https://thechibo.github.io/markov/reference/paths.md)
  [`dimnames(`*`<markov_paths>`*`)`](https://thechibo.github.io/markov/reference/paths.md)
  [`length(`*`<markov_paths>`*`)`](https://thechibo.github.io/markov/reference/paths.md)
  [`print(`*`<markov_paths>`*`)`](https://thechibo.github.io/markov/reference/paths.md)
  [`rbind(`*`<markov_paths>`*`)`](https://thechibo.github.io/markov/reference/paths.md)
  : Aligned Markov Chain Paths
- [`fit_parallel()`](https://thechibo.github.io/markov/reference/fit_parallel.md)
  : Simulate and Estimate Markov Chain Functionals
- [`trans_counts()`](https://thechibo.github.io/markov/reference/trans_counts.md)
  : Count Observed Transitions
- [`sim()`](https://thechibo.github.io/markov/reference/sim.md) :
  Simulate Markov Chain Trajectories
- [`aggr()`](https://thechibo.github.io/markov/reference/aggr.md) :
  Aggregate Markov Chain States
- [`summary(`*`<MarkovChain>`*`)`](https://thechibo.github.io/markov/reference/summary.MarkovChain.md)
  [`print(`*`<summary.MarkovChain>`*`)`](https://thechibo.github.io/markov/reference/summary.MarkovChain.md)
  : Summarize a Markov Chain
- [`logLik(`*`<MarkovChain>`*`)`](https://thechibo.github.io/markov/reference/logLik.MarkovChain.md)
  [`AIC(`*`<MarkovChain>`*`)`](https://thechibo.github.io/markov/reference/logLik.MarkovChain.md)
  [`BIC(`*`<MarkovChain>`*`)`](https://thechibo.github.io/markov/reference/logLik.MarkovChain.md)
  : Conditional Likelihood for Markov Chain Trajectories
- [`select_order()`](https://thechibo.github.io/markov/reference/select_order.md)
  : Select the Order of a Markov Chain
- [`nstates()`](https://thechibo.github.io/markov/reference/nstates.md)
  : Number of States
- [`set_state_names()`](https://thechibo.github.io/markov/reference/state_names.md)
  [`get_state_names()`](https://thechibo.github.io/markov/reference/state_names.md)
  [`get_histories()`](https://thechibo.github.io/markov/reference/state_names.md)
  : Get State or History Names
- [`opaque2`](https://thechibo.github.io/markov/reference/opaque2.md) :
  Maize Opaque-2 Genomic DNA Sequence

## Forecasting and chain properties

- [`predict(`*`<MarkovChain>`*`)`](https://thechibo.github.io/markov/reference/predict.MarkovChain.md)
  : Predict Future States from Observed Paths
- [`state_prob()`](https://thechibo.github.io/markov/reference/state_prob.md)
  : Forecast State Occupancy
- [`visits_mean()`](https://thechibo.github.io/markov/reference/visits_mean.md)
  : Expected State Visits
- [`reward_mean()`](https://thechibo.github.io/markov/reference/reward_mean.md)
  : Expected Cumulative State Reward
- [`plot_fit()`](https://thechibo.github.io/markov/reference/plot_fit.md)
  : Plot Observed and Fitted State Occupancy
- [`plot(`*`<MarkovChain>`*`)`](https://thechibo.github.io/markov/reference/plot.MarkovChain.md)
  [`plot(`*`<StochMat>`*`)`](https://thechibo.github.io/markov/reference/plot.MarkovChain.md)
  : Plot a Markov Chain Transition Graph
- [`trans_edges()`](https://thechibo.github.io/markov/reference/trans_edges.md)
  : List Transitions in a Markov Chain
- [`stat()`](https://thechibo.github.io/markov/reference/stat.md) :
  Stationary Distribution of a Markov Chain
- [`stat_on_class()`](https://thechibo.github.io/markov/reference/stat_on_class.md)
  : Stationary Distribution on a Recurrent Class
- [`kp()`](https://thechibo.github.io/markov/reference/kp.md) : Matrix
  Kronecker Product
- [`Pdecomp()`](https://thechibo.github.io/markov/reference/Pdecomp.md)
  : Eigendecomposition of a Transition Matrix
- [`Ppower()`](https://thechibo.github.io/markov/reference/Ppower.md)
  [`` `%^%` ``](https://thechibo.github.io/markov/reference/Ppower.md) :
  Powers of a Transition Matrix
- [`abs_prob()`](https://thechibo.github.io/markov/reference/absorption.md)
  [`abs_mean()`](https://thechibo.github.io/markov/reference/absorption.md)
  : Absorption Probabilities and Mean Times
- [`hit_before()`](https://thechibo.github.io/markov/reference/hit_before.md)
  : Probability of Reaching One Set Before Another
- [`hit_prob()`](https://thechibo.github.io/markov/reference/hitting.md)
  [`hit_at()`](https://thechibo.github.io/markov/reference/hitting.md)
  [`hit_mean()`](https://thechibo.github.io/markov/reference/hitting.md)
  : Hitting Probabilities and Times
- [`rec_mean()`](https://thechibo.github.io/markov/reference/rec_mean.md)
  : Mean Recurrence Time
- [`solve_exit()`](https://thechibo.github.io/markov/reference/solve_exit.md)
  : Solve a Markov Chain Exit System by Gaussian Elimination
- [`mc_classes()`](https://thechibo.github.io/markov/reference/mc_classes.md)
  : Communicating Classes
- [`rec_classes()`](https://thechibo.github.io/markov/reference/state_classes.md)
  [`trans_classes()`](https://thechibo.github.io/markov/reference/state_classes.md)
  [`rec_states()`](https://thechibo.github.io/markov/reference/state_classes.md)
  [`trans_states()`](https://thechibo.github.io/markov/reference/state_classes.md)
  [`abs_states()`](https://thechibo.github.io/markov/reference/state_classes.md)
  : Recurrent, Transient, and Absorbing States
- [`is_accessible()`](https://thechibo.github.io/markov/reference/is_accessible.md)
  : Test State Accessibility
- [`is_com_class()`](https://thechibo.github.io/markov/reference/is_com_class.md)
  : Validate a Communicating Class
- [`is_irreducible()`](https://thechibo.github.io/markov/reference/is_irreducible.md)
  : Test Whether a Markov Chain is Irreducible
- [`is_rec_class()`](https://thechibo.github.io/markov/reference/is_rec_class.md)
  : Identify a Recurrent Class
- [`is_reversible()`](https://thechibo.github.io/markov/reference/is_reversible.md)
  : Test Detailed Balance
- [`period()`](https://thechibo.github.io/markov/reference/period.md) :
  Period of an Irreducible Chain
- [`mix_time()`](https://thechibo.github.io/markov/reference/mix_time.md)
  : Total Variation Mixing Time

## Reliability and availability

- [`rel()`](https://thechibo.github.io/markov/reference/rel.md) :
  Reliability of a Markov Chain
- [`avail()`](https://thechibo.github.io/markov/reference/avail.md) :
  Instantaneous Availability of a Markov Chain
- [`savail()`](https://thechibo.github.io/markov/reference/savail.md) :
  Stationary Availability of a Markov Chain
- [`mttf()`](https://thechibo.github.io/markov/reference/mttf.md) : Mean
  Time to Failure
- [`mttr()`](https://thechibo.github.io/markov/reference/mttr.md) : Mean
  Time to Repair
- [`mut()`](https://thechibo.github.io/markov/reference/mut.md)
  [`mdt()`](https://thechibo.github.io/markov/reference/mut.md)
  [`mtbf()`](https://thechibo.github.io/markov/reference/mut.md) : Mean
  Up Time, Mean Down Time, and Mean Time Between Failures
- [`main()`](https://thechibo.github.io/markov/reference/main.md) :
  Maintainability of a Markov Chain
- [`dtiht()`](https://thechibo.github.io/markov/reference/dtiht.md) :
  Discrete-Time Intensity of Hitting Down
- [`dssc()`](https://thechibo.github.io/markov/reference/dssc.md) :
  Down-State Survival Curve of a Markov Chain
- [`ftp()`](https://thechibo.github.io/markov/reference/ftp.md) :
  Failure-Time Probability of a Markov Chain
- [`bmpf()`](https://thechibo.github.io/markov/reference/bmpf.md) : BMP
  Failure Rate of a Markov Chain
- [`rgf()`](https://thechibo.github.io/markov/reference/rgf.md) : RG
  Failure Rate of a Markov Chain

## Tests and uncertainty

- [`test_const()`](https://thechibo.github.io/markov/reference/test_const.md)
  : Test Constancy of Markov Transition Probabilities across Time
- [`test_homog()`](https://thechibo.github.io/markov/reference/test_homog.md)
  : Test Homogeneity of Markov Transition Probabilities across Groups
- [`test_order()`](https://thechibo.github.io/markov/reference/test_order.md)
  : Test the Order of a Markov Chain
- [`test_prob()`](https://thechibo.github.io/markov/reference/test_prob.md)
  : Test Specified Markov Transition Probabilities
- [`test_sojourn()`](https://thechibo.github.io/markov/reference/test_sojourn.md)
  : Test Geometric Sojourn Times
- [`sojourn_summary()`](https://thechibo.github.io/markov/reference/sojourn_summary.md)
  : Summarize Sojourn Times in a Markov Chain
- [`boot_mc()`](https://thechibo.github.io/markov/reference/boot_mc.md)
  : Bootstrap Confidence Intervals for a Markov Chain
- [`ci_avail()`](https://thechibo.github.io/markov/reference/ci_avail.md)
  : Asymptotic Confidence Intervals for Availability
- [`ci_bmpf()`](https://thechibo.github.io/markov/reference/ci_bmpf.md)
  : Asymptotic Confidence Intervals for BMP Failure Rate
- [`ci_dssc()`](https://thechibo.github.io/markov/reference/ci_dssc.md)
  : Asymptotic Confidence Intervals for Down-State Survival
- [`ci_dtiht()`](https://thechibo.github.io/markov/reference/ci_dtiht.md)
  : Asymptotic Confidence Intervals for Discrete-Time Intensity
- [`ci_ftp()`](https://thechibo.github.io/markov/reference/ci_ftp.md) :
  Asymptotic Confidence Intervals for Failure-Time Probability
- [`ci_main()`](https://thechibo.github.io/markov/reference/ci_main.md)
  : Asymptotic Confidence Intervals for Maintainability
- [`ci_mttf()`](https://thechibo.github.io/markov/reference/ci_mttf.md)
  : Asymptotic Confidence Intervals for Mean Time to Failure
- [`ci_mttr()`](https://thechibo.github.io/markov/reference/ci_mttr.md)
  : Asymptotic Confidence Intervals for Mean Time to Repair
- [`ci_p()`](https://thechibo.github.io/markov/reference/ci_p.md) :
  Confidence Intervals for Transition Probabilities
- [`ci_pk()`](https://thechibo.github.io/markov/reference/ci_pk.md) :
  Confidence Intervals for k-Step Transition Probabilities
- [`ci_rel()`](https://thechibo.github.io/markov/reference/ci_rel.md) :
  Asymptotic Confidence Intervals for Reliability
- [`ci_rgf()`](https://thechibo.github.io/markov/reference/ci_rgf.md) :
  Asymptotic Confidence Intervals for RG Failure Rate
- [`ci_savail()`](https://thechibo.github.io/markov/reference/ci_savail.md)
  : Asymptotic Confidence Intervals for Stationary Availability
- [`ci_stat()`](https://thechibo.github.io/markov/reference/ci_stat.md)
  : Confidence Intervals for Stationary Probabilities
- [`ci_state_prob()`](https://thechibo.github.io/markov/reference/ci_state_prob.md)
  : Confidence Intervals for State Occupancy Forecasts
- [`vcov_avail()`](https://thechibo.github.io/markov/reference/vcov_avail.md)
  : Asymptotic Covariance of Instantaneous Availability
- [`vcov_avail_sl()`](https://thechibo.github.io/markov/reference/vcov_avail_sl.md)
  : Component-wise Reference for Instantaneous Availability Covariance
- [`vcov_bmpf()`](https://thechibo.github.io/markov/reference/vcov_bmpf.md)
  : Asymptotic Variance of the BMP Failure Rate
- [`vcov_dssc()`](https://thechibo.github.io/markov/reference/vcov_dssc.md)
  : Asymptotic Variance of Down-State Survival
- [`vcov_dssc_sl()`](https://thechibo.github.io/markov/reference/vcov_dssc_sl.md)
  : Component-wise Reference for Down-State Survival Variance
- [`vcov_dtiht()`](https://thechibo.github.io/markov/reference/vcov_dtiht.md)
  : Asymptotic Variance of the Discrete-Time Intensity
- [`vcov_ftp()`](https://thechibo.github.io/markov/reference/vcov_ftp.md)
  : Asymptotic Variance of the Failure-Time Probability
- [`vcov_main()`](https://thechibo.github.io/markov/reference/vcov_main.md)
  : Asymptotic Variance of Maintainability
- [`vcov_main_sl()`](https://thechibo.github.io/markov/reference/vcov_main_sl.md)
  : Component-wise Reference for Maintainability Variance
- [`vcov_p()`](https://thechibo.github.io/markov/reference/vcov_p.md) :
  Asymptotic Variance-Covariance of the Transition Probability Vector
- [`vcov_pk()`](https://thechibo.github.io/markov/reference/vcov_pk.md)
  : Asymptotic Covariance Matrix for k-Step Transition Probabilities
- [`vcov_rel()`](https://thechibo.github.io/markov/reference/vcov_rel.md)
  : Asymptotic Variance of Reliability
- [`vcov_rel_sl()`](https://thechibo.github.io/markov/reference/vcov_rel_sl.md)
  : Component-wise Reference for Reliability Variance
- [`vcov_rgf()`](https://thechibo.github.io/markov/reference/vcov_rgf.md)
  : Asymptotic Variance of the RG Failure Rate
- [`vcov_savail()`](https://thechibo.github.io/markov/reference/vcov_savail.md)
  : Asymptotic Variance of Stationary Availability
- [`vcov_stat()`](https://thechibo.github.io/markov/reference/vcov_stat.md)
  : Asymptotic Variance-Covariance Matrix of the stationary distribution
  MLE
- [`var_mttf()`](https://thechibo.github.io/markov/reference/var_mttf.md)
  : Asymptotic Variance of the Mean-Time-to-Failure Estimator
- [`var_mttr()`](https://thechibo.github.io/markov/reference/var_mttr.md)
  : Asymptotic Variance of the Mean-Time-to-Repair Estimator

## Utilities

- [`cron()`](https://thechibo.github.io/markov/reference/cron.md) :
  Kronecker Delta Vector
- [`is_positive_integer()`](https://thechibo.github.io/markov/reference/positive_integer.md)
  [`as_positive_integer()`](https://thechibo.github.io/markov/reference/positive_integer.md)
  : Validate or Coerce Positive Integer Values
