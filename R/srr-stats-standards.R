#' Open statistical software standards
#'
#' General and Time Series standards from rOpenSci's statistical
#' software review. Run srr::srr_stats_pre_submit(".") from the package
#' root. Evidence for addressed standards is kept next to the relevant
#' code, documentation or tests.
#'
#' @srrstats {G1.6} benchmarks/benchmark.Rmd reproduces elapsed-time comparisons
#'   against markovchain, DTMCPack, expm, and igraph. The benchmark directory
#'   includes reproduction instructions and full results with session details.
#' @srrstats {G2.6} State preprocessing preserves labels and normalizes dates,
#'   date-times and durations before pooling trajectories or matching the
#'   alphabet. Counts and probabilities use numeric validators that reject
#'   incompatible classes. Tests cover equivalent representations and errors.
#' @srrstats {G2.9} State-name assignment and path indexing report generated
#'   labels or steps. Temporal state conversion, factor pooling and matrix
#'   coercion report discarded class, ordering or index metadata. Tests also
#'   check that explicit labels and retained time indices need no diagnostic.
#' @srrstats {G2.15} Stochastic matrix validation checks for missing values
#'   before computing the range. Aggregation summarizes validated row
#'   probabilities, and bootstrap summaries filter nonfinite replicates.
#' @srrstats {G3.0} Probability normalization and sampling-grid comparisons
#'   use explicit roundoff policies in R and C. Counts, integer indices,
#'   state-label identity and the sign of a probability retain exact semantics.
#'   Numerical comparison tests exercise roundoff and rare transitions.
#' @srrstats {G3.1} Confidence interval functions accept user-supplied
#'   variances, covariance matrices or covariance functions through vcov.
#' @srrstats {G3.1a} The interval help documents the covariance scale, argument
#'   order and result layout. ci_rel() shows how to supply an alternative
#'   covariance function, and ci_p() shows how to supply a matrix.
#' @srrstats {G5.2} Tests demonstrate errors, warnings and messages at public
#'   entry points and on defensive solver paths.
#' @srrstats {G5.2a} Shared validators emit a diagnostic for a common failure.
#'   Distinct failures have distinct diagnostic text.
#' @srrstats {G5.2b} Tests trigger R diagnostic sites and compare conditions
#'   with expected messages. test-06_diagnostics.R also checks returned fits
#'   after warnings and exercises defensive native input checks.
#' @srrstats {G5.3} Tests check finite results for fitted chains, numerical
#'   and graph operations, reliability, forecasts, inference and bootstrap
#'   summaries on inputs for which the results are expected to be finite.
#' @srrstatsTODO {TS1.0} The indexed path and paths interfaces use as.path()
#'   for single-trajectory coercion, including from univariate ts. Default
#'   coercion interprets unindexed observations as consecutive. Seek
#'   editorial agreement on retaining this compatibility interface.
#' @srrstatsTODO {TS5.6} plot_fit() draws pointwise confidence limits for
#'   fitted probabilities when the training transition count is supplied.
#'   Default forecast distribution limits remain open.
#' @noRd
NULL

#' NA_standards
#'
#' @srrstatsNA {G2.7} Tabular trajectory input is an atomic matrix with one
#'   path per row. Data-frame columns do not define trajectories.
#' @srrstatsNA {G2.8} The package does not accept data-frame-like inputs.
#'   Matrix rows and trajectory lists use the common observed_paths() encoder.
#' @srrstatsNA {G2.10} No data-frame-like trajectory columns are extracted.
#' @srrstatsNA {G2.11} The trajectory interface does not use data-frame-like
#'   objects with custom column classes.
#' @srrstatsNA {G2.12} The interface uses lists of complete paths and atomic
#'   matrices. Data-frame list columns are outside that contract.
#' @srrstatsNA {G2.14b} Deleting observations within a path changes the implied
#'   adjacency and can bias transition counts.
#' @srrstatsNA {G2.14c} Imputation would introduce unobserved transitions and
#'   requires a separate observation model.
#' @srrstatsNA {G4.0} The API returns objects or draws on the active graphics
#'   device and accepts no result filenames.
#' @srrstatsNA {G5.1} Generated test data appear inline in public test code.
#'   The empirical sequence used by tests ships as opaque2.
#' @srrstatsNA {G5.4c} Reference tests use executable analytical or
#'   componentwise calculations and require no stored published tables.
#' @srrstatsNA {G5.10} The current statistical regression tests are short
#'   enough for the standard suite.
#' @srrstatsNA {G5.11} Tests generate small inputs locally and use the bundled
#'   data, with no external assets.
#' @srrstatsNA {G5.11a} The statistical regression tests make no data
#'   downloads.
#' @srrstatsNA {G5.12} The statistical regression tests require no separate
#'   extended-test setup.
#' @srrstatsNA {TS1.7} Time is an integer count of transitions on a regular
#'   grid, without physical time units.
#' @srrstatsNA {TS1.8} The model advances in observation steps and performs no
#'   calendar arithmetic.
#' @srrstatsNA {TS2.1c} The observed-data likelihood sums over unobserved
#'   states without imputing their values.
#' @srrstatsNA {TS2.4b} Transforming a numeric series to stationarity does not
#'   address the time-homogeneous categorical transition law.
#' @srrstatsNA {TS2.5} The package works with covariance of transition
#'   estimates and has no autocovariance matrix indexed by observation time or
#'   lag.
#' @srrstatsNA {TS2.6} There are no autocovariance matrices or physical time
#'   units in the transition-parameter covariance calculations.
#' @srrstatsNA {TS3.3b} The documentation provides the standard-error-based
#'   filtering option under TS3.3a.
#' @srrstatsNA {TS4.0a} Simulation creates a fresh series from a fitted model
#'   and uses the output form described under TS4.0b.
#' @srrstatsNA {TS4.1} Trajectories use observation steps without user-supplied
#'   physical units.
#' @srrstatsNA {TS4.4} Forecasts use the fitted transition law without
#'   stationarity transformations of observations.
#' @srrstatsNA {TS4.5} There are no stationarity transformations to undo.
#' @srrstatsNA {TS4.5a} There is no transformed observation scale in the
#'   forecast workflow.
#' @srrstatsNA {TS4.5b} Forecasts directly use the original state labels.
#' @srrstatsNA {TS4.5c} The forecast workflow applies no stationarity
#'   transformation.
#' @srrstatsNA {TS4.6a} The implemented uncertainty output is the point
#'   estimate and its standard error under TS4.6b.
#' @srrstatsNA {TS4.6c} Forecasts offer the more specific point estimate and
#'   standard error under TS4.6b.
#' @srrstatsNA {TS4.7b} The package follows TS4.7a and returns a forecast
#'   without the observed series.
#' @srrstatsNA {TS4.7c} The package follows TS4.7a and omits the observed
#'   series from the forecast table.
#' @srrstatsNA {TS5.4} Transition and occupancy plots have no frequency axis.
#' @srrstatsNA {TS5.5} The occupancy diagnostic plots complete paths and
#'   rejects missing states during validation.
#' @noRd
NULL
