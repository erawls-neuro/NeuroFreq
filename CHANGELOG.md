# Changelog

## 2026-12-09

- Added opt-in Tukey bisquare aperiodic regression to `nf_specparam` and
  `nf_tfspecparam`. Use `'apRegression','bisquare'` for both the initial
  background estimate and the refit after peak subtraction. The existing
  estimator remains the default. This option works with either arithmetic
  mode and with fixed or knee backgrounds.

## 2026-12-08

- Changed the top-level arithmetic default from `'robust'` to `'standard'` across MATLAB and GNU Octave. For analyses that relied on the previous default, pass `'arithmetic','robust'` once at the pipeline entry point. The experimental mode is available for EEG methods validation.
- Added `rankDeficiency` choices `channels` and `pca` to ICA cleaning and preprocessing, with protected channel labels and explicit unsuccessful-stage reporting.
- Replaced the version-specific QR call with blocked economy QR and added rank-verified conditional-information channel rescue.
- Forwarded PCA dimensions to runica, Picard and AMICA and preserved rectangular subtraction residuals. Official ADJUST/MADE plus PCA now fails before processing with a named option conflict; published classifiers are not adapted or silently replaced.
- Added integrated channel/PCA, QC, provider, path-isolation and numerical regression tests. See [ICA rank handling](docs/ica-rank-options.md).
- Corrected installer verification of empty and multi-block Git blobs in MATLAB. The MATLAB regression runner now reports each failing test in a single run. Viewer checks use temporary copies of private sources, and the parallel regression requests the process-pool profile available in R2021a.
- Corrected the robust two-sided normal quantile for positive subnormal probabilities. Regression tests include independently calculated quantiles down to the smallest positive double.
- CI runs the real two-worker regression on R2025b. R2021a runs the ICA and other numerical checks. Its hosted batch license cannot start process workers. To exercise that additional test on a regular R2021a license with Parallel Computing Toolbox, run `nf_run(@test_nf_parallel_statistics_modes)` with the `tests` directory on the path.

## 2026-12-01

- Added the `arithmetic` keyword across numerical entry points. Select `'robust'` or `'standard'` for one call or a complete `nf_run` pipeline. Both modes retain the selected estimator, observation rules and permutation design.
- Added comparisons against direct formulas for all 35 arithmetic helpers and paired endpoint tests for preprocessing, TF, PAC, baseline normalization, spectral fitting, TFCE, regression, mixed models and viewer callbacks.
- Added a conventional signed TFCE path to the native kernel. Updated the source-site inventory, native candidate review and cross-runtime measurements.

## 2026-11-24

- Added Octave analysis, import, plotting and solver paths with per-site compatibility documentation.
- Integrated the robust arithmetic library and hardened numerical operations across signal, inference, preprocessing and visualization code.
- Replaced the external TFCE integral with a shared signed implementation; a mixed-sign cluster map could previously lose a negative seed.
- Added native kernels for signed cluster integration, compensated summation, scaled norms/RMS, QC windows, power/phase extraction and the spectral knee objective. See the [measured effects](docs/arithmetic/native.md).

## 2026-11-22

- Added `nf_install` for non-destructive updates and EEGLAB dependency setup.
- Fixed event timing and preserved trial, subject, and condition labels through rejection and aggregation.
- Fixed high-pass filtering and epoch artifact detection. Restored native `nfADJUST`.
- Fixed cross-trial leakage, time-frequency power and phase, PAC indexing, and spectral knee and peak fitting.
- Fixed permutation p-values, TFCE function calls, and group-model design handling.
- Updated the viewer, demos, and regression tests.
