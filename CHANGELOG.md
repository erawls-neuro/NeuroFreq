# Changelog

## Development branch (untested)

Introduces the collision-aware installer, local initialization and sandbox, native repair, first-use compute calibration, and experimental GPU routing. See `docs/deployment/README.md` for supported operations and hardware validation status.

GPU products now go through a single C++ MEX gateway with dynamically loaded cuBLAS, rocBLAS, MPS and CLBlast adapters. In-process measurements replace the retired executable-worker timings. Generic N-D permutations and FFTs use the host implementation. Existing machine policies can be requalified with `nf_resources('recalibrate')`.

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
