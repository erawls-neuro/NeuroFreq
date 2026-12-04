# Changelog

## Development branch (untested)

Initialization now publishes local settings and calibration profiles. Resource APIs return one structured output, and profile migration preserves edited settings while applying the current local resource schema.

Introduces the collision-aware installer, local initialization and sandbox, native repair, first-use compute calibration, and experimental GPU routing. See `docs/deployment/README.md` for supported operations and hardware validation status.

The vendor MEX now benchmarks Fourier transforms, analytic signals, convolution, dense real and complex matrix multiplication, Cholesky factors, triangular solves, singular values and axis permutations. Each candidate is qualified by library, physical device, precision and workload. Robust and standard arithmetic retain CPU-reference rounding by default. Set `policy.allowNonBitwiseOperations` for rounded transforms/solvers and `policy.allowNonBitwiseGemm` for products. After updating, run `nf_resources('recalibrate')` to qualify the new binary. See the [provider matrix](docs/deployment/vendor-libraries.md).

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
