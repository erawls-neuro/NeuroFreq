# Changelog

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
