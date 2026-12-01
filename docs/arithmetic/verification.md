# Release verification

The release checks ran through NeuroFreq entry points on x86-64 Linux. The suite included all `test_*.m` files in `tests`, once per configuration. `test_nf_install` manages its own isolated repository fixtures. The other tests ran under `nf_run`. [.tsv results](verification.tsv) give the per-test status for each configuration.

| Runtime | Numeric backends and packages |
|---|---|
| GNU Octave 9.4.0, M-files | signal 1.4.6, statistics 1.7.3, optim 1.6.2, io 2.6.4, tablicious 0.4.7. R 4.5.0 with lme4 1.1-37 for Gaussian mixed models. |
| GNU Octave 9.4.0, native | Same packages, with all 25 native kernels compiled from this checkout. Tests with explicit per-backend comparisons exercised both implementations. |
| GNU Octave 11.3.0, M-files | signal 1.4.8, statistics 2.1.2, optim 1.6.3, io 2.7.2, datatypes 1.6.2. Native Octave mixed-model fitting. |

The Octave 9.4 build also compiled all 25 MEX sources under the interleaved-complex ABI and exercised TF, PAC, compensated sum and extreme-value fixtures in that build. The mixed-model fixtures check fixed effects and t statistics against an independent profiled Gaussian likelihood for random intercepts, independent slopes and correlated slopes. Performance results appear in the [native review](native.md).

A separate MATLAB GitHub Actions workflow is included. These local results establish Octave execution. A live MathWorks MATLAB numerical run, Apple Silicon hardware timing, MATLAB GPU execution and live desktop worker-pool timings were unavailable in the release environment.
