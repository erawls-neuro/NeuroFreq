# Release verification

Run the same analysis twice with `'arithmetic','robust'` and `'arithmetic','standard'`. Keep the data, grouping, method, weights, normalization and seed fixed. The [comparison suite](../../tests) exercises both modes directly and through public calls. [Reference formulas](conventional-formulas.md) specify the comparator for each helper, including explicit missing-data policies.

| Configuration | Runtime and provider |
|---|---|
| GNU Octave 9.4, interpreted and native | signal 1.4.6, statistics 1.7.3, optim 1.6.2, io 2.6.4 and tablicious 0.4.7. Mixed-effects tests use R 4.5.0 and lme4 1.1-37. |
| GNU Octave 11.3, interpreted and native | signal 1.4.8, statistics 2.1.2, optim 1.6.3, io 2.7.2 and datatypes 1.6.2. Mixed-effects tests use the native Octave provider. |

All 28 Octave-applicable suites passed in each of the four configurations (112 passes). The remaining suite requires live MATLAB workers. [Per-suite results](verification.tsv). The tests include the scoped dispatcher, exceptions, missing observations, rank deficiency, extreme exponents, reference norms and moments, gain and dB normalizations, signed clusters, spectra, PAC, graphical callbacks and mixed models. Gaussian random-intercept, independent-slope and correlated-slope fits are checked against an independently profiled likelihood. Parallel mode transfer has a dedicated MATLAB worker test in the [MATLAB workflow](../../.github/workflows/numerical-checks.yml). A licensed MATLAB session, GPU execution and Apple Silicon timing were unavailable for local verification.

## Measured comparisons

- **Baseline power.** Four trials changing from `1e-250` to `1e250` produce a 5,000 dB change. Direct division overflows and the standard path raises its invalid-ratio error. The log-domain robust evaluation gives 5,000 dB. Both modes agree with direct mean and median formulas on ordinary power supplied in linear and logarithmic units. [Test](../../tests/test_nf_normbase_arithmetic.m)
- **Signed TFCE.** With 40 subjects, 24 frequencies, 96 time points and 1,000 permutations, the existing t/tail kernels plus interpreted clustering took 15.361 s. Enabling compiled clustering reduced this to 1.993 s. Both gave identical statistic and corrected-p maps and left the same RNG state. With 10,000 permutations the compiled call took 20.257 s. [Permutation timings](evidence/mode-benchmarks/permutations.txt)
- **Arithmetic and acceleration.** The helper comparison includes all 35 public arithmetic primitives. The endpoint benchmark times each native candidate in its public analysis and inspects profiler calls to confirm the kernel ran. Timings are specific to the recorded inputs and host. [Helper timings](evidence/helper-mode-times.tsv) · [Endpoint timings](evidence/mode-benchmarks/native-benchmark.txt) · [Runtime](evidence/mode-benchmarks/runtime.txt)

Evaluating real-data exclusion, recoverability, bias and uncertainty across a target study population would require a separate validation study.
