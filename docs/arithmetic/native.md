# Native acceleration on the revised code

The timed build contained 25 host kernels (24 C and one C++). Six kernel names are new relative to the base revision. They implement signed TFCE integration, compensated summation, scaled RMS/norm, stable knee-fit loss, fused TF power/phase and fused EEG quality windows. All 25 built for the local Octave 9.4 ABI. The signed TFCE kernel also built and passed its regression suite for the Octave 11.3 ABI.

### Native backends and the arithmetic option

The mode applies before choosing a backend. A C kernel can run in standard mode when it implements the standard formula. Signed TFCE now computes both formulas in the same compiled kernel. The comparisons also exercise cases in which robust-only kernels yield to the standard M-file, including compensated summation and exponent-scaled reduction. The installer builds each kernel for the active interpreter and retains its M-file fallback.

This tree contains C and C++ MEX translation units and no C# implementation. A managed port would introduce runtime and array-marshalling costs that the timing study has not measured. FFT, QR, SVD and eigendecomposition already delegate to compiled numerical libraries. Candidate-by-candidate decisions and measured workloads are in the source ledger below. The November measurements in the next sections describe the original 25-kernel implementation. December timings for the selectable arithmetic modes are recorded in [the release comparison](verification.md).

In the December release the catalogue covers **332 sources**. Fifteen profiled workloads matched **77** sources. The other **255** have static candidate assessments. A separate public two-peak spectral fit exercised the peak objective 261 times, and the fitted spectrum agreed between the interpreted and compiled paths. [Current profile coverage](evidence/mode-benchmarks/source-coverage.csv) · [Current timings](evidence/mode-benchmarks/native-benchmark.txt) · [Two-peak spectrum](evidence/mode-benchmarks/peak-objective.md).

### What changed in TFCE

MATLAB and Octave use the same signed cluster integral. At 50 midpoint heights from zero to the maximum absolute statistic, NeuroFreq grows positive and negative clusters separately. Each member receives signed cluster extent raised to E times threshold raised to H times the integration step. Each voxel enters a cluster once. The algorithm follows column-major seed order for directed neighbourhoods, observes zero terminators, handles duplicate channel entries, and crosses adjacent frequency and time bins. The compiled implementation stores one signed activity byte and one platform-width queue index per voxel. Its working memory grows linearly with voxel count. The fallback uses sparse connected components or a bounded queue. Extreme integrals use log magnitudes when intermediate factors can leave normal double range.

For a one-channel map `[1 -1]`, self-neighbour `1`, and `[E H] = [1 0]`, the 50 unit-extent increments must add to `[1 -1]`. The pinned EPT 2-D kernel at `55d583a0433570eb705cc9794c423f4dcd4a109f` returned `[0 0]` after adapting its dimension pointers for the Octave ABI. For the negated map it returned `[-1 1]`. Its positive flood fill reused the seed index for a neighbour before testing the negative seed. Both new paths returned the signed analytical answer in both orientations. Corrected p-values from affected historical maps can change.

`test_nf_octave_tfce` exercises known 2-D/3-D integrals, sign reversal, directed and duplicate neighbours, a 40,000-sample axis beyond the legacy short-index limit, input errors, and agreement between the two paths. Extreme cases include a cluster integral of 540 least-double-subnormal units and a representable result of 2^1000 whose unscaled extent term is 2^2000. Both Octave ABIs passed these tests. The large 64 × 32 × 256 plateau has two connected components with closed-form midpoint integrals.

### End-to-end timing

Linux x86-64, AMD EPYC 9V74, GNU Octave 9.4.0, GCC 14.2, one FFTW thread and OPENBLAS_NUM_THREADS=1. The sample recording supplied the preparation, STFT, filter–Hilbert and CWT inputs. Other fixtures were seeded synthetic arrays. The columns show same-source calls with different approved native kernels. Values are medians of three timed calls after one warm-up per mode. The order alternated. Comparison, profiling, compilation and disk reads occurred outside the timed calls. Each case required the profiler to observe its named native kernel.

| Endpoint and input | Native control | Control (ms) | With target (ms) | Speedup |
|---|---|---:|---:|---:|
| Prep, 16 × 384 × 32 | All off | 150.28 | 5.08 | 29.59× |
| STFT, 16 × 384 × 32 | All off | 600.48 | 79.66 | 7.54× |
| Filter–Hilbert, 8 × 384 × 12 | All off | 50.88 | 38.20 | 1.33× |
| Resample, 8 × 24 × 192 × 8, target 37 × 241 | All off | 119.13 | 94.21 | 1.26× |
| Cross-channel MVL PAC, 2 × 4 × 256 × 12, 25 permutations | All off | 208.53 | 50.48 | 4.13× |
| TF specparam, 24 × 64 × 64 × 8 | All off | 23.21 | 16.02 | 1.45× |
| Robust division, 128 × 256 × 32 | All off | 6.84 | 3.37 | 2.03× |
| Compensated sum, 4,097 × 16 | Previously supplied names on | 48.03 | 1.27 | 37.97× |
| Robust norm, 128 × 256 × 32 | Previously supplied names on | 12.35 | 5.41 | 2.29× |
| Knee specparam, 96 bins | Previously supplied names on | 41.43 | 25.89 | 1.60× |
| CWT, 4 × 384 × 6 | Previously supplied names on | 50.13 | 52.12 | 0.96× |
| One-sample TFCE, 40 × 24 × 96, 20 permutations | Previously supplied names on | 317.79 | 43.44 | 7.32× |
| Same one-sample TFCE workload | All off | 369.40 | 40.09 | 9.21× |
| Signed integration, 64 × 256 | Previously supplied names on | 44.35 | 7.11 | 6.24× |
| Signed integration, 32 × 24 × 80 | Previously supplied names on | 311.54 | 35.30 | 8.82× |

At 1,000 permutations of 40 subjects × 24 frequencies × 96 time points, the public test took 15.688 s with the existing statistic/tail kernels and 1.834 s when the cluster kernel was added (8.55×). The t map, corrected p map and subsequent RNG state were identical. At 10,000 permutations the complete native call took 19.465 s. The 524,288-voxel plateau took 1.078 s and matched the analytical integral within 4.55×10⁻¹³. Each long workload was timed once. A separate six-repeat public EEG-quality comparison on 16 channels × 512 samples × 16 epochs took 0.4217 s with M-files, 0.3693 s with the existing percentile kernel and 0.2682 s with both the percentile and fused-window kernels.

### Remaining costs and priorities

1. **TFCE** still spends its largest share in cluster growth across repeated maps and the permuted t statistic. The new integrator reduces that cost and removes the vendor sign defect. Reusing connectivity across thresholds is a candidate for symmetric graphs. Directed reachability would require a separate equivalence check.
2. **Resampling and PAC** show different remaining costs. Circular phase conversion calls to `exp` and `angle` dominated dense resampling after native interpolation. Fusing conversion with interpolation merits testing on larger trial counts with phase-wrap and missingness oracles. Cross-channel PAC spent more time drawing surrogate shifts than scoring them in C. A new native RNG would change the seeded null.
3. **Spectral fitting and CWT** still spend time in the simplex driver and inverse FFT, respectively. The knee callback can be fused while preserving the optimizer. Fused power/phase produced little change in wall time on this recording; the timing table retains slower measurements. FFT and BLAS/LAPACK operations already execute in compiled libraries.
4. **Numerical reductions** benefit where compensated accumulation needs a serial loop or several full-array passes. The compiled code can fuse these operations. Factorizations and matrix solves remain in existing numerical libraries. Tables, GUI callbacks, data loading and external ICA/classifiers have different costs. This run supplies no end-to-end native speed estimate for those operations.

### Coverage and reproduction

The source-coverage ledger matches 64 of 311 inventoried files to uniquely named routines in the 15 profiled workload passes. Zero-hit rows identify source files without a matching measured call in those fixtures. The timings describe this benchmark mix. User workload frequency, production memory peaks and speed on other hardware were not measured.

Add `tests/benchmarks` to the path and create an empty build directory. Run `build_nf_bench_kernels(root,bin)`, `bench_nf_native(root,bin,'profile.tsv')`, `bench_nf_permutations(root,bin)` and `bench_nf_qc(root,bin)`. `test_nf_octave_tfce` uses compiled code when the matching binary directory is on the path. Evidence includes per-repeat times, profiler calls and SHA-256 for the native source used to build the benchmark. The cross-runtime tests establish two GNU Octave ABI results. Licensed MATLAB, a GPU and Apple Silicon wall times were unavailable.

[Raw timings](evidence/benchmark-times.txt), [per-endpoint profiler output](evidence/endpoint-profile.tsv), [profile coverage](evidence/source-coverage.csv), [native source hashes](evidence/native-sources.sha256), [EPT counterexample](evidence/ept-counterexample.txt) and [native-candidate decisions by source file](native-candidates.csv) are included with this revision.
