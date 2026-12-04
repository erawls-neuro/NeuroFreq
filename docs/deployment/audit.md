# Development audit and validation

**UNTESTED for production use.** The initial deployment audit used main revision `d335c27c4bdaf77d5d338f20948fb5e94c484407`. The original BLAS migration used development parent `12b56dafeea64149d12945c050200f82b2c177b4`. The Fourier, solver, complex-product and tensor expansion uses the immediate BLAS-only development parent `5cec3d1de6e85099928187a0f20f02d00975c213`. CPU-reference comparisons use the same interpreter and arithmetic mode on both checkouts. Machine-generated rankings apply to the machine, device identity, driver, interpreter and operation measured there.

## What changed in the library

| Area | Removed or combined | Behavior kept at the call site |
| --- | --- | --- |
| Installation and initialization | One provider configuration reader and one ancestry walk establish active package paths, embedded distributions and excluded folders. One file classifier drives startup integrity and cached-session checks. | Local edits are detected at the dispatch boundary. Optional MEX or provider failures have individual diagnostics. |
| Preprocessing and conversion | Removed stage-level rediscovery, exact-provider source scans and version/signature preflights from the preprocessing runner, channel rejection, IC cleaning and thresholding. Shared channel checks, event selection, behavior transfer and ICA detach/restore/clear operations replace local copies. | EEG shapes, sample and channel alignment, classifier masks, thresholds and data-dependent method assumptions remain checked. FASTER's reference-sensitive comparison preset still requires the correct reference semantics. GEDAI's CPU adapter recognizes its audited v1.7 source because that vendor stage chooses its own device internally. |
| Set utilities | Epoching and set validation use the same named-measure discovery. ROI and channel utilities reuse label and layout operations. | Epoch boundaries, missing channels, observation axis order, phase interpolation and averaging retain their own scientific rules. |
| Transforms and PAC | Combined type-II RID computation, shared PAC input grids and MI/MVL score loops, aperiodic fit settings, warning/report helpers and six identical native argument predicates. | Historical lag bounds, normalization, baseline meaning and the order of seeded surrogate draws remain explicit. |
| Statistics | Combined serial/parallel TFCE one-sample and Welch cores, shared the TF-structure/design layout for correlation and GLM, and consolidated regression design validation and arithmetic layout handling. | Arithmetic selection, RNG ownership, observation units, signed statistic maps, model identifiability and input-shape errors stay at the appropriate layer. A worker without its own initialized compute profile uses its CPU. |
| Octave compatibility | Fixed standard ridge regression's class-preserving identity creation for supported CPU inputs, and the row-wise ICA z-score on compact diagonal inputs. | Both fixes address previously failing inputs. Regression checks compare the ridge solution with its augmented design and use the original centering/scaling arithmetic for ICA. |
| Compute dispatch | Eligible products, Fourier and analytic-signal transforms, solvers and layout operations share `nf_compute`. The standalone arithmetic folder keeps a host fallback through `hnf_arithmetic_compute`. | The default matrix product stays on the reference path. Strict operand validation, native loader-error handling, package-specific calls and physical-unit conversions remain local. |

Arithmetic mode and resource selection remain independent. The new [operation and provider table](vendor-libraries.md) identifies the actual library calls and each host fallback. NF's time–frequency entry points accept explicit GPU inputs by gathering them before the reference calculation. An NF transform invoked on ordinary arrays can use a qualified Fourier provider. User callbacks and external libraries can have their own device controls.

## Coverage

The [declaration ledger](function-audit.csv) covers 441 MATLAB source files, including initialization helpers, test fixtures, the settings script and the executable XML in the App Designer package. It identifies 1,652 named function declarations and one settings script. Every entry has adjacent help, and the edited App Designer callbacks are synchronized between the model and executable text. For comparison, the baseline had 1,412 declarations in 305 files, with 1,038 lacking an immediately following help block. Some had descriptive comments preceding the declaration.

The inventory records selected direct compute-call hints and explicit `nf_compute` or arithmetic-adapter calls. It is a source index with line locations, not a runtime trace. In this revision 56 scientific routine bodies in 46 files contain explicit dispatch calls. An NF endpoint can reach one of these through a helper. A call in the ledger does not establish that a specific dataset was sent to a device.

The same audit compared complete declaration sections of at least four non-comment lines across all eight scientific source directories. It found 19 groups of identical implementation bodies on the baseline and zero on this branch. This comparison retains names, literals and within-line whitespace. It cannot establish that every mathematically equivalent algorithm was consolidated. The [older arithmetic inventory](../arithmetic/README.md) records release-era infix operators and numerical classifications separately.

## Expanded operation checks

| Check | Evidence |
| --- | --- |
| CPU rounding and RNG | Against the BLAS-only development parent, 72 saved signal, PAC and related outputs and RNG continuations per interpreter matched on Octave 9.4 and 11.3. Near-threshold rank checks confirmed CPU re-evaluation for deliberately perturbed singular values. |
| Real OpenCL numerical libraries | clFFT and CLBlast executed on the PoCL CPU device. The NF tests cover batched forward and normalized inverse FFTs, mixed real/complex GEMM in both precisions, rectangular triangular solves and exact matrix transpose. Public tests run `nf_dcwt` in both arithmetic modes and check phase, gain and channel order, an FP32 analytic signal and FP64 filter–Hilbert phase/power. The disposable fixture overrides relative speed after numerical qualification to exercise the selected path. These results establish execution and numerical checks on PoCL. Physical GPU throughput requires on-device measurement. |
| Native solver, FFT and tensor interfaces | Built Octave MEX modules plus simulated CUDA/HIP/cuTENSOR libraries exercise library discovery, device selection, measured geometry, plan workspace limits and failure handling. Solver fixtures exercise rank deficiency, nonpositive pivots and LAPACK reference results. GPU inputs outside the exact-copy domain retain native CPU permutation. |
| Windows and Apple | The full vendor gateway cross-compiled against the Windows x64 Octave SDK. The Apple MPS adapter and device test executable cross-compiled and linked for Intel and Apple Silicon. Native device execution on these platforms remains open. |

## Earlier deployment and BLAS evidence

| Check | Result and scope |
| --- | --- |
| Time–frequency, PAC, spectral parameterization and CPM | In separate Octave 9.4 and 11.3 processes, all 72 reference outputs and RNG continuations per runtime matched the baseline. Fixtures exercise nine transform methods, six PAC estimators, reordered/repeated channels and seeded surrogates. The signal suite was also exercised with locally compiled NF MEX kernels. |
| Statistics and linear algebra | On both Octave versions, all 24 sampled complete TFCE results and final RNG states matched. Sixteen sampled matrix outputs and diagnostics also matched. The standard ridge regression test exercises single and double regularized designs. Octave's parfor does not validate real MATLAB worker execution. |
| Preprocessing | The comparisons covered nf_thresh, nf_eegquality, nfADJUST, nf_cleanic with method none, and nf_resample under both arithmetic modes. Synthetic fixture outputs matched the baseline using isequaln. A separate release-specific GEDAI test inspected the matrix entering its next stage under a simulated visible GPU. |
| CLBlast | Real CLBlast compiled and dispatched its own GEMM on a PoCL **CPU**. Rectangular FP32/FP64 transfers, memory denial and restricted device visibility were exercised through actual Octave MEX modules. The PoCL testing build admits the CPU device and supplies missing identity/headroom. Production enumerates OpenCL GPUs. NF calibrated 12 default shapes in each precision. A disposable timing override exercised the winning route under both arithmetic modes. The test also rejected a real indirect SGEMM requiring 13,926,400 bytes of scratch beyond its operands. |
| NVIDIA and AMD | Synthetic shared libraries exercised the CUDA/cuBLAS and HIP/rocBLAS ABIs through built MEX modules on both Octave versions, including rectangular single/double GEMM, bounded workspaces, cleanup and injected failures. These fixtures supply simulated driver behavior. |
| Gateway and runtime loading | The Windows x64 gateway was cross-compiled with MinGW-w64 and linked against GNU Octave 11.3 import libraries. Its PE export table includes mexFunction and its direct DLL imports contain no vendor GPU library. Linux regression tests exercise process-global runtime registrations across repeated opens. |
| Apple MPS | Host layout tests checked five column-major rectangular products and overflow. The Objective-C++ adapter cross-compiled and linked as a Mach-O library for Intel and arm64. Physical Metal command-buffer execution is pending. |
| Migration and scientific parity | All 72 sampled signal results and RNG continuations per runtime matched the immediate development parent in Octave 9.4 and 11.3. The parent contains the comparison results for the original standalone worker. |
| Desktop and physical hardware | The interactive MATLAB desktop, actual MATLAB parallel workers, a physical Windows GPU, macOS Metal, a Tesla P4 and the Mac Pro FirePros each require their own execution evidence. The Octave viewer and packaged MATLAB callback consistency can be checked headlessly. |

The preceding BLAS-only development revision finished all 49 original test entry points on both Octave 9.4 and 11.3. The [per-test record](test-results.tsv) distinguishes completed assertions from hardware- and MATLAB-specific gates. Provider-specific tests run separately from the default branch runner. The Octave 9.4 mixed-model fixtures ran with Tablicious and R/lme4, and the Octave 11.3 fixtures ran with datatypes and fitlmematrix. The offline all-dependencies installer acquired and activated 18 fixture archives including EEGLAB. Separate interpreters verified installer locking and shared a single newly built NF MEX binary.

The final capacity checks use one implementation for the public fit report, resource selection and actual vendor dispatch. Metal's recommended process allowance and physical free memory retain distinct fields. The regression cases exercise shared RAM, per-allocation limits, unknown memory, a tighter physical limit and the master CPU switch in Octave 9.4 and 11.3.

## Current local profile checks

The local profile revision passed the public startup, inventory, device visibility, resource selection and installer end-to-end checks on Octave 9.4. A first profile contains settings and its calibration snapshot. Older snapshots are read through the current schema without rewriting edited settings. Native CPU and vendor-interface fixtures were compiled for the available interpreter. The per-test record identifies historical Octave 11.3 results separately. Licensed MATLAB and physical GPU checks still require execution on their target systems.

## Reproduce

- Run `run_nf_branch_checks()` from the `tests` directory on the chosen checkout. The ordinary MATLAB numerical workflow requests R2025b. Use the Octave signal/statistics packages plus a table provider for the parser and mixed-model fixtures.
- Run `OCTAVE=/path/to/octave sh tests/validation/compare_signal_reference.sh /path/to/reference /path/to/development` to capture separate signal results and compare them.
- For statistics, add `tests/validation` to each session and follow the three capture/compare calls in `nf_compare_statistics_checkouts.m`. Use the same interpreter for both captures.
- Run `OCTAVE=/path/to/octave sh native/tests/vendor_cuda_hip/run.sh` for synthetic NVIDIA and AMD driver tests.
- Run `OCTAVE=/path/to/octave sh native/tests/vendor_clblast/test_pocl_mex.sh` with CLBlast and a PoCL ICD for real OpenCL CPU execution. The fixture works on a disposable checkout.
- Run `OCTAVE=/path/to/octave sh native/tests/vendor_clfft/test_pocl.sh` with PoCL, clFFT and CLBlast available for end-to-end OpenCL qualification. See the script for its temporary profile and library requirements.
- From a release export run the shell fixtures in `native/tests/vendor_fft`, `vendor_solver`, `vendor_cutensor` and `vendor_gateway` with the desired Octave version. The first three use simulated vendor interfaces. The gateway fixture checks both complex-storage ABIs.
- Run `sh native/tests/vendor_mps/test_mps.sh` for portable MPS layout tests.
- Run `test_nf_deployment_end_to_end(root,true)` for the full offline vendor-archive acquisition fixture. The [earlier installer packet validation](initialization-validation.md) records historical results separately.
