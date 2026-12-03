# Development audit and validation

**UNTESTED for production use.** The comparison baseline is Git commit `d335c27c4bdaf77d5d338f20948fb5e94c484407`. CPU-reference comparisons use the same interpreter and arithmetic mode on both checkouts. Machine-generated rankings apply to the machine, device identity, driver, interpreter and operation measured there.

## What changed in the library

| Area | Removed or combined | Behavior kept at the call site |
| --- | --- | --- |
| Installation and initialization | One provider configuration reader and one ancestry walk establish active package paths, embedded distributions and excluded folders. One file classifier drives startup integrity and cached-session checks. | Local edits are detected at the dispatch boundary. Optional MEX or provider failures have individual diagnostics. |
| Preprocessing and conversion | Removed stage-level rediscovery, exact-provider source scans and version/signature preflights from the preprocessing runner, channel rejection, IC cleaning and thresholding. Shared channel checks, event selection, behavior transfer and ICA detach/restore/clear operations replace local copies. | EEG shapes, sample and channel alignment, classifier masks, thresholds and data-dependent method assumptions remain checked. FASTER's reference-sensitive comparison preset still requires the correct reference semantics. GEDAI's CPU adapter recognizes its audited v1.7 source because that specific vendor stage chooses its own device internally. |
| Set utilities | Epoching and set validation use the same named-measure discovery. ROI and channel utilities reuse label and layout operations. | Epoch boundaries, missing channels, observation axis order, phase interpolation and averaging retain their own scientific rules. |
| Transforms and PAC | Combined type-II RID computation, shared PAC input grids and MI/MVL score loops, aperiodic fit settings, warning/report helpers and six identical native argument predicates. | Historical lag bounds, normalization, baseline meaning and the order of seeded surrogate draws remain explicit. |
| Statistics | Combined serial/parallel TFCE one-sample and Welch cores, shared the TF-structure/design layout for correlation and GLM, and consolidated regression design validation and arithmetic layout handling. | Arithmetic selection, RNG ownership, observation units, signed statistic maps, model identifiability and input-shape errors stay at the appropriate layer. A worker without its own initialized compute profile uses its CPU. |
| Octave compatibility | Fixed standard ridge regression's class-preserving identity creation for supported CPU inputs, and the row-wise ICA z-score on compact diagonal inputs. | Both fixes address previously failing inputs. Regression checks compare the ridge solution with its augmented design and use the original centering/scaling arithmetic for ICA. |
| Compute dispatch | Eligible full-array layout and product operations share `nf_compute`. The standalone arithmetic folder keeps a host fallback through `hnf_arithmetic_compute`. | The default matrix product stays on the reference path. Strict operand validation, native loader-error handling, package-specific calls and physical-unit conversions remain local. |

All four robust/standard and CPU/allowed-device combinations can be requested. An allowed device still has to qualify for the operation and input. There is no external FFT, convolution, arbitrary factorization, mixed-model or inference engine in this revision. Transform or inference functions can use the worker for supported suboperations. MATLAB's legacy GPU routes have a separate implementation and respect the master switch. A user-supplied callback or third-party library with its own external device controls remains responsible for those controls.

## Coverage

The [declaration ledger](function-audit.csv) covers 419 MATLAB source files, including administrative helpers, test fixtures, the settings script and the executable XML in the App Designer package. It identifies 1,640 named function declarations and one settings script. Every entry has adjacent help, and the edited App Designer callbacks are synchronized between the model and executable text. For comparison, the baseline had 1,412 declarations in 305 files, with 1,038 lacking an immediately following help block. Some had descriptive comments preceding the declaration.

The inventory records selected direct compute-call hints and explicit `nf_compute` or arithmetic-adapter calls. It is a source index with line locations, not a runtime trace. In this revision 49 scientific routine bodies in 42 files contain explicit dispatch calls. An NF endpoint can reach one of these through a helper. A call in the ledger does not establish that a specific dataset was sent to a device.

The same audit compared complete declaration sections of at least four non-comment lines across all eight scientific source directories. It found 19 groups of identical implementation bodies on the baseline and zero on this branch. This comparison retains names, literals and within-line whitespace. It cannot establish that every mathematically equivalent algorithm was consolidated. The [older arithmetic inventory](../arithmetic/README.md) records release-era infix operators and numerical classifications separately.

## Numerical evidence

| Check | Result and scope |
| --- | --- |
| Time–frequency, PAC, spectral parameterization and CPM | In separate Octave 9.4 and 11.3 processes, all 72 reference outputs and RNG continuations per runtime matched the baseline. Fixtures exercise nine transform methods, six PAC estimators, reordered/repeated channels and seeded surrogates. The signal suite was also exercised with locally compiled NF MEX kernels. |
| Statistics and linear algebra | On both Octave versions, all 24 sampled complete TFCE results and final RNG states matched. Sixteen sampled matrix outputs and diagnostics also matched. The standard ridge regression test exercises single and double regularized designs. Octave's parfor does not validate real MATLAB worker execution. |
| Preprocessing | The comparisons covered nf_thresh, nf_eegquality, nfADJUST, nf_cleanic with method none, and nf_resample under both arithmetic modes. Synthetic fixture outputs matched the baseline using isequaln. A separate release-specific GEDAI test inspected the matrix entering its next stage under a simulated visible GPU. |
| External OpenCL | 54 array/file-protocol cases per Octave version exercised real kernels on PoCL on a CPU. The public adapter exercised 36 calibration cases, current memory allowances, stale measurements, failed-worker retry, arithmetic mode and CPU override. GPU identity and memory were supplied by fixtures. |
| Native builds and allocation | The Linux worker compiled with CMake. A Windows x64 executable was cross-compiled. Synthetic Linux AMD and NVIDIA allocation fixtures tested device identity and mask handling. Compiling a Windows executable and inspecting Objective-C++ syntax provide limited portability evidence. |
| Desktop and physical hardware | The interactive MATLAB desktop, actual MATLAB parallel workers, a physical Windows GPU, macOS Metal, a Tesla P4, the Mac Pro FirePros and multinode Slurm performance each require their own execution evidence. The Octave viewer and packaged MATLAB callback consistency can be checked headlessly. |

The final branch runner finished all 49 test entry points on both Octave 9.4 and 11.3. The [per-test record](test-results.tsv) distinguishes completed assertions from hardware- and MATLAB-specific gates. The optional external-device check ran separately on PoCL. The Octave 9.4 mixed-model fixtures ran with Tablicious and R/lme4, and the Octave 11.3 fixtures ran with datatypes and fitlmematrix. The offline all-dependencies installer acquired and activated 18 fixture archives including EEGLAB. Separate interpreters verified installer locking and shared a single newly built NF MEX binary.

The final capacity checks use one implementation for the public fit report, resource selection and actual external dispatch. Metal's recommended process allowance and physical free memory retain distinct fields. The regression cases exercise shared RAM, per-allocation limits, unknown memory, a tighter physical limit and the master CPU switch in Octave 9.4 and 11.3.

## Reproduce

- Run `run_nf_branch_checks()` from the `tests` directory on the chosen checkout. The ordinary MATLAB numerical workflow requests R2025b. Use the Octave signal/statistics packages plus a table provider for the parser and mixed-model fixtures.
- Run `OCTAVE=/path/to/octave sh tests/validation/compare_signal_reference.sh /path/to/reference /path/to/development` to capture separate signal results and compare them.
- For statistics, add `tests/validation` to each session and follow the three capture/compare calls in `nf_compare_statistics_checkouts.m`. Use the same interpreter for both captures.
- Run `OCTAVE=/path/to/octave sh native/tests/test_pocl_compute.sh` with a local PoCL ICD. `sh native/tests/test_amd_identity.sh` and `sh native/tests/nvidia/test_nvidia_identity.sh` exercise allocation filtering with test drivers.
- Run `test_nf_deployment_end_to_end(root,true)` for the full offline vendor-archive acquisition fixture. The [earlier installer packet validation](initialization-validation.md) records historical results separately.
