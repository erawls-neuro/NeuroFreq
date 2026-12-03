## Preprocessing, dataset utilities and ICAClean conversion

Review covered all 43 shipped M-files in these folders, including source bundled with NeuroFreq. Locations below refer to input revision `29b9689`. External EEGLAB/plugin releases are separate dependencies.

- **Data and metadata.** `nf_concat`, `nf_select`, `nf_rmerp`, `nf_epoch` and the preprocessing functions no longer require MATLAB string/table constructors for ordinary char, cellstr, numeric labels or structures. On Octave, cellstr ERP trial labels remain cellstr. Table input/output uses Tablicious 0.4.7 (Octave 9.4) or datatypes 1.6.2 (Octave 11.3). `hnf_octave_readtable` preserves PsychoPy's original dotted headers, quotes, embedded commas/newlines, leading-zero IDs and missing numeric responses. It accepts the first worksheet via Octave io for XLS/XLSX. Delimited column type inference is local to this bridge. Duplicate headers produce an error; arbitrary MATLAB ImportOptions and spreadsheet type/locale inference are outside its interface.
- **Classifier.** The four signed-spectrum peak calls use the original `findpeaks` on MATLAB. Octave uses first-plateau indices, independent left/right prominence minima and linearly interpolated half-prominence widths in Hz. The 100-Hz Welch calculation uses explicit symmetric Hamming windows, zero overlap and no mean removal. `adjustedadjust` on Octave warns and selects NeuroFreq’s developmental `nfadjustedadjust` implementation because the official MADE implementation consumes MATLAB LinearModel diagnostics. The returned method, provenance and history distinguish the NeuroFreq decision provider. The published vendor report-file option remains specific to its original provider.
- **QC, figures and provenance.** Channel order, case-insensitive labels, stable reason counts, NaN-aware peaks, active provider reporting, diary state and graphics export have Octave paths. QC uses a 4×4 subplot arrangement and labeled colorbars. An editable figure saved by the preprocessing pipeline is an Octave OFIG. MATLAB saves FIG. Headless execution supports explicit file paths. Opening an active prior diary is restored. When the previous diary was disabled and its target did not exist, logging leaves it disabled without creating a dummy file.
- **External methods.** EEGLAB and specific plugins remain necessary for their selected stages. EEGLAB FIR filtering, in-memory file conversion, threshold rejection, Infomax, Picard and NeuroFreq ADJUST ran on synthetic data. A HAPPE+ER call requiring MathWorks wdenoise remains feature-gated; an unrelated wavelet shrinker could change rejection decisions. External AMICA executables, ICLabel models, GEDAI GPU, proprietary licensed HAPPE paths and every optional vendor release were not runtime-validated. MARA preflight checks its available nonlinear-fit paths including lsqcurvefit from optim. The statistics-package fitlm returns a different contract from a MATLAB linear-model object.
- **Coverage and checks.** Public functions passed the 18 set/conversion fixture groups, six PsychoPy/behavior fixture groups, a no-plot QC fixture, native and excluded-channel rectangular ICA with four real periodic fits, channel diagnostics, threshold rejection and event-by-event preprocessing. Tests executed on GNU Octave 9.4.0 and 11.3.0. The legacy fixture’s call to contains in an assertion was replaced by strfind for the 11.3 datatypes run. No production function was shadowed by a fixture. The new committed test independently checks trial and RT alignments, special quoted CSV values, signed peak widths and QC numerical invariances. A 110-Hz synthetic input with a 10-Hz source exercised the full HNF MARA resampling/PSD/specparam/rescue branch. The headless graphics test wrote a PNG; gnuplot emitted toolkit and rendering-backend warnings. MATLAB runtime and human EEG/artifact classifier sensitivity were not tested.

### Source locations

**Text conversion and matching.** Simple internal labels use character/cellstr operations and class checks. Typed string, categorical and table inputs use their class methods; the behavioral reader tests numeric NaN explicitly.

- `preprocessing/nf_badchans.m` 245, 246, 434, 530, 899, 900, 1680, 1755, 1758, 1765
- `preprocessing/nf_cleanic.m` 744, 1166, 1183, 1883, 1888, 1890, 2521, 3066
- `preprocessing/nf_eegquality.m` 354, 360, 362, 1168, 1795, 1810, 1901, 2242, 2310, 2964, 2965, 3228
- `preprocessing/nf_epochbynumber.m` 88
- `preprocessing/nf_makebehavior.m` 55, 147
- `preprocessing/nf_preprocess.m` 2183, 2184, 2297, 2350, 2413, 2915, 2917, 2936, 2937, 3233, 3234, 3308, 3309, 3398, 3399, 3455, 3456, 3582, 3584, 3641, 3642, 3644, 3921, 3922, 4795, 4899, 5198, 5199
- `preprocessing/nf_readpsychopy.m` 55, 56, 175, 176, 183, 212, 276, 281, 304, 321, 326, 332, 921, 923, 935, 1023, 1033, 1036, 1037, 1048
- `preprocessing/nf_thresh.m` 1897, 1908, 2215, 2274, 2301
- `setutilities/nf_aggregate.m` 383, 387, 504, 505, 512, 513, 1319, 1320, 1360, 1469
- `setutilities/nf_concat.m` 128, 274, 1384
- `setutilities/nf_epoch.m` 513, 514
- `setutilities/nf_extractpower.m` 119
- `setutilities/nf_resample.m` 49
- `setutilities/nf_rmerp.m` 642, 1064, 1127, 1132, 1137, 1153, 1155, 1783
- `setutilities/nf_select.m` 200

**Table construction, slicing and file import.** Table variables use Tablicious/datatypes dispatch. Filename import uses hnf_octave_readtable and optional Octave io for spreadsheets. nf_extractpower returns a real table.

- `preprocessing/nf_cleanic.m` 745
- `preprocessing/nf_epochbynumber.m` 89, 92
- `preprocessing/nf_makebehavior.m` 63, 65, 104
- `preprocessing/nf_preprocess.m` 4900
- `preprocessing/nf_readpsychopy.m` 61, 65, 72, 90, 134, 135, 142, 143, 240, 244, 254, 263, 264, 781, 785, 949, 1057, 1062, 1123
- `preprocessing/nf_thresh.m` 2216, 2275
- `setutilities/nf_extractpower.m` 120, 324
- `setutilities/nf_rmerp.m` 642
- `setutilities/nf_select.m` 201

**Graphics.** subplots, color axes, numeric handles, supported print devices, OFIG and colormap alternatives. MATLAB built-ins remain in runtime-selected paths.

- `preprocessing/nf_eegquality.m` 177, 2463, 2466, 2467, 2470, 2471, 2474, 2482, 2484, 2490, 2494, 2498, 2507, 2515, 2521, 2527, 2529, 2533, 2534, 2544, 2800, 2823, 2902, 2931, 3046, 3049, 3050
- `preprocessing/nf_preprocess.m` 1361, 1364, 1384, 1386, 1391, 1395, 1401
- `setutilities/hnf_setutilities/hnf_topoplot.m` 632

**Stable grouping and NaN maximum.** Stable first-occurrence ordering is followed by ismember to recover reason indices. max omits NaN in both engines by default.

- `preprocessing/nf_eegquality.m` 618, 2100

**Provider identity.** The installer and initializer handle ownership, release integrity and path collisions. Preprocessing reports the provider and the resolved entry point. Older digest and version fields may be empty. Existing paths use canonicalize_file_name on Octave.

**CPU reference for external stages.** A disabled accelerator policy forces the ASR GPU argument off. GEDAI 1.7 autonomously chooses a GPU for its high-pass wavelet stage. With visible devices, NF selects the existing CPU branch in a temporary copy of a recognized v1.7 source (installer ZIP or tagged Git source). Auxiliary code and data come from the installed distribution. A locally modified entry can use the upstream CPU path in a session that reports zero GPUs. When accelerators are enabled, GEDAI makes its own device and precision decisions.

**Diary, error records and optional desktop functions.** Octave diary() reports state and target. Caught exceptions retain the original message. File dialogs require desktop graphics; explicit paths work headlessly. Octave accepts parfor and executes serially.

- `fileconversion/nf_icaclean2eeglab.m` 35, 50
- `preprocessing/nf_preprocess.m` 808, 911, 1570, 1577, 1664, 1742, 1754, 1770, 1771, 1789, 1796, 1828, 1850, 2088
- `setutilities/hnf_setutilities/hnf_runica.m` 352
- `setutilities/nf_aggregate.m` 300, 311

**Signal/filter/classifier/backend contracts.** The four-output MARA peak calls and Welch PSD are ported. Vendor alternatives and package requirements are described above; makeValidName exists in both engines.

- `preprocessing/hnf_preprocessing/hnf_MARA_TF.m` 39, 65, 72, 80, 86
- `preprocessing/nf_cleanic.m` 2245, 2246, 2247, 2252, 2279
- `preprocessing/nf_preprocess.m` 2419, 4349, 4434, 4526, 4540
- `setutilities/nf_aggregate.m` 896, 1430, 1483
- `setutilities/nf_extractpower.m` 307


Production EEGLAB persistence and classifier probes also passed. The pipeline saved and reopened the active prior diary after writing a new .set, non-empty editable .ofig, printable PDF and log. The gnuplot backend uses the existing labeled channel-index plots when a request for EEGLAB's 3-D scalp patches would prevent export. A real XLSX roundtrip through Octave io preserved the first worksheet’s trial indices and text. A direct nf_cleanic call requested official MADE adjusted_ADJUST, performed real Infomax and developmental classification, and reported the NeuroFreq implementation and original request separately. MATLAB's ICLabel, HAPPE+ER wdenoise, external AMICA and GPU dependency limitations still apply to their specific methods.

**Pivoted economy QR.** Original `preprocessing/nf_cleanic.m:924` uses three outputs and both MATLAB QR options. Octave instead requires the numerical economy argument to request a pivot vector. Duplicate electrode traces exercised this repair in a full public nf_cleanic call, including the post-repair rank check, Infomax fitting and provenance. The two training-rank estimators keep the same 1e-7 cutoff in the original covariance units.
