# Running NeuroFreq in GNU Octave

The line-level evidence and measured inventories in this directory refer to the arithmetic/Octave review of the earlier release. The [development audit](../deployment/audit.md) tracks the current source and runtime changes.

Add the repository root to the Octave path. A self-contained analysis can run immediately. From that folder:

```matlab
TF = nf_run('nf_tftransform', EEG, 'method', 'wavelet', 'freqs', [4 8 12]);
fig = nf_run('nf_viewerapp', TF, 'power');
```

`nf_run` scopes installed package and dependency paths to one call. Use `nf_run(@my_analysis, EEG)` to run a pipeline under one scope. Open `nf_install` when you need to select third-party packages or build the optional native kernels. Run `nf_install('Native','off')` to use interpreted NeuroFreq kernels. The installer uses a JRE for its file verification and update transaction. The ordinary source-only analysis path also runs without Java.

| Feature | Octave implementation and requirements |
|---|---|
| Fourier, Stockwell, RID, discretized Morlet, PAC | NF M-files with optional architecture-specific kernels. Filter/Hilbert transforms use the **signal** package. |
| Analytic Morlet CWT | NF's analytic Fourier-domain filter bank. Output records the backend and actual frequency grid. At the edges and lowest frequencies, compare coordinates and conventions when combining with MATLAB Wavelet Toolbox results. |
| Spectral peak fitting | **optim** supplies constrained optimization. Core Octave SQP also supports the bounded peak objective. Solver and stopping differences can affect a fitted peak. |
| Numeric group inference | Pearson, Spearman and Kendall tau-b, coefficient-only bisquare regression, OLS, signed TFCE, independent/paired tests and permutations. Supply a neighbour matrix for an electrode analysis or install EPT to estimate one from the montage. |
| Gaussian LME | Uses **statistics** with `fitlmematrix` when available. On an older installation the same public analysis uses **Rscript + lme4**. Both fit the requested ML/REML and random-effects covariance. Design tables require the matching Octave table package. |
| PsychoPy and ROI tables | Tested with **tablicious** on 9.4 and **datatypes** on 11.3. Install **io** for spreadsheet input. To manipulate a returned table at the prompt, load its table provider there first. |
| Viewer and QC plots | Standard figure objects and callbacks, with a graphics toolkit. The bundled App Designer file runs on MATLAB. Octave's viewer has its own controls and a regular figure handle. |
| Preprocessing | EEGLAB and the chosen plugins are still needed for the stages that invoke them. NF records the actual provider for its developmental ADJUST substitute. HAPPE's licensed denoiser, external AMICA executables, ICLabel/MatConvNet binaries and GEDAI have separate requirements. |
| GPU and workers | An Octave-built vendor MEX can execute qualified Fourier, signal, solver and layout operations. The local profile controls rounding and the CPU reference. Octave parallel-worker semantics are evaluated separately. [Coverage](../deployment/vendor-libraries.md) |

### Scope of the source audit

The [current source audit](current.md) covers the revised M-files, decoded App Designer class, runtime guards, package providers, callback registrations, worker calls and arithmetic helpers. It includes per-file parser results on Octave 9.4 and 11.3 and a per-interpreter symbol lookup matrix.

The before-tree was commit `29b9689964af8f78dc6da777a43756095c8299ab`, including the native-acceleration changes. All **163** M-files parsed in GNU Octave 9.4 *before* this work. The principal incompatibilities showed up during dispatch, numeric execution, package loading, file import and graphics. We also inspected the executable class inside the App Designer archive and built the 19 C MEX translation units in that tree. The arithmetic inventory covers the enlarged source tree after the changes.

- [File roster](files.tsv) includes files with zero detected compatibility-sensitive sites.
- [Source-site index](compatibility-sites.tsv) gives original path, line, API/argument, occurrence and disposition key. Its entries include conditional packages, already-supported operations and capability probes. A row count is not a count of failures. A literal probe can be present even when a pipeline never calls its target.
- [App Designer class and demo sites](viewer-sites.csv) expands the original class into component and callback references. Line numbers are in the decoded `matlab/document.xml` class.
- [Setup](setup.md), [transforms, spectral models and PAC](transforms.md), [preprocessing and dataset utilities](preprocessing.md), [statistics](statistics.md), and [viewer and demos](viewer.md) describe the implemented substitutes and tests.
- [Arithmetic and native code audit](../arithmetic/README.md) covers operator-level hardening, native/interpreted comparisons and reproducibility.

The index was assembled from a MATLAB syntax-tree traversal, a token pass for command-form/zero-argument names, classes and option literals, Octave name-resolution probes, and manual review of the actual callers. Indexing expressions and function calls share syntax in MATLAB. Runtime-selected third-party plugins, library-internal operations, GUI code strings and user callback bodies cannot be exhaustively resolved from the distribution. Vendor source supplied separately from NeuroFreq is outside the repository census.

### Reading the disposition keys

| Key | Meaning in the source-site index |
|---|---|
| CWT, viewer/demo, App-Designer, graphics, dialog, scalp-interp | NF analytic Morlet or Wigner–Ville substitute, regular figure-based viewer, standard graphics/chooser or portable scalp helper. The viewer appendix describes the supported controls and differences. |
| Welch, peaks, MARA-fit, constrained-fit | Same-name MATLAB and Octave routines may differ in PSD detrending, signed peak prominence, fit object classes or bounded optimization. See the exact call path in the preprocessing and transforms appendices. |
| LME, IRLS, correlation | Matrix-based mixed-model fit or lme4, bisquare regression when missing, and explicit Pearson/rank/tau-b calculations. |
| EPT, electrodes | NF computes the signed integral. The external neighbour estimator is used only when an electrode graph is required and the caller supplies none. |
| GPU, workers | Device-only branch or serial Octave execution; native CPU accelerators remain available. |
| types, string-predicate, identifiers, stable-groups | Portable char/cell/numeric paths, table-provider classes and methods, supported MATLAB namespace operations, and stable label reconstruction. `isstring` exists in base Octave, while an actual string array needs a compatible class. |
| signal-package, statistics-package | Dependency on an Octave package or an explicit local numerical equivalent at that call. |
| external-provider, ICLabel-binary, external-wavelet, dynamic | Optional EEGLAB/plugin/binary dispatch or an unresolved runtime target. A symbol lookup does not validate an installed plugin's scientific or binary compatibility. |
| compiler, optional-NF-MEX | Native code is compiled separately for the active interpreter and architecture. A supported M implementation is available. |
| network, JVM, exceptions, runtime-probe | Version/path/file, Java, diagnostics, and download interfaces addressed by the setup or preprocessing adapters. |
| array-type, nan-reduction | Review markers for precision/class and NaN semantics of the particular call forms. Most are already supported on the tested runtimes. |

GNU Octave references: [package loading](https://docs.octave.org/latest/Using-Packages.html), [statistics mixed models](https://gnu-octave.github.io/statistics/fitlmematrix.html), [signal](https://gnu-octave.github.io/packages/signal/) and [Tablicious](https://tablicious.janklab.net/).
