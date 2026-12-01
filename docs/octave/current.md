# Octave compatibility in the revised source

The current census covers 304 M-files and 1 App Designer archive. The shared arithmetic source-tree SHA-256 is `10676e927332a6c1fdd8e96a3e909c3eeb50ec4b4b1d1425a577e88c353dafde`.

[Current sites](current-sites.tsv) contains 4,064 labeled occurrences across 284 files. [File coverage](current-files.tsv) includes every M-file, including those with zero occurrences. [Symbol resolution](current-symbols.tsv) records bare lookup before and after package loading. Each row gives the interpreter result for the installations below.

| GNU Octave | M-files parsed | Package versions used for symbol lookup |
|---|---:|---|
| 9.4.0 | 304/304 | signal 1.4.6, statistics 1.7.3, optim 1.6.2, io 2.6.4, tablicious 0.4.7 |
| 11.3.0 | 304/304 | signal 1.4.8, statistics 2.1.2, optim 1.6.3, io 2.7.2, datatypes 1.6.2 |

GNU Octave's internal `__parse_file__` parsed each M-file without executing it. The App Designer class is extracted from `matlab/document.xml` and parsed by MISS_HIT. Octave cannot instantiate its MATLAB UI classes. The ordinary M-file viewer provides the Octave entry point. The site coordinates are one-based, with App Designer line numbers in the decoded executable class.

## Reading the evidence

The scanner uses the arithmetic operation census, executable MATLAB tokens, and the original audit's list of known interfaces and external providers. It records calls, callable references, selected keywords, OS/runtime guards, package probes, callback registration, numeric option literals and class annotations. It also records calls lexically inside each `parfor` body. One expression can have several roles. The symbol matrix covers simple or qualified candidate function names, including names that resolve normally. A blank function field means the syntax-tree ledger supplies no call/function context on that line.

The `core` columns report an isolated Octave session started with `-qf`; the `packages` columns report the same session after loading the packages above. `runtime` means the name resolved outside a package directory, and `absent` means bare lookup found no entry point. Private functions, methods selected by argument class, the repository's functions and external plugins may still resolve in their calling context. A resolved name says nothing about signature, type, graphics toolkit, numerical equivalence or whether that branch runs. Variable indexing and function-handle invocation share syntax. Dynamically generated names and user-supplied callbacks can only be resolved at runtime. String literals referencing a capability record the name even when they merely configure or test it.

The [feature appendices](README.md), [current execution results](../arithmetic/verification.md) and [original audit](compatibility-sites.tsv) document the substitutes, scientific checks and remaining dependencies. Native source, R code and embedded operations within external packages are outside this M-file/App Designer index. Bundled native and R files are part of the [arithmetic census](../arithmetic/README.md).

| Disposition | Labeled occurrences | Interpretation |
|---|---:|---|
| App-Designer | 129 | MATLAB App Designer class, component or lifecycle API. Octave opens the separate nf_viewerapp.m regular-figure implementation. |
| CWT | 17 | MATLAB analytic cwt/amor call or probe. Octave uses hnf_octave_amor with an explicit frequency grid. |
| GPU | 51 | MATLAB device/distributed data or capability check. Octave uses host arrays; dispatchers select the CPU and helpers can reject unsupported storage. |
| ICLabel-binary | 1 | External MatConvNet/ICLabel architecture-specific binary. Its installer or vendor must supply a compatible build. |
| IRLS | 3 | MATLAB robustfit or its availability probe. The Octave wrapper implements coefficient-only bisquare fits when the provider is absent. |
| JVM | 131 | Java bridge or Java class. Requires a working runtime on the path that actually calls it. |
| LME | 7 | Gaussian mixed model. MATLAB fitlme, Octave statistics fitlmematrix, or Rscript+lme4 with the requested covariance and fit method. |
| MARA-fit | 10 | Optional nonlinear fit API or class. The MARA Octave path performs the documented direct fit. |
| OS | 15 | Host-specific branch, path convention or external process. Check the branch and installed executable on the target OS. |
| Welch | 8 | Welch/coherence call or probe. Octave signal uses different overlap/detrending conventions; preprocessing.md gives the conversions. |
| adapter | 73 | NeuroFreq's interpreter-aware adapter. See its source and the corresponding feature appendix. |
| array-option | 8 | Dimension, normalization or output-type flag on a numeric operation. The enclosing operation determines support. |
| array-type | 172 | Class-preserving allocation/conversion flag. Most call forms work on both tested runtimes. |
| callback | 727 | Function handle, anonymous function or graphics callback registration. Named handles may refer to local, package or caller code. |
| capability probe | 32 | Literal name checked for path, provider, class or built-in availability. It need not be called. |
| class-method | 334 | Method of inputParser or containers.Map. Bare symbol lookup omits methods that Octave dispatches on their first argument. |
| compiler | 9 | Interpreter-specific toolchain. Octave uses mkoctfile --mex; MATLAB uses the selected mex compiler. |
| constrained-fit | 5 | MATLAB Optimization Toolbox or Octave optim/fmincon or core sqp. Bounds, objective and runtime-selected solver are documented in transforms.md. |
| correlation | 3 | Correlation API. Statistics paths use an explicit Octave implementation for type and tie behavior. |
| dialog | 7 | Desktop or graphics-toolkit dialog. Scripted arguments avoid requiring an interactive chooser. |
| dynamic | 54 | Runtime-selected function, callback or evaluated string. Inspect the caller and runtime provider. |
| electrodes | 7 | External EPT montage neighbour estimator. Supply a neighbour matrix to run without it. |
| exceptions | 3 | MATLAB-specific exception methods and reporting. Inspect the guarded diagnostic fallback. |
| external-provider | 577 | External EEGLAB/ICA/plugin entry point or provider probe. Execution depends on the selected compatible external installation. |
| external-wavelet | 3 | External HAPPE denoising path requires its wavelet provider. See preprocessing.md for the Octave limitation. |
| figure-file | 1 | Figure persistence is runtime-specific. Octave writes its native figure format. |
| graphics | 6 | MATLAB figure/layout/export API or probe. Octave branches use ordinary axes, print or other supported graphics calls. |
| identifiers | 18 | MATLAB namespace utility. Check runtime name and provider; class-method resolution differs from bare which. |
| nan-reduction | 87 | Missing-data policy literal. The enclosing reduction or class provider determines support. |
| network | 11 | MATLAB/Octave URL interfaces differ. The setup adapters select the available transfer implementation. |
| octave-runtime | 102 | Octave-specific interpreter, package, file or graphics facility. Inspect the surrounding runtime dispatch. |
| optional-NF-MEX | 155 | NeuroFreq native kernel or capability name. Build for the active interpreter/ABI. The interpreted scientific path remains available. |
| package | 8 | Named Octave package, dependency or loader argument. Installed versions for the measured runs are reported below. |
| peaks | 4 | Peak-finding API/probe. Signed signal and prominence options differ. See the MARA adapter. |
| progress-provider | 2 | Optional user-supplied progress callback. nf_stregress falls back to its local progress reporter. |
| receiver/index | 3 | Qualified field or receiver expression with no bare symbol. In these benchmark rows, the result struct comes from a call inside evalc. |
| robust helper | 817 | NeuroFreq arithmetic implementation or mode hand-off. Its M-file is in this census; native kernel calls have separate rows. |
| runtime option | 21 | Runtime-specific option for package search, release metadata, interpolation, persistence or a toolbox license test. |
| runtime-probe | 27 | Interpreter, license, release, exception or path capability probe. A name being present does not establish a compatible call. |
| scalp-interp | 4 | Interpolation method and degenerate/scattered grid handling vary. See the viewer and preprocessing appendices. |
| signal-package | 32 | Signal-processing function. Check the measured core/package resolution and the signature at this call. |
| stable-groups | 39 | Stable ordering or membership option. One/two outputs and the third index output have different availability. |
| statistics-package | 10 | Distribution, rank or distance function. Check measured Octave provider and version. |
| string-predicate | 125 | The predicate exists in Octave. Text may arrive as char or a provider's string object. |
| types | 120 | Text, import, temporal or table interface. Octave support depends on a class/provider and method; adapters use portable alternatives where necessary. |
| viewer/demo | 8 | MATLAB viewer/Wigner–Ville API or probe. Octave has regular-figure and discrete Wigner–Ville implementations. |
| worker body | 58 | Call or callable reference within a parfor body. Octave evaluates it on the client. MATLAB worker path and captured arithmetic mode apply on a pool. |
| workers | 20 | Octave accepts parfor and evaluates its loop serially. Pool creation, futures and worker-state tests require MATLAB Parallel Computing Toolbox. |

### Reproduction

From the checkout, use the parser versions specified in [the arithmetic audit](../arithmetic/README.md). Generate the arithmetic census first, then pass each installed Octave executable to the compatibility scanner. The scanner checks the complete source roster and each source digest before accepting any operation coordinates.

```sh
python tools/audit_arithmetic.py
python tools/audit_octave.py --octave /path/to/octave-9 --octave /path/to/octave-11
```
