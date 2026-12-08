# Arithmetic option coverage

[The per-source ledger](evidence/option-coverage.csv) records the option interface and numerical route of each distributed MATLAB function file, App Designer class, MEX source and included numerical headers, and R provider. Each row includes a SHA-256 digest, source lines that parse or read the choice, named calls into other project files, and known callback or provider boundaries. Tests, demonstrations, developer tools, and independently installed dependencies are outside the production ledger. The [operation inventory](coverage.csv) includes demonstrations and tests.

| Ledger entry | Interpretation |
|---|---|
| Public named option | A direct call accepts `'arithmetic','standard'` or `'arithmetic','robust'`. The top-level default is standard. A nested call that omits the option inherits the active scope. |
| Private named option / private positional | A MATLAB private helper either parses a named option or is called with its internal positional signature. The surrounding public scope remains active. |
| Local mode selection | The source reads the current mode, uses a captured setting, or conditionally forwards that setting. Some input types and estimator choices have the same formula in both modes. |
| Mode-sensitive descendant | The source establishes or inherits a mode and reaches a project function with a local mode choice. The named calls and their line numbers identify the path to inspect. |
| One numerical route / fixed calculation | Both settings use the same calculation in that source. Examples include bounds, array layout, rank-order selection, discrete counts and externally implemented estimators. A private implementation may already have been selected by its caller. |
| Dynamic target inherits | The dispatcher invokes a supplied function handle inside the caller's scope. The selected target determines which numerical operations change. |
| Fixed public API / scope infrastructure | Installer, dispatch, file I/O, label/shape validation, static atlas and arithmetic scope functions retain their specific signatures. The ledger records their purpose. |
| Provider ABI | MEX and R sources use their provider-specific calling convention. Private native headers identify their callers. Each kernel is identified as robust-only, shared by both paths, or passed an explicit resolved mode. |

The MATLAB call graph uses syntax-tree call and function-handle sites. It includes local functions within the source and cannot establish whether a particular data-dependent branch ran. A GUI callback can outlive the original call and a MATLAB worker starts a separate process. The ledger records how the viewer stores its choice for redraws, how returned spectral objective functions retain the choice made at construction, how recursive EEGLAB ICA and spectral/TFCE workers receive it, and which work is delegated to external model fitters. Sources with the same public name, including the MATLAB and Octave viewers, share incoming named references. The external R mixed-effects provider is named dynamically by its script path.

Use the parser dependencies specified in the [inventory guide](README.md). Run the following from the repository root after a source change.

```sh
python tools/audit_arithmetic_options.py
python tools/audit_arithmetic_options.py --check
```

The script reuses a file's operation inventory only when its SHA-256 digest matches the current bytes. Stale or newly added MATLAB files are reparsed. The [public option regression](../../tests/test_nf_arithmetic_option_coverage.m) passes an invalid arithmetic name to each exposed MATLAB function and checks the exact error identifier. The App Designer constructor has a separate [viewer suite](../../tests/test_nf_viewer.m). The [scientific component tests](component-checks.md) exercise the results of valid numerical choices.
