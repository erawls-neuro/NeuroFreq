# NeuroFreq arithmetic inventory

The line-level evidence and measured inventories in this directory refer to the arithmetic/Octave review of the earlier release. The [development audit](../deployment/audit.md) tracks the current source and runtime changes.

[Snapshot counts](snapshot.md) reports the source revision fingerprint, sites by language, raw arithmetic operator counts, and the robust helpers called from outside the arithmetic module and its tests.

| File | Contents |
| --- | --- |
| `operations.csv.gz` | One row per recorded site, with the source path, enclosing function, one-based line and character column, syntax, operator or callee, disposition, rationale, candidate policy where applicable, and original line. |
| `operation_counts.csv` | Counts by language, construct, operation, family and disposition, sorted by frequency. The indexed variable names are collapsed only in this summary. |
| [Option coverage](option-coverage.md) | Public and inherited arithmetic choices, callback and worker boundaries, provider interfaces, and functions with one numerical route. |
| `coverage.csv` | The exact files scanned, their SHA-256 hashes, line counts and source-site counts. The App Designer row identifies its internal executable class; its digest is the digest of the entire archive. |
| `snapshot.json` | Machine-readable totals and SHA-256 of the ordered input paths and hashes. |

An arithmetic use can merit different policies in adjacent lines. Take an array subscript `end-1`, a unit conversion `x/1000`, a denominator `y./baseline`, and a matrix solve `A\b`. The subscript must still reach the preceding sample, and 1000 is a known nonzero scale. Baseline division needs a defined policy for missing or unresolved baselines. For a solve, rank, conditioning and the residual matter; introducing a ridge or changing the effective rank changes the answer. The location and source line let a reviewer distinguish these cases.

### Coverage

The MATLAB analysis uses the MISS_HIT parser. It records unary and binary operations including transpose/conjugate transpose, colon ranges and strides, comparison/mask logic, numeric constants, calls, function handles, and array references. A second lexer pass reconciles each MATLAB operator and colon against its location in the inventory, including ignored `~` argument placeholders. Matrix constructors, assignments and subscript-only colons are included as structural records. Division and multiplication retain their exact MATLAB spelling (including dots). Operand dimensions and classes are determined at runtime.

The C/C++ and R passes use tree-sitter parse trees. Statements in conditional compilation branches are visited regardless of the host ABI. For C function-like macros, replacement statements are parsed once at their definition; use sites have distinct rows. C pointer operations, casts, array accesses and compound assignments are distinguished from numerical operations. R includes the optional mixed-effects provider adapter. All emitted operator coordinates are checked against the source text. The scanner fails on an unparsed input.

The scope includes every tracked or unignored M-file, executable App Designer class, C/C++ source/header and R source in the toolbox, including tests. Third-party packages downloaded at runtime, formulas or names constructed dynamically, numerical operations internal to linked libraries, generated binaries, documentation/build tooling and documentation code snippets are outside this count. The editor-state copy of the app's class is not counted twice. The number of sites is a source count. Loop trip counts, overloaded methods, GPU execution and changing input dimensions affect runtime work.

### Using the dispositions

- **Delegate** identifies a named robust arithmetic call or function handle. **Native delegation** identifies a MEX or macro call. Neither alone establishes that the call ran.
- **Helper primitive** marks the underlying calculation inside a robust algorithm. Replacing its own primitive with the public wrapper could recurse or change the numerical method.
- **Retain structure / predicate / index arithmetic** preserves selection, allocation, exact counters and control logic. MATLAB indexing and handle invocation share parentheses. The scanner identifies bindings in the enclosing scopes. A reference to a bound function handle can consequently be listed as an index. Inspect its source line when that distinction matters.
- **Retain formula / retain numerical primitive / retain algorithm** records the policy for the syntax or callee family. **Retain; review domain** flags denominator, rank or exponent choices that require input-specific interpretation. Candidate helper names are review prompts. These labels are rule-based classifications, not a claim of manual per-expression verification or a bound on floating-point error. The numerical regression suites and per-module results supply execution evidence.
- **Other call/index** keeps unresolved local, vendor or dynamically dispatched uses in the inventory. Higher-order calls such as `arrayfun` appear at the call and their visible callback expressions appear at their own definitions.

### Regeneration

The inventory tool is independent of MATLAB and Octave execution and is unnecessary to run NeuroFreq. For this snapshot the parser versions were MISS_HIT 0.9.44, tree-sitter 0.25.2, tree-sitter-c 0.24.1, tree-sitter-cpp 0.23.4 and the R grammar at commit `58a22794466c0fc15b0d3b40531db751593721e8`. The R binding requires a C compiler when installed from source.

```sh
python -m pip install miss-hit==0.9.44 tree-sitter==0.25.2 tree-sitter-c==0.24.1 tree-sitter-cpp==0.23.4
python -m pip install git+https://github.com/r-lib/tree-sitter-r@58a22794466c0fc15b0d3b40531db751593721e8
python tools/audit_arithmetic.py
```

To inspect all multiply/divide/solve expressions and the robust division delegates in a given function, use Python's CSV reader so quoted source lines remain intact.

```python
import csv, gzip

with gzip.open("docs/arithmetic/operations.csv.gz", "rt", encoding="utf-8") as sites:
    for row in csv.DictReader(sites):
        if row["function"] == "nf_normbase" and row["operation"] in {"*", ".*", "/", "./", "\\", "hnf_robdiv"}:
            print(row["line"], row["column"], row["operation"], row["source_line"])
```

### Implementation and validation

- [Arithmetic library and scientific contracts](library.md)
- [Standard-mode reference formulas and all-helper benchmarks](conventional-formulas.md)
- [Arithmetic keyword coverage and worker boundaries](option-coverage.md)
- [Whole-toolbox native performance review](native.md)
- [Numerical checks by component](component-checks.md)
- [MATLAB/Octave compatibility by source site](../octave/README.md)

[Native candidates by source](native-candidates.csv) lists the disposition of every source, including previously compiled kernels, newly measured candidates and unmeasured work. The [release verification](verification.md) records test coverage on both Octave runtimes.
