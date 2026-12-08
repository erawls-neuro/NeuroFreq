"""Generate arithmetic option coverage for shipped sources, using the arithmetic audit parsers."""
import argparse
import csv
import gzip
import hashlib
import io
import re
import tempfile
import xml.etree.ElementTree as ET
import zipfile
from collections import defaultdict
from pathlib import Path

from audit_arithmetic import Source, matlab, source_paths

PARSERS = {"hnf_arithmetic_arguments": 3, "hnf_arithmetic_scope": 2, "nf_viewer_options": 1}
CONTROL = {*PARSERS, "hnf_arithmetic_name", "hnf_arithmetic_enabled"}
CALLS = {"call", "call/index", "local call", "handle"}
FIXED = {
    "hnf_scalar_text": "Scalar text validation.",
    "hnf_lower_labels": "Case folding of labels.",
    "hnf_tf_grid": "TF shape validation and reshape.",
    "hnf_file_sha256": "File hashing.",
    "hnf_which_all": "Provider resolution.",
    "hnf_octave_readtable": "Table I/O and type conversion.",
    "hnf_adjust_backend": "ADJUST provider selection.",
    "hnf_eeg_interp": "EEGLAB interpolation or its equivalent singleton Octave calculation.",
    "hnf_ica_protected_channels": "Resolve rank-protection requests to channel identities.",
    "hnf_validate_ica_classifier": "Validate the classifier against the requested ICA rank policy.",
    "nf_adjust_role_atlas": "Fixed electrode-role lookup table and unit directions.",
    "mat2vec": "Column-vector reshape.",
    "hnf_gpu_execution": "GPU capability metadata.",
    "hnf_mex_available": "Native dispatch authorization.",
    "hnf_mex_load_error": "Native load-error classification.",
    "nf_install": "Installer and capability discovery.",
}
# Reviewed single-route operations. A new branch in one of these sources
# takes precedence over its historical note when regenerating the ledger.
COMMON = {
    "nf_icaclean2eeglab": "Convert source fields, event indices and sample units.",
    "hnf_robclip": "The finite-observation policy and clamping bounds are identical.",
    "hnf_surr_timeshift_vec": "Generate circular shifts and index observations; the optional kernel permutes the same samples.",
    "hnf_beall_blink": "Thresholds and regional summaries of channel-standardized component maps.",
    "hnf_beall_horizontal": "Thresholds and regional summaries of channel-standardized component maps.",
    "hnf_mara_peaks": "Peak ordering, half-prominence widths, and interpolation.",
    "hnf_spatial_info_eyes": "Select component and electrode indices from regional classifications.",
    "hnf_topo2all": "EEGLAB convertlocs owns the coordinate transformation.",
    "hnf_trim_and_max": "Sort and select the retained order statistic.",
    "nf_correctlatencies": "Move events in sample units and use the median of detected shifts.",
    "nf_epochbynumber": "Build epoch selections and preserve event metadata.",
    "nf_filter": "EEGLAB pop_eegfiltnew and pop_resample perform filtering and resampling.",
    "nf_makebehavior": "Align, shift, and label behavior-table columns.",
    "nf_readpsychopy": "Read and organize tabular experiment records.",
    "hnf_eeg_epoch2continuous": "Reshape epochs, reconstruct event locations and boundaries.",
    "hnf_event_grid": "Convert time/event coordinates to sample indices.",
    "hnf_spatial_neighbors": "Compute physical electrode distances and compare with the requested cutoff.",
    "hnf_topoplot": "Plot scalp geometry using the established interpolation and display mapping.",
    "nf_aggregate": "Assemble recording arrays and per-observation metadata.",
    "nf_checkset": "Validate dataset shape and metadata.",
    "nf_select": "Select channels, samples, trials or conditions.",
    "hnf_error_expo_nk_function": "Evaluate the fixed-model unweighted residual sum of squares.",
    "hnf_expo_nk_function": "Evaluate the analytic offset/slope model on log frequency.",
    "hnf_specparam_frequency_cache": "Cache the same frequency-grid invariants for both modes.",
    "hnf_stats_check_observations": "Validate observations and grouping.",
    "hnf_stats_layout": "Map axis and observation dimensions.",
    "hnf_stats_measures": "Interpret requested statistical measures.",
    "hnf_stats_trial_grid": "Validate and reshape trial grids.",
    "hnf_subject_codes": "Encode grouping labels as identifiers.",
    "hnf_tfce_options": "Validate options and delegate channel-neighbour construction.",
    "hnf_tfce_pvalues": "Sort permutation maxima, count exceedances and apply the fixed Monte Carlo convention.",
    "hnf_binomial2": "Binomial lag kernel, FFT convolution and RID reconstruction.",
    "hnf_born_jordan2": "Born-Jordan lag kernel, FFT convolution and RID reconstruction.",
    "hnf_lacf2": "Pairwise lag-product placement, with an optional kernel for the same operation.",
    "hnf_tfdshift": "Permute indices in the time-frequency plane.",
}
# A fresh worker starts with a fresh process scope. Record how the chosen
# mode reaches worker-side scientific code, or why the worker needs no flag.
BOUNDARIES = {
    "hnf_runica": "Captures the arithmetic name for recursive ICA workers and EEGLAB eeg_eval.",
    "nf_tfspecparam": "Each spectral fit receives fitOptions.arithmetic, including parfor workers.",
    "nf_stregress": "Parfor workers receive the captured flag in z-scoring and robustfit.",
    "hnf_ept_TFCE_glm": "Captures mode for each worker-side TFCE transform.",
    "hnf_ept_TFCE_corr": "Captures mode for each worker-side TFCE transform.",
    "hnf_ept_TFCE_indsamples_par": "Captures mode for worker-side t maps and TFCE.",
    "hnf_ept_TFCE_onesample_par": "Captures mode for worker-side t maps and TFCE.",
    "hnf_ept_TFCE_lme": "Parfor only invokes the external MATLAB fitlme model; NF transforms run on the client.",
    "hnf_knee_loss": "Captures the selected name for the returned objective, including selection of a robust-only native handle.",
    "hnf_fit_peaks": "Captures the selected name for the returned Gaussian or Cauchy peak function.",
    "nf_tfstats_apply": "Invokes the user-supplied statistical runner inside the selected scope.",
    "nf_run": "Scopes dynamic named, handle, or anonymous targets for the synchronous call.",
    "nf_viewerapp": "Captures resolved mode in viewer data for redraws after the entry scope ends.",
    "nf_viewer_pool": "Re-enters robust mean only after a captured robust choice and a repair predicate.",
    "nf_viewer_scalp": "Passes captured mode through the plotting callback.",
    "nf_viewer_options": "Captures named mode and accepts the stored logical flag between private callbacks.",
    "hnf_lme_octave": "The R process or statistics package performs the selected mixed-model fit.",
    "hnf_lme_lme4": "Rscript uses the same lme4 estimator in each mode.",
}
FIXED_NATIVE = {
    "hnf_lacf2_mex", "hnf_rid_fold_mex", "hnf_stft_mex", "hnf_stockwell_window_mex",
    "hnf_surr_timeshift_mex", "hnf_tfce_tail_mex", "hnf_sosfiltfilt_mex",
}

ROBUST_NATIVE = {
    "hnf_circ_corrcl_mex", "hnf_compsum_mex", "hnf_erpac_perm_mex", "hnf_fixed_spectra_mex",
    "hnf_grid_interp_mex", "hnf_knee_loss_mex", "hnf_mi_mex", "hnf_mvl_mex",
    "hnf_pac_shift_scores_mex", "hnf_peak_objective_mex", "hnf_permuted_t_mex",
    "hnf_prep_traces_mex", "hnf_qc_percentiles_mex", "hnf_qc_window_mex", "hnf_robdiv_mex",
    "hnf_scaled_length_mex", "hnf_powphase_mex",
}


def facts_from_snapshot(folder):
    known, calls = {}, defaultdict(list)
    if (folder / "coverage.csv").exists() and (folder / "operations.csv.gz").exists():
        with (folder / "coverage.csv").open() as f:
            known = {r["source"]: r["sha256"] for r in csv.DictReader(f)}
        with gzip.open(folder / "operations.csv.gz", "rt") as f:
            for r in csv.DictReader(f):
                if r["construct"] in CALLS:
                    calls[r["source"]].append((r["operation"], int(r["line"])))
    return known, calls


def analyze(root):
    known, indexed = facts_from_snapshot(root / "docs/arithmetic")
    files = [p for p in source_paths(root) if p.relative_to(root).parts[0] not in
             {"demo", "tests", "dependencies", "tools"}]
    names = {p.stem for p in files}
    rows, graph, local = {}, {}, set()
    for p in files:
        path = p.relative_to(root).as_posix()
        data = p.read_bytes()
        digest = hashlib.sha256(data).hexdigest()
        suffix = p.suffix.lower()
        row = dict(source=path, sha256=digest, option_interface="", numerical_route="",
                   option_sites="", mode_sites="", direct_project_calls="", boundary=BOUNDARIES.get(p.stem, ""))
        rows[path] = row
        if suffix not in {".m", ".mlapp"}:
            if suffix in {".h", ".hpp", ".hh"}:
                row["option_interface"] = "private native header"
                row["numerical_route"] = "native implementation selected by its callers"
                continue
            row["option_interface"] = "provider ABI"
            if suffix != ".r":
                includes = re.findall(r'^\s*#include\s+"([^"]+)"', data.decode(), re.M)
                graph[path] = {Path(header).stem for header in includes} & names
                row["direct_project_calls"] = " | ".join(sorted(graph[path]))

            if suffix == ".r":
                row["numerical_route"] = "external model"
            elif p.stem == "hnf_tfce_clusters_mex":
                row["numerical_route"] = "MEX receives resolved mode"
            elif p.stem in FIXED_NATIVE:
                row["numerical_route"] = "same kernel in either mode"
            elif p.stem in ROBUST_NATIVE:
                row["numerical_route"] = "robust-mode kernel"
            else:
                raise ValueError(f"Review the native dispatch interface for {path}")
            continue
        label = path
        if suffix == ".mlapp":
            with zipfile.ZipFile(io.BytesIO(data)) as z:
                text = "".join(ET.fromstring(z.read("matlab/document.xml")).itertext()).strip()
            label += "!matlab/document.xml"
        else:
            text = data.decode("utf-8-sig")
        if known.get(label) == digest:
            calls = indexed[label]
        else:
            # Reuse exact AST locations; comments, help text, string literals
            # and shadowing local variable bindings cannot create policy edges.
            obj = Source(label, text)
            matlab(obj, text.replace("\r\n","\n").replace("\r","\n"))
            calls = [(r[5], r[2]) for r in obj.rows if r[4] in CALLS]
        lines = text.splitlines()
        if any(re.match(r"^\s*parfor\b", line) for line in lines) and p.stem not in BOUNDARIES:
            raise ValueError(f"Review mode transfer at the parallel worker boundary in {path}")
        refs = defaultdict(set)
        for op, line in calls:
            if op in names:
                refs[op].add(line)
        parser_calls = {op: sites for op, sites in refs.items() if op in PARSERS}
        private = "private" in p.parts
        if p.stem in CONTROL:
            row["option_interface"] = "scope infrastructure"
        elif parser_calls:
            row["option_interface"] = "private named option" if private else "public named option"
        elif private:
            row["option_interface"] = "private positional"
        else:
            if p.stem not in FIXED:
                raise ValueError(f"Review unscoped public function {path}")
            row["option_interface"] = "fixed public API"
        def format_refs(seen):
            return " | ".join(f"{name}@{','.join(map(str,sorted(ls)))}" for name, ls in sorted(seen.items()))
        row["option_sites"] = format_refs(parser_calls)
        checks = set(refs.get("hnf_arithmetic_enabled", set()))
        for op, sites in parser_calls.items():
            for line in sites:
                lhs = re.search(r"\[([^\[\]]+)\]\s*=",lines[line - 1])
                outs = [s.strip() for s in lhs.group(1).split(",")] if lhs else []
                index = PARSERS[op]
                if len(outs) > index and outs[index] != "~":
                    flag = outs[index]
                    # Search the assigned value in executable source text;
                    # the parser's location anchors the assignment.
                    for k, code in enumerate(lines[line:], line + 1):
                        if re.search(r"(?<!\w)"+re.escape(flag)+r"(?!\w)",code.split("%",1)[0]):
                            checks.add(k)
        if checks and p.stem not in CONTROL:
            local.add(path)
        row["mode_sites"] = ",".join(map(str,sorted(checks)))
        # Pipeline installer actions and parsing dispatch cannot make an
        # unrelated routine numerically mode-sensitive via its support code.
        edges = {k:v for k, v in refs.items() if k not in CONTROL and k != "nf_run" and
                 (k != p.stem or k == "hnf_runica")}
        if p.stem == "hnf_lme_octave":
            edges["hnf_lme_lme4"] = {next(i for i,s in enumerate(lines,1) if "'hnf_lme_lme4.R'" in s)}
        graph[path] = set(edges)
        row["direct_project_calls"] = format_refs(edges)
    # Track indirect calls separately from a mode choice in the file itself.
    reached = set(local)
    while True:
        active = {Path(f).stem for f in reached}
        new = {f for f, callees in graph.items() if callees & active}
        if new <= reached:
            break
        reached.update(new)
    for path, row in rows.items():
        if row["numerical_route"]:
            continue
        p = Path(path)
        if row["option_interface"] == "scope infrastructure":
            row["numerical_route"] = "scope infrastructure"
        elif p.stem in {"nf_run", "nf_tfstats_apply"}:
            row["numerical_route"] = "dynamic target inherits"
        elif path in local:
            row["numerical_route"] = "local mode selection"
        elif path in reached:
            row["numerical_route"] = "mode-sensitive descendant"
        elif p.stem in FIXED or (p.parts[0] == "private" and not p.stem.startswith("nf_viewer")):
            row["numerical_route"] = "support / fixed algorithm"
            row["boundary"] = FIXED.get(p.stem,"Installation, capability, path, or filesystem operation.")
        elif "private" in p.parts:
            row["numerical_route"] = "private fixed calculation or branch implementation"
        else:
            row["numerical_route"] = "one numerical route"
            row["boundary"] = COMMON.get(p.stem, row["boundary"])
    # Reverse references identify the wrappers selecting a private numerical
    # implementation or launching a provider. Private-name matching is
    # unambiguous in this tree; App Designer and Octave share a public name.
    callers = defaultdict(set)
    for path, callees in graph.items():
        for callee in callees:
            callers[callee].add(path)
    for path, row in rows.items():
        row["named_callers"] = " | ".join(sorted(callers[Path(path).stem]))
    return rows


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path, nargs="?", default=Path(__file__).resolve().parents[1])
    cli.add_argument("--check", action="store_true", help="Fail if the committed ledger needs regeneration.")
    args = cli.parse_args()
    root = args.root.resolve()
    dest = root / "docs/arithmetic/evidence/option-coverage.csv"
    rows = analyze(root)
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        result = Path(tmp) / dest.name
        with result.open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=next(iter(rows.values())), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows[p] for p in sorted(rows))
        if args.check:
            if not dest.exists() or result.read_bytes() != dest.read_bytes():
                raise SystemExit("Arithmetic option coverage is stale. Regenerate the ledger.")
        else:
            result.replace(dest)
    print(f"Checked {len(rows)} production sources.")

if __name__ == "__main__":
    main()
