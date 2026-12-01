"""Audit the current MATLAB/App Designer sources against an arithmetic census and GNU Octave.

Run from the checkout: python tools/audit_octave.py --octave octave-cli [--octave ...]
Use the same development-only Python packages as tools/audit_arithmetic.py.
"""
import argparse
import csv
import gzip
import hashlib
import io
import json
import re
import shutil
import subprocess
import tempfile
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

from miss_hit_core import m_ast as ma
from miss_hit_core.config import Config
from miss_hit_core.errors import Message_Handler
from miss_hit_core.m_lexer import MATLAB_Lexer
from miss_hit_core.m_parser import MATLAB_Parser

from audit_arithmetic import source_paths


# Keep the before-tree inventory as the seed for known vendor and licensed
# interfaces. Additions below cover the new adapters and runtime facilities.
ADDITIONS = {
    "workers": "parfevalOnAll parallel.pool.Constant fetchOutputs parfeval getCurrentTask",
    "GPU": "distributed tall gpuArray.zeros",
    "OS": "ispc ismac isunix computer system",
    "octave-runtime": """OCTAVE_VERSION __octave_config_info__ available_graphics_toolkits
        graphics_toolkit isguirunning canonicalize_file_name make_absolute_filename file_in_loadpath
        hash pkg fftw hgsave ranks viridis""",
    "package": "signal statistics optim io tablicious datatypes",
    "constrained-fit": "sqp optimoptions",
    "LME": "fitlmematrix",
    "types": """istimetable isdatetime isduration isnat ismissing readmatrix categories
        categorical datetime duration readcell writetable xlsread""",
    "signal-package": "spectrogram hamming fir1 kaiser window hann freqz resample filtfilt",
    "statistics-package": "normcdf norminv tcdf tinv classify pdist tiedrank",
    "network": "urlwrite urlread weboptions websave webread",
    "runtime-probe": "ver mexext MException userpath javaaddpath",
    "figure-file": "savefig openfig hgload",
    "dynamic": "feval eval evalin evalc str2func",
    "JVM": "javaMethod javaObject javaArray usejava",
    "App-Designer": "uigridlayout uitabgroup uiknob uislider uitextarea",
    "class-method": "addRequired addParameter addOptional parse isKey keys remove",
    "progress-provider": "nf_progress",
    "adapter": """hnf_octave_amor hnf_lme_octave hnf_octave_readtable hnf_robustfit hnf_stats_corr
        hnf_adjust_backend hnf_mara_peaks hnf_file_sha256 hnf_which_all hnf_subject_codes
        hnf_gpu_execution nf_octave_packages nf_viewer_pool nf_viewer_scalp hnf_tfce_integrate""",
}
REASONS = {
    "class-method": "Method of inputParser or containers.Map. Bare symbol lookup omits methods that Octave dispatches on their first argument.",
    "progress-provider": "Optional user-supplied progress callback. nf_stregress falls back to its local progress reporter.",
    "capability probe": "Literal name checked for path, provider, class or built-in availability. It need not be called.",
    "receiver/index": "Qualified field or receiver expression with no bare symbol. In these benchmark rows, the result struct comes from a call inside evalc.",
    "runtime option": "Runtime-specific option for package search, release metadata, interpolation, persistence or a toolbox license test.",
    "workers": "Octave accepts parfor and evaluates its loop serially. Pool creation, futures and worker-state tests require MATLAB Parallel Computing Toolbox.",
    "worker body": "Call or callable reference within a parfor body. Octave evaluates it on the client. MATLAB worker path and captured arithmetic mode apply on a pool.",
    "GPU": "MATLAB device/distributed data or capability check. Octave uses host arrays; dispatchers select the CPU and helpers can reject unsupported storage.",
    "OS": "Host-specific branch, path convention or external process. Check the branch and installed executable on the target OS.",
    "octave-runtime": "Octave-specific interpreter, package, file or graphics facility. Inspect the surrounding runtime dispatch.",
    "package": "Named Octave package, dependency or loader argument. Installed versions for the measured runs are reported below.",
    "constrained-fit": "MATLAB Optimization Toolbox or Octave optim/fmincon or core sqp. Bounds, objective and runtime-selected solver are documented in transforms.md.",
    "LME": "Gaussian mixed model. MATLAB fitlme, Octave statistics fitlmematrix, or Rscript+lme4 with the requested covariance and fit method.",
    "types": "Text, import, temporal or table interface. Octave support depends on a class/provider and method; adapters use portable alternatives where necessary.",
    "string-predicate": "The predicate exists in Octave. Text may arrive as char or a provider's string object.",
    "signal-package": "Signal-processing function. Check the measured core/package resolution and the signature at this call.",
    "statistics-package": "Distribution, rank or distance function. Check measured Octave provider and version.",
    "package-resolved": "At least one probed runtime resolves this symbol only after loading packages, or changes its provider when packages load.",
    "network": "MATLAB/Octave URL interfaces differ. The setup adapters select the available transfer implementation.",
    "runtime-probe": "Interpreter, license, release, exception or path capability probe. A name being present does not establish a compatible call.",
    "figure-file": "Figure persistence is runtime-specific. Octave writes its native figure format.",
    "dynamic": "Runtime-selected function, callback or evaluated string. Inspect the caller and runtime provider.",
    "callback": "Function handle, anonymous function or graphics callback registration. Named handles may refer to local, package or caller code.",
    "JVM": "Java bridge or Java class. Requires a working runtime on the path that actually calls it.",
    "App-Designer": "MATLAB App Designer class, component or lifecycle API. Octave opens the separate nf_viewerapp.m regular-figure implementation.",
    "adapter": "NeuroFreq's interpreter-aware adapter. See its source and the corresponding feature appendix.",
    "external-provider": "External EEGLAB/ICA/plugin entry point or provider probe. Execution depends on the selected compatible external installation.",
    "external-wavelet": "External HAPPE denoising path requires its wavelet provider. See preprocessing.md for the Octave limitation.",
    "ICLabel-binary": "External MatConvNet/ICLabel architecture-specific binary. Its installer or vendor must supply a compatible build.",
    "optional-NF-MEX": "NeuroFreq native kernel or capability name. Build for the active interpreter/ABI. The interpreted scientific path remains available.",
    "compiler": "Interpreter-specific toolchain. Octave uses mkoctfile --mex; MATLAB uses the selected mex compiler.",
    "CWT": "MATLAB analytic cwt/amor call or probe. Octave uses hnf_octave_amor with an explicit frequency grid.",
    "Welch": "Welch/coherence call or probe. Octave signal uses different overlap/detrending conventions; preprocessing.md gives the conversions.",
    "peaks": "Peak-finding API/probe. Signed signal and prominence options differ. See the MARA adapter.",
    "correlation": "Correlation API. Statistics paths use an explicit Octave implementation for type and tie behavior.",
    "IRLS": "MATLAB robustfit or its availability probe. The Octave wrapper implements coefficient-only bisquare fits when the provider is absent.",
    "MARA-fit": "Optional nonlinear fit API or class. The MARA Octave path performs the documented direct fit.",
    "EPT": "External EPT binary. Shared NeuroFreq signed integration is available.",
    "electrodes": "External EPT montage neighbour estimator. Supply a neighbour matrix to run without it.",
    "dialog": "Desktop or graphics-toolkit dialog. Scripted arguments avoid requiring an interactive chooser.",
    "viewer/demo": "MATLAB viewer/Wigner–Ville API or probe. Octave has regular-figure and discrete Wigner–Ville implementations.",
    "graphics": "MATLAB figure/layout/export API or probe. Octave branches use ordinary axes, print or other supported graphics calls.",
    "identifiers": "MATLAB namespace utility. Check runtime name and provider; class-method resolution differs from bare which.",
    "exceptions": "MATLAB-specific exception methods and reporting. Inspect the guarded diagnostic fallback.",
    "stable-groups": "Stable ordering or membership option. One/two outputs and the third index output have different availability.",
    "array-type": "Class-preserving allocation/conversion flag. Most call forms work on both tested runtimes.",
    "nan-reduction": "Missing-data policy literal. The enclosing reduction or class provider determines support.",
    "array-option": "Dimension, normalization or output-type flag on a numeric operation. The enclosing operation determines support.",
    "scalp-interp": "Interpolation method and degenerate/scattered grid handling vary. See the viewer and preprocessing appendices.",
    "robust helper": "NeuroFreq arithmetic implementation or mode hand-off. Its M-file is in this census; native kernel calls have separate rows.",
    "unresolved": "No bare symbol was found in either measured interpreter after loading the listed packages. This may be a class method, callback, or undeclared external dependency.",
}
CALLS = {"call", "call/index", "local call", "handle"}
NAME = re.compile(r"^[A-Za-z_]\w*(?:\.\w+)*$")
BARE = set("parfor ispc isunix ismac gcp parpool gpuDevice gpuDeviceCount userpath mexext computer".split())
ARRAY_FLAGS = set("all double native includemissing omitmissing omitnan includenan".split())
CALLBACK_PROPERTIES = {
    "ButtonDownFcn", "ButtonPushedFcn", "KeyPressFcn", "Callback",
    "ValueChangedFcn", "SelectionChangedFcn", "CloseRequestFcn",
}
REDUCTIONS = set("min max mean median sum prod std var any all vecnorm norm cumsum".split())


def write_tsv(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as out:
        w = csv.writer(out, delimiter="\t", lineterminator="\n")
        w.writerow(fields)
        w.writerows(rows)


def verified_sources(root, census):
    with (census / "coverage.csv").open() as f:
        coverage = {r["source"].split("!", 1)[0]: r for r in csv.DictReader(f)}
    paths = {p.relative_to(root).as_posix(): p for p in source_paths(root)}
    if coverage.keys() != paths.keys():
        raise ValueError(f"Source roster and arithmetic census differ: {sorted(coverage.keys() ^ paths.keys())}")
    sources = {}
    tree = hashlib.sha256()
    for name, path in sorted(paths.items()):
        raw = path.read_bytes()
        sha = hashlib.sha256(raw).hexdigest()
        if sha != coverage[name]["sha256"]:
            raise ValueError(f"Stale arithmetic census: {name}")
        tree.update((name + "\0" + sha + "\n").encode())
        if path.suffix == ".mlapp":
            with zipfile.ZipFile(io.BytesIO(raw)) as z:
                xml = ET.fromstring(z.read("matlab/document.xml"))
            sources[coverage[name]["source"]] = "".join(xml.itertext()).strip()
        elif path.suffix == ".m":
            sources[name] = raw.decode("utf-8-sig")
    key = tree.hexdigest()
    if json.loads((census / "snapshot.json").read_text())["source_tree_sha256"] != key:
        raise ValueError("Arithmetic census source-tree hash mismatch")
    return sources, key


# Run outside the checkout to avoid implicitly placing project code on the
# core path. Record real parsed files individually and query symbols without
# executing them. which cannot resolve methods without a receiver.
PROBE = """
names = strsplit(strtrim(fileread('names')), '\\n');
files = strsplit(strtrim(fileread('files')), '\\n');
fid = fopen('version','w'); fprintf(fid,'%s',version); fclose(fid);
fid = fopen('parses','w');
for i=1:numel(files)
  try, __parse_file__(files{i},false); outcome='parsed';
  catch e, outcome=regexprep(e.message,'\\s+',' '); end
  fprintf(fid,'%s\\n',outcome);
end
fclose(fid);
core=cell(size(names));
for i=1:numel(names)
  try, core{i}=which(names{i}); catch, core{i}=''; end
end
warning('off','Octave:shadowed-function');
ps=pkg('list'); installed=cellfun(@(p) p.name,ps,'UniformOutput',false);
if any(strcmp(installed,'datatypes')), tablepkg='datatypes'; else, tablepkg='tablicious'; end
fid=fopen('packages','w');
for p={'signal','statistics','optim','io',tablepkg}
  j=find(strcmp(installed,p{1}),1);
  if isempty(j), info='absent';
  else
    try, pkg('load',p{1}); info=ps{j}.version;
    catch e, info=['load error: ' regexprep(e.message,'\\s+',' ')]; end
  end
  fprintf(fid,'%s %s\\n',p{1},info);
end
fclose(fid);
fid=fopen('symbols','w');
for i=1:numel(names)
  try, after=which(names{i}); catch, after=''; end
  fprintf(fid,'%s\\t%s\\t%s\\n',names{i},core{i},after);
end
fclose(fid);
"""


def normalize_hit(path):
    if not path:
        return "absent"
    match = re.search(r"/(?:packages|octave/[^/]+/packages)/([^/]+)/", path.replace("\\", "/"))
    if match:
        return match.group(1)
    return "runtime"


def probe(exe, names, files):
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        (tmp / "probe.m").write_text(PROBE)
        (tmp / "names").write_text("\n".join(sorted(names)) + "\n")
        (tmp / "files").write_text("\n".join(map(str, files)) + "\n")
        subprocess.run([exe, "-qf", "probe.m"], cwd=tmp, check=True, stdout=subprocess.DEVNULL)
        with (tmp / "symbols").open() as f:
            symbols = {n: (normalize_hit(a), normalize_hit(b)) for n,a,b in csv.reader(f, delimiter="\t")}
        return ((tmp / "version").read_text(), symbols, (tmp / "packages").read_text().splitlines(),
                (tmp / "parses").read_text().splitlines())


class WorkerCalls(ma.AST_Visitor):
    """Identify provider calls lexically inside parfor, including nested control flow."""
    def __init__(self):
        self.depth = 0
        self.sites = set()

    def visit(self, node, parent, relation):
        if isinstance(node, ma.Parallel_For_Statement):
            self.depth += 1
        elif self.depth and isinstance(node, (ma.Function_Call, ma.Function_Pointer, ma.Reference)):
            loc = node.loc()
            self.sites.add((loc.line, loc.col_start + 1))

    def visit_end(self, node, parent, relation):
        if isinstance(node, ma.Parallel_For_Statement):
            self.depth -= 1


def inspect_tokens(name, text, policies, add):
    config = Config()
    text = text.replace("\r\n", "\n").replace("\r", "\n")
    mh = Message_Handler("lint")
    mh.register_file(name)
    def lexer():
        return MATLAB_Lexer(config.language, mh, text, name)
    tokens = []
    lex = lexer()
    while (t := lex.token()) is not None:
        if t.kind not in {"COMMENT","CONTINUATION","NEWLINE"}:
            tokens.append(t)
    call_stack = []
    worker = False
    for i, tok in enumerate(tokens):
        n = tok.value or ""
        k = tok.kind
        ln, col = tok.location.line, tok.location.col_start + 1
        if k == "BRA":
            call_stack.append(tokens[i-1].value if i else "")
        elif k == "KET" and call_stack:
            call_stack.pop()
        enclosing = call_stack[-1] if call_stack else ""
        if k in {"IDENTIFIER","KEYWORD"} and n in BARE:
            if n=="parfor": worker = True
            add(ln, col, n, "keyword" if n=="parfor" else "bare identifier", policies[n])
        elif k == "IDENTIFIER" and n in CALLBACK_PROPERTIES and "!matlab/" in name:
            add(ln, col, n, "callback property", "App-Designer")
        elif k == "IDENTIFIER" and n == "matlab" and "!matlab/" in name:
            parts=[n]; j=i+1
            while j+1<len(tokens) and tokens[j].kind=="SELECTION" and tokens[j+1].kind=="IDENTIFIER":
                parts.append(tokens[j+1].value); j+=2
            if len(parts)>=3 and parts[1] in {"apps","ui"}:
                add(ln,col,".".join(parts),"class","App-Designer")
        elif k=="AT" and i+1<len(tokens) and tokens[i+1].kind=="BRA":
            add(ln,col,"@()","anonymous function","callback")
        elif k in {"CARRAY","STRING"}:
            if n in {"like","omitnan","includenan","omitmissing","includemissing","stable"}:
                key = ("array-type" if n=="like" else "stable-groups" if n=="stable" else "nan-reduction")
                add(ln,col,n,"option literal",key)
            elif n in ARRAY_FLAGS and enclosing in REDUCTIONS:
                add(ln,col,n,"option literal","array-option")
            elif n in CALLBACK_PROPERTIES:
                add(ln,col,n,"callback property","callback")
            elif n.startswith("java.") or n.startswith("javax."):
                add(ln,col,n,"class literal","JVM")
            elif n in policies and (n not in {"fit","like","width","height","table","signal","io","statistics","optim","parfor","corr","string","categorical"}
                or enclosing in {"which","exist","isa","pkg","nf_function_available","str2func"}
                or name in {"private/nf_check_features.m","private/nf_catalog.m","private/nf_octave_packages.m"}):
                add(ln,col,n,"name/class literal",policies[n])
            elif enclosing in {"which","nf_function_available"} and NAME.fullmatch(n):
                add(ln,col,n,"capability literal","capability probe")
            elif enclosing == "exist" and NAME.fullmatch(n) and i+2<len(tokens) and tokens[i+2].value in {"file","builtin","class"}:
                add(ln,col,n,"capability literal","capability probe")
            elif (n in {"-release","-all","-v7.3","-mat7-binary","-mat","-v7","-v6"}
                  or (enclosing=="file_in_loadpath" and n=="all")
                  or (enclosing=="griddata" and n in {"v4","linear","nearest","cubic","natural"})
                  or (n.endswith("_Toolbox") and (enclosing=="license" or name=="private/nf_check_features.m"))):
                add(ln,col,n,"option literal","runtime option")
            elif n.startswith("Rscript "):
                add(ln,col,"Rscript","command literal","LME")
    if worker:
        parsed = MATLAB_Parser(mh, lexer(), config).parse_file()
        visitor=WorkerCalls()
        parsed.visit(None,visitor,"Root")
        return visitor.sites
    return set()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--census", type=Path, help="directory from audit_arithmetic.py")
    parser.add_argument("--out", type=Path)
    parser.add_argument("--octave", action="append", help="Octave executable, repeat for multiple versions")
    args = parser.parse_args()
    root = args.root.resolve()
    census = args.census or root / "docs/arithmetic"
    out = args.out or root / "docs/octave"
    sources, digest = verified_sources(root,census)
    with (root / "docs/octave/compatibility-sites.tsv").open() as f:
        policies = {r["API_or_form"]:r["disposition_key"] for r in csv.DictReader(f, delimiter="\t")}
    for group, names in ADDITIONS.items():
        policies.update(dict.fromkeys(names.split(), group))
    # Octave core replacements, actual MATLAB-only APIs and class/method names
    # are distinct even where their spellings also occur in option strings.
    policies.update(dict.fromkeys("OCTAVE_VERSION __octave_config_info__ pkg".split(),"octave-runtime"))
    policies["version"] = "runtime-probe"
    project = {Path(k).stem for k in sources if k.endswith(".m")}
    for name in project:
        if name.startswith(("hnf_rob","hnf_arithmetic","hnf_ica_")) and name!="hnf_robustfit":
            policies[name] = "robust helper"

    rows = defaultdict(list)
    names = {n for n in policies if NAME.fullmatch(n)}
    with gzip.open(census / "operations.csv.gz","rt",encoding="utf-8",newline="") as f:
        for r in csv.DictReader(f):
            if r["source"] not in sources:
                continue
            if r["construct"] in CALLS or r["construct"]=="index":
                rows[r["source"]].append(r)
                n = r["operation"]
                if r["construct"] in {"call","call/index"} and NAME.fullmatch(n):
                    names.add(n)
                if n.startswith("hnf_") and n.endswith("_mex"):
                    policies[n] = "optional-NF-MEX"
    files = sorted(n for n in sources if n.endswith(".m"))
    versions, hits, packages, parsed = [], {}, {}, {}
    for binary in args.octave or ["octave-cli"]:
        exe = shutil.which(binary)
        if not exe: raise ValueError(f"Could not locate {binary}")
        version, results, loaded, checks = probe(exe,names,[root/n for n in files])
        if version in versions or len(checks)!=len(files):
            raise ValueError(f"Duplicate version or incomplete parser result: {version}")
        versions.append(version)
        hits[version], packages[version], parsed[version] = results, loaded, dict(zip(files,checks))

    out.mkdir(exist_ok=True,parents=True)
    sites = set()
    for name, text in sources.items():
        records = rows[name]
        funcs = {int(r["line"]):r["function"] for r in records}
        coords = {(int(r["line"]),int(r["column"]),r["operation"]) for r in records if r["construct"] in CALLS}
        def add(line,col,n,form,group,scope=""):
            if form=="bare identifier" and (line,col,n) in coords:
                return
            sites.add((name,line,col,scope or funcs.get(line,""),n,form,group))
        worker = inspect_tokens(name,text,policies,add)
        for r in records:
            n = r["operation"]
            form = r["construct"]
            line,col = int(r["line"]),int(r["column"])
            groups = set()
            if form in CALLS:
                key = policies.get(n)
                if key:
                    if n != "which" or "-all" in r["source_line"]:
                        groups.add(key)
                elif n.startswith("javaObject(") or n.startswith("java."):
                    groups.add("JVM")
                if "!matlab/" in name and (n=="uipanel" or n=="runStartupFcn"):
                    groups.add("App-Designer")
                if (line,col) in worker:
                    groups.add("worker body")
                if form=="handle":
                    groups.add("callback")
                if not groups and form in {"call","call/index"} and n in names and n not in project:
                    results = [hits[v][n] for v in versions]
                    if all(b=="absent" for _,b in results):
                        if n in {"res.p_vals", "value.tstat"} and name.startswith("tests/benchmarks/"):
                            groups.add("receiver/index")
                        else:
                            groups.add("unresolved")
                    elif any(a!=b for a,b in results):
                        groups.add("package-resolved")
            elif form=="index" and "!matlab/" in name and n=="runStartupFcn":
                groups.add("App-Designer")
            elif form=="index" and n in {"callback","progress_cb","fn","target","reducer","fitter","func","pick","fcn"}:
                groups.add("dynamic")
                form="bound callable/index"
            for group in groups:
                add(line,col,n,form,group,r["function"])
    unknown = {s[-1] for s in sites} - REASONS.keys()
    if unknown: raise ValueError(f"Missing dispositions: {unknown}")
    ordered = sorted(sites)
    write_tsv(out / "current-sites.tsv",["source","line","column","function_at_site","API_or_form","occurrence","disposition_key"],ordered)
    counts = Counter(s[0] for s in sites)
    write_tsv(out / "current-files.tsv",["source","sites", *[f"parse_{v}" for v in versions]],
              ([n,counts[n],*[parsed[v].get(n,"MATLAB App Designer archive") for v in versions]] for n in sorted(sources)))
    write_tsv(out / "current-symbols.tsv",["name",*[f"{v}_{stage}" for v in versions for stage in ("core","packages")]],
              ([n,*[s for v in versions for s in hits[v][n]]] for n in sorted(names)))
    by_group = Counter(s[-1] for s in sites)
    summary = [
        "# Octave compatibility in the revised source", "",
        f"The current census covers {len(files)} M-files and {len(sources)-len(files)} App Designer archive. "
        f"The shared arithmetic source-tree SHA-256 is `{digest}`.", "",
        f"[Current sites](current-sites.tsv) contains {len(sites):,} labeled occurrences across {len(counts)} files. "
        "[File coverage](current-files.tsv) includes every M-file, including those with zero occurrences. "
        "[Symbol resolution](current-symbols.tsv) records bare lookup before and after package loading. "
        "Each row gives the interpreter result for the installations below.", "",
        "| GNU Octave | M-files parsed | Package versions used for symbol lookup |", "|---|---:|---|",
    ]
    for v in versions:
        summary.append(f"| {v} | {sum(x=='parsed' for x in parsed[v].values())}/{len(files)} | {', '.join(packages[v])} |")
    summary.extend(["", "GNU Octave's internal `__parse_file__` parsed each M-file without executing it. The App Designer class is extracted from "
        "`matlab/document.xml` and parsed by MISS_HIT. Octave cannot instantiate its MATLAB UI classes. The ordinary M-file viewer provides the Octave entry point. "
        "The site coordinates are one-based, with App Designer line numbers in the decoded executable class.", "",
        "## Reading the evidence", "",
        "The scanner uses the arithmetic operation census, executable MATLAB tokens, and the original audit's list of known interfaces and external providers. "
        "It records calls, callable references, selected keywords, OS/runtime guards, package probes, callback registration, numeric option literals and class annotations. "
        "It also records calls lexically inside each `parfor` body. One expression can have several roles. The symbol matrix covers simple or qualified candidate function names, "
        "including names that resolve normally. A blank function field means the syntax-tree ledger supplies no call/function context on that line.", "",
        "The `core` columns report an isolated Octave session started with `-qf`; the `packages` columns report the same session after loading the packages above. "
        "`runtime` means the name resolved outside a package directory, and `absent` means bare lookup found no entry point. "
        "Private functions, methods selected by argument class, the repository's functions and external plugins may still resolve in their calling context. "
        "A resolved name says nothing about signature, type, graphics toolkit, numerical equivalence or whether that branch runs. "
        "Variable indexing and function-handle invocation share syntax. Dynamically generated names and user-supplied callbacks can only be resolved at runtime. "
        "String literals referencing a capability record the name even when they merely configure or test it.", "",
        "The [feature appendices](README.md), [current execution results](../arithmetic/verification.md) and "
        "[original audit](compatibility-sites.tsv) document the substitutes, scientific checks and remaining dependencies. "
        "Native source, R code and embedded operations within external packages are outside this M-file/App Designer index. "
        "Bundled native and R files are part of the [arithmetic census](../arithmetic/README.md).", "",
        "| Disposition | Labeled occurrences | Interpretation |", "|---|---:|---|"])
    summary.extend(f"| {group} | {count} | {REASONS[group]} |" for group,count in sorted(by_group.items()))
    summary.extend(["","### Reproduction","","From the checkout, use the parser versions specified in [the arithmetic audit](../arithmetic/README.md). "
        "Generate the arithmetic census first, then pass each installed Octave executable to the compatibility scanner. "
        "The scanner checks the complete source roster and each source digest before accepting any operation coordinates.","","\x60\x60\x60sh",
        "python tools/audit_arithmetic.py","python tools/audit_octave.py --octave /path/to/octave-9 --octave /path/to/octave-11","\x60\x60\x60",""])
    (out / "current.md").write_text("\n".join(summary), encoding="utf-8")
    print("\n".join(summary[2:8+len(versions)]))
    if any(x!="parsed" for v in versions for x in parsed[v].values()):
        raise SystemExit("See parser failures in current-files.tsv")


if __name__ == "__main__":
    main()
