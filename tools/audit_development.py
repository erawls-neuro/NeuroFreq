"""Inventory MATLAB declarations, documentation and resource boundaries in an NF release.

Run from any directory using "python3 tools/audit_development.py". Only Python's
standard library is needed for this maintainer report. NF itself does not invoke it.
"""
from pathlib import Path
import csv
import re
from collections import Counter, defaultdict
from xml.etree import ElementTree
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "deployment"
EXCLUDE = {"dependencies", "addons", "sandbox", ".git", "docs"}
GATE = re.compile(r"\b(?:nf_compute|hnf_arithmetic_compute)\s*\(\s*'([^']+)'")
CALL = re.compile(r"\b(permute|ipermute|mtimes|pagemtimes|fft|ifft|fft2|ifft2|fftn|ifftn|conv|conv2|hilbert|filter|filtfilt|svd|chol|pinv|eig|qr|linsolve|hnf_rank_spectrum|gpuArray|gather|which)\s*\(")
DECL = re.compile(r"^\s*function\b\s*(.*)")
NAME = re.compile(r"([A-Za-z]\w*(?:\.\w+)?)")


def declarations(lines):
    """Join wrapped signatures. Count local, nested, class and App Designer methods."""
    records = []
    for first, line in enumerate(lines):
        match = DECL.match(line)
        if not match:
            continue
        signature = match[1]
        last = first
        while re.search(r"\.\.\.\s*(?:%.*)?$", signature) and last + 1 < len(lines):
            last += 1
            signature = re.sub(r"\.\.\.\s*(?:%.*)?$", " ", signature) + lines[last].strip()
        # Exclude a compact function's first statement when parsing its name.
        prefix = re.split(r"[;(%]", signature, maxsplit=1)[0].strip()
        name = NAME.match(prefix.split("=")[-1].strip())
        if not name:
            raise ValueError(f"Unrecognized function declaration at line {first + 1}: {signature}")
        records.append((first, last, name.group(1)))
    return records


def summary(matches):
    return " ".join(f"{key}={count}" for key, count in sorted(Counter(matches).items()))


def inventory(path):
    if path.suffix == ".mlapp":
        with ZipFile(path) as archive:
            text = "".join(ElementTree.fromstring(archive.read("matlab/document.xml")).itertext()).strip()
    else:
        text = path.read_text(encoding="utf-8-sig")
    lines = text.splitlines()
    decls = declarations(lines)
    if not decls or (decls[0][0] > 0 and not re.search(r"^\s*classdef\b", text, re.M)
                     and any(line.strip() and not line.lstrip().startswith("%") for line in lines[:decls[0][0]])):
        decls.insert(0, (0, -1, "(script)"))
    for i, (start, end, name) in enumerate(decls):
        stop = decls[i + 1][0] if i + 1 < len(decls) else len(lines)
        j = end + 1
        while j < stop and not lines[j].strip():
            j += 1
        header = []
        while j < stop and lines[j].lstrip().startswith("%"):
            header.append(lines[j].lstrip("% ").strip())
            j += 1
        body = [line for line in lines[j:stop] if line.strip()]
        # This is a dispatch and review index, not an expression parser. A call
        # printed in a string can match. Infix products use the arithmetic audit.
        source = "\n".join(line for line in body if not line.lstrip().startswith("%"))
        yield [path.relative_to(ROOT).as_posix(), name, start + 1, sum(bool(x) for x in header),
               sum(line.lstrip().startswith("%") for line in body), summary(GATE.findall(source)),
               summary(CALL.findall(source))]



def duplicate_helpers(files):
    """Find identical, multi-line implementation bodies across scientific M-files."""
    bodies = defaultdict(list)
    areas = {"preprocessing", "statistics", "helpers", "phaseamplitudecoupling",
             "timefrequency", "fileconversion", "setutilities", "spectralparameterization"}
    for path in files:
        if path.relative_to(ROOT).parts[0] not in areas or path.suffix != ".m":
            continue
        lines = path.read_text(encoding="utf-8-sig").splitlines()
        records = declarations(lines)
        for i, (_, last, name) in enumerate(records):
            stop = records[i + 1][0] if i + 1 < len(records) else len(lines)
            # Preserve literals, variable names and within-line whitespace.
            # Only outer whitespace, full-line comments and blanks are dropped.
            body = tuple(line.strip() for line in lines[last + 1:stop]
                         if line.strip() and not line.lstrip().startswith("%"))
            if len(body) >= 4:
                bodies[body].append(f"{path.relative_to(ROOT)}::{name}")
    return [names for names in bodies.values() if len(names) > 1]

def main():
    files = [path for path in sorted(ROOT.rglob("*")) if path.suffix in {".m", ".mlapp"}
             and not EXCLUDE.intersection(path.relative_to(ROOT).parts)]
    rows = [row for path in files for row in inventory(path)]
    OUT.mkdir(parents=True, exist_ok=True)
    with (OUT / "function-audit.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["file", "function", "line", "header_text_lines", "body_comment_lines",
                         "explicit_nf_compute_calls", "selected_direct_call_hints"])
        writer.writerows(rows)
    print(f"{len(rows)} declarations or scripts in {len(set(r[0] for r in rows))} source files")
    print(f"{sum(r[3] == 0 for r in rows)} without an immediately following header")

    duplicates = duplicate_helpers(files)
    print(f"{len(duplicates)} matching scientific implementation bodies of four or more lines")
    for names in duplicates:
        print("  " + ", ".join(names))


if __name__ == "__main__":
    main()
