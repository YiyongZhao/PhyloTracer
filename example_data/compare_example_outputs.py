#!/usr/bin/env python3
"""Compare the text outputs of an example run with reference outputs.

Usage
-----
Compare a run of ``run_all_examples.sh`` with the outputs bundled in
``example_data/``::

    python example_data/compare_example_outputs.py RUN_DIR

Compare two runs with each other (same relative paths)::

    python example_data/compare_example_outputs.py RUN_DIR --other-run RUN_DIR_2

Only text outputs are compared (``.nwk .txt .tsv .csv``), byte for byte.
Figures (PDF/PNG), logs, ``run_info.json`` (it holds times and paths) and
``skipped_trees.tsv`` are ignored. A file that differs only in the last digits
of floating-point numbers (relative difference up to 1e-9; this happens between
versions of numerical libraries) is reported and accepted. The exit code is 0
when no file differs otherwise and no expected file is missing, 1 if not.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import math
import os
import sys

TEXT_EXTENSIONS = (".nwk", ".txt", ".tsv", ".csv")
IGNORED_NAMES = {"stdout.log", "stderr.log", "run_info.json", "skipped_trees.tsv"}
IGNORED_SUFFIXES = (".run_info.json", ".skipped_trees.tsv")
IGNORED_DIRS = {"mplcache"}

FLOAT_RELATIVE_TOLERANCE = 1e-9

# run tag -> reference directory (relative to example_data/). A tag may map
# single files instead of a directory: {"file in run": "file in example_data"}.
REFERENCE_MAP = {
    "m01": "01_Phylo_Rooter/rooted_trees",
    "m02_mode1": {"tree_comparator_mode1.tsv": "02_Tree_Comparator/tree_comparator_mode1.tsv"},
    "m02_mode2": {"tree_comparator_mode2.tsv": "02_Tree_Comparator/tree_comparator_mode2.tsv"},
    "m03": "03_PhyloTree_CollapseExpand/collapse_expand_tree",
    "m04": "04_PhyloSupport_Scaler/support_scaler_tree",
    "m05": "05_BranchLength_NumericConverter/converter_tree",
    "m06": "06_OrthoFilter_LB/orthofilter_lb",
    "m07": "07_OrthoFilter_Mono/orthofilter_mono",
    "m08": "08_TreeTopology_Summarizer/tree_topology_summarizer",
    "m10_relaxed": "10_GD_Detector/gd_detector",
    "m10_strict": "10_GD_Detector/gd_detector",
    "m12_parsimony": "12_GD_Loss_Tracker/gd_loss_tracker/parsimony",
    "m12_accumulate": "12_GD_Loss_Tracker/gd_loss_tracker/accumulate",
    "m14": "14_Ortho_Retriever/ortho_retriever_no_synteny",
    "m15": "15_Hybrid_Tracer/hybrid_tracer",
    "m15_integrated": "15_Hybrid_Tracer/integrated",
    "m17": "17_Haplofinder/haplofinder",
    "m18": "18_Hybrid_Event/hybrid_event",
}


def _is_text_output(name: str) -> bool:
    if name in IGNORED_NAMES or name.endswith(IGNORED_SUFFIXES):
        return False
    return name.lower().endswith(TEXT_EXTENSIONS)


def list_text_files(root: str) -> list[str]:
    """Relative paths of the text outputs under ``root``, sorted."""
    found = []
    for base, dirs, files in os.walk(root):
        dirs[:] = sorted(d for d in dirs if d not in IGNORED_DIRS)
        for name in files:
            if _is_text_output(name):
                found.append(os.path.relpath(os.path.join(base, name), root))
    return sorted(found)


def _read(path: str) -> bytes:
    reader = gzip.open if path.endswith(".gz") else open
    with reader(path, "rb") as handle:
        return handle.read()


def _split_fields(line: bytes) -> list:
    # Empty cells encode missing orthologs. Never collapse adjacent delimiters.
    for delimiter in (b"\t", b","):
        if delimiter in line:
            return line.split(delimiter)
    return line.split(b" ")


def _same_up_to_float_noise(a: bytes, b: bytes) -> bool:
    """True if the two texts differ only in the last digits of floating-point numbers."""
    lines_a, lines_b = a.splitlines(), b.splitlines()
    if len(lines_a) != len(lines_b):
        return False
    for line_a, line_b in zip(lines_a, lines_b):
        if line_a == line_b:
            continue
        fields_a, fields_b = _split_fields(line_a), _split_fields(line_b)
        if len(fields_a) != len(fields_b):
            return False
        for field_a, field_b in zip(fields_a, fields_b):
            if field_a == field_b:
                continue
            if not any(c in field_a.lower() or c in field_b.lower() for c in (b".", b"e")):
                return False  # Integer counts and IDs must match exactly.
            try:
                x, y = float(field_a), float(field_b)
            except ValueError:
                return False
            if not math.isclose(x, y, rel_tol=FLOAT_RELATIVE_TOLERANCE, abs_tol=0.0):
                return False
    return True


def compare_files(path_a: str, path_b: str) -> str:
    """Return ``same``, ``float`` (last digits of floats), ``order`` (same lines, other order) or ``content``."""
    a, b = _read(path_a), _read(path_b)
    if a == b:
        return "same"
    if any(os.path.basename(path).removesuffix(".gz") == "hyde_gene_matrices_unified.csv"
           for path in (path_a, path_b)):
        return "content"  # Even numeric gene identifiers are literal.
    if _same_up_to_float_noise(a, b):
        return "float"
    if sorted(a.splitlines()) == sorted(b.splitlines()):
        return "order"
    return "content"


def compare_pairs(pairs, label, report):
    """Compare ``(name, run_path, ref_path)`` triples and add to ``report``."""
    counts = {"same": 0, "float": 0, "order": 0, "content": 0}
    for name, run_path, ref_path in pairs:
        status = compare_files(run_path, ref_path)
        counts[status] += 1
        if status == "float":
            report["notes"].append(f"NOTE [{label}] {name}: differs only in the last digits of floating-point numbers")
        elif status != "same":
            report["different"].append((label, name, status))
    report["lines"].append(
        f"[{label}] compared={sum(counts.values())} identical={counts['same']} "
        f"float-last-digits={counts['float']} row-order-only={counts['order']} content={counts['content']}"
    )


def validate_fits(folder, report):
    name = "hybrid_event_fits.tsv"
    try:
        with open(os.path.join(folder, name)) as stream:
            fits = list(csv.DictReader(stream, delimiter="\t"))
        with open(os.path.join(folder, "hybrid_event_hypotheses.tsv")) as stream:
            models = [row["hypothesis"] for row in csv.DictReader(stream, delimiter="\t")]
        if not models or [row["hypothesis"] for row in fits] != models or not all(
                1 <= int(row["converged"]) <= 6 and int(row["failed"]) + int(row["converged"]) == 6
                and int(row["total_iterations"]) > 0 and 0 <= int(row["tied_resamples"]) <= 500
                for row in fits):
            raise ValueError("invalid fit diagnostics")
    except (OSError, ValueError, KeyError, TypeError) as exc:
        report["different"].append(("m18", name, str(exc)))


def compare_with_reference(run_dir: str, example_dir: str) -> dict:
    report = {"lines": [], "different": [], "missing": [], "notes": []}
    used_reference = {}
    for tag, target in REFERENCE_MAP.items():
        tag_dir = os.path.join(run_dir, tag)
        if not os.path.isdir(tag_dir):
            report["missing"].append((tag, "<run directory>", "not produced by the run"))
            continue
        pairs = []
        if isinstance(target, dict):
            for run_name, ref_rel in target.items():
                run_path = os.path.join(tag_dir, run_name)
                ref_path = os.path.join(example_dir, ref_rel)
                if not os.path.isfile(run_path):
                    report["missing"].append((tag, run_name, "not produced by the run"))
                elif not os.path.isfile(ref_path):
                    report["missing"].append((tag, ref_rel, "no reference file"))
                else:
                    pairs.append((run_name, run_path, ref_path))
        else:
            ref_dir = os.path.join(example_dir, target)
            ref_files = set(list_text_files(ref_dir)) if os.path.isdir(ref_dir) else set()
            matrix = "hyde_gene_matrices_unified.csv"
            if tag == "m15":
                ref_files.add(matrix)
            if tag == "m15_integrated":
                ref_files.add("hybrid_summary.txt")
                for plot in ("hybrid_gamma", "group_consistency"):
                    for ext in ("pdf", "svg"):
                        path = os.path.join(tag_dir, "figures", f"{plot}.{ext}")
                        if not os.path.isfile(path) or os.path.getsize(path) < 500:
                            report["missing"].append((tag, os.path.basename(path), "empty or missing plot"))
            if tag == "m18":
                # Iteration counts can differ between SciPy builds. Check every model.
                validate_fits(tag_dir, report)
            used_reference.setdefault(target, [ref_files, set()])
            for rel in list_text_files(tag_dir):
                if tag == "m18" and rel == "hybrid_event_fits.tsv":
                    continue
                if rel in ref_files:
                    ref = rel + ".gz" if tag == "m15" and rel == matrix else rel
                    path = os.path.join(ref_dir, ref)
                    if not os.path.isfile(path):
                        report["missing"].append((tag, ref, "missing reference"))
                    else:
                        pairs.append((rel, os.path.join(tag_dir, rel), path))
                    used_reference[target][1].add(rel)
                else:
                    report["missing"].append((tag, rel, "no reference file"))
        compare_pairs(pairs, tag, report)
    for target, (ref_files, seen) in used_reference.items():
        for rel in sorted(ref_files - seen):
            report["missing"].append((target, rel, "reference file not produced by the run"))
    return report


def compare_two_runs(run_dir: str, other_dir: str) -> dict:
    report = {"lines": [], "different": [], "missing": [], "notes": []}
    tags = sorted(
        d for d in set(os.listdir(run_dir)) | set(os.listdir(other_dir))
        if d not in IGNORED_DIRS
        and (os.path.isdir(os.path.join(run_dir, d)) or os.path.isdir(os.path.join(other_dir, d)))
    )
    for tag in tags:
        a_dir, b_dir = os.path.join(run_dir, tag), os.path.join(other_dir, tag)
        a_files = set(list_text_files(a_dir)) if os.path.isdir(a_dir) else set()
        b_files = set(list_text_files(b_dir)) if os.path.isdir(b_dir) else set()
        for rel in sorted(a_files - b_files):
            report["missing"].append((tag, rel, "only in the first run"))
        for rel in sorted(b_files - a_files):
            report["missing"].append((tag, rel, "only in the second run"))
        pairs = [(rel, os.path.join(a_dir, rel), os.path.join(b_dir, rel)) for rel in sorted(a_files & b_files)]
        compare_pairs(pairs, tag, report)
    return report


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("run_dir", help="output directory of run_all_examples.sh")
    parser.add_argument("--other-run", default=None, help="compare with a second run instead of the bundled outputs")
    parser.add_argument(
        "--example-dir",
        default=os.path.dirname(os.path.abspath(__file__)),
        help="example_data directory holding the reference outputs (default: this script's directory)",
    )
    parser.add_argument("--max-list", type=int, default=40, help="maximum number of differing files to list")
    args = parser.parse_args(argv)

    if not os.path.isdir(args.run_dir):
        print(f"ERROR: run directory not found: {args.run_dir}", file=sys.stderr)
        return 2
    if args.other_run:
        if not os.path.isdir(args.other_run):
            print(f"ERROR: run directory not found: {args.other_run}", file=sys.stderr)
            return 2
        report = compare_two_runs(args.run_dir, args.other_run)
    else:
        report = compare_with_reference(args.run_dir, args.example_dir)

    for line in report["lines"]:
        print(line)
    for line in report["notes"]:
        print(line)
    for label, name, status in report["different"][: args.max_list]:
        what = "same rows in another order" if status == "order" else "content differs"
        print(f"DIFFERENT [{label}] {name}: {what}")
    if len(report["different"]) > args.max_list:
        print(f"... and {len(report['different']) - args.max_list} more differing files")
    for label, name, why in report["missing"][: args.max_list]:
        print(f"MISSING [{label}] {name}: {why}")
    if len(report["missing"]) > args.max_list:
        print(f"... and {len(report['missing']) - args.max_list} more missing files")
    ok = not report["different"] and not report["missing"]
    print(
        f"SUMMARY: {'OK' if ok else 'FAILED'} "
        f"(different files: {len(report['different'])}, missing files: {len(report['missing'])})"
    )
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
