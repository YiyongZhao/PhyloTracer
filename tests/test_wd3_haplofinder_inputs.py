"""G3 for HaploFinder's genome inputs (watchdog round 3, 5_revision/63_watchdog_r3).

Base: the first 40 families of example_data/17_Haplofinder (ard = species A, arh = species B).
Each malformed GFF / lens / option input must give an error (exit != 0, no traceback), a
warning, or the same text outputs and figures (pixels, see test_wd2_figures_and_more_inputs)
as the clean run. A failing combination is xfail(strict=True, reason="WD3-<id>").
"""

import os
import shutil

import pytest

from _wd1_helpers import build_case, run_cli, text_outputs
from test_wd2_figures_and_more_inputs import needs_pdftoppm, rendered

ARGS = ["HaploFinder", "--input_GF_list", "{gf}", "--input_imap", "{f:gene2sps.imap}", "--input_sps_tree",
        "{f:sptree.nwk}", "--species_a", "ard", "--species_b", "arh", "--species_a_gff", "{f:ard.gff}",
        "--species_b_gff", "{f:arh.gff}", "--species_a_lens", "{f:ard.lens}", "--species_b_lens", "{f:arh.lens}",
        "--gd_support", "50", "--pair_support", "50"]
CASE = dict(dir="17_Haplofinder", gf="gf.txt", n=40, args=ARGS, imaps=(), sptree=None, threads=False, seq=None)


def _lines(d, name):
    return open(os.path.join(d, name), encoding="utf-8").read().splitlines()


def _write(d, name, lines, end="\n"):
    with open(os.path.join(d, name), "w", encoding="utf-8", newline="") as h:
        h.write(end.join(lines) + end)


def _map_rows(d, name, fn):
    _write(d, name, [fn(i, line.split("\t")) for i, line in enumerate(_lines(d, name))])


def _set(cells, i, value):
    cells = list(cells)
    cells[i] = value
    return "\t".join(cells)


def _bom(d, name):
    data = open(os.path.join(d, name), "rb").read()
    open(os.path.join(d, name), "wb").write(b"\xef\xbb\xbf" + data)


def _args_replace(old, new):
    return lambda args: [new if a == old else a for a in args]


CASES = {
    # file-level variations that must give the same result
    "gff_crlf": (lambda d: _write(d, "ard.gff", _lines(d, "ard.gff"), "\r\n"), None),
    "gff_bom": (lambda d: _bom(d, "ard.gff"), None),
    "gff_trailing_ws": (lambda d: _write(d, "ard.gff", [l + "  " for l in _lines(d, "ard.gff")]), None),
    "lens_crlf": (lambda d: _write(d, "arh.lens", _lines(d, "arh.lens"), "\r\n"), None),
    "lens_bom": (lambda d: _bom(d, "arh.lens"), None),
    # malformed content
    "gff_empty": (lambda d: _write(d, "ard.gff", [], ""), None),
    "gff_missing_columns": (lambda d: _map_rows(d, "ard.gff", lambda i, c: "\t".join(c[:3])), None),
    "gff_non_numeric_start": (lambda d: _map_rows(d, "ard.gff", lambda i, c: _set(c, 2, "abc") if i % 50 == 0
                                                  else "\t".join(c)), None),
    "gff_end_before_start": (lambda d: _map_rows(d, "ard.gff", lambda i, c: _set(c, 3, "1") if i % 50 == 0
                                                 else "\t".join(c)), None),
    "gff_duplicate_gene": (lambda d: _write(d, "ard.gff", _lines(d, "ard.gff") + [
        _set(_lines(d, "ard.gff")[900].split("\t"), 0, "chr02")]), None),
    "gff_genes_missing": (lambda d: _write(d, "ard.gff", [l for i, l in enumerate(_lines(d, "ard.gff")) if i % 3]),
                          None),
    "gff_chr_not_in_lens": (lambda d: _map_rows(d, "ard.gff", lambda i, c: _set(c, 0, "chr99") if c[0] == "chr01"
                                                else "\t".join(c)), None),
    "lens_empty": (lambda d: _write(d, "arh.lens", [], ""), None),
    "lens_missing_column": (lambda d: _map_rows(d, "arh.lens", lambda i, c: c[0]), None),
    "lens_non_numeric": (lambda d: _map_rows(d, "arh.lens", lambda i, c: _set(c, 1, "abc") if i == 0
                                             else "\t".join(c)), None),
    "lens_chr_missing": (lambda d: _write(d, "arh.lens", _lines(d, "arh.lens")[1:]), None),
    "lens_duplicate_chr": (lambda d: _write(d, "arh.lens", _lines(d, "arh.lens") + [
        _set(_lines(d, "arh.lens")[0].split("\t"), 1, "5")]), None),
    "lens_too_short": (lambda d: _map_rows(d, "arh.lens", lambda i, c: _set(c, 1, "10") if i == 0
                                           else "\t".join(c)), None),
    # options
    "species_a_not_in_imap": (None, _args_replace("ard", "ARD")),
    "species_a_equals_b": (None, _args_replace("arh", "ard")),
    "gff_of_other_species": (None, lambda a: [("arh.gff" if x == "ard.gff" else x) for x in a[:a.index("--species_b_gff")]]
                             + a[a.index("--species_b_gff"):]),
    "micro_region_malformed": (None, lambda a: a + ["--micro_region", "chr01:5-"]),
    "micro_region_outside": (None, lambda a: a + ["--micro_region", "chr99:1-1000"]),
    "visual_chr_unknown": (lambda d: _write(d, "vis.txt", ["chr77"]), lambda a: a + ["--visual_chr_a", "vis.txt"]),
}
SAME_EXPECTED = {"gff_crlf", "gff_bom", "gff_trailing_ws", "lens_crlf", "lens_bom"}
# docs/input_files.rst: "Only chromosomes listed in the lens file are drawn" (a lens may leave out scaffolds)
DOCUMENTED = {"gff_chr_not_in_lens", "lens_chr_missing"}
# FINDINGS.md of 5_revision/63_watchdog_r3
KNOWN = {
    "gff_genes_missing": "WD3-01: tree genes absent from the gene table are written with chromosome '.' and "
                         "not drawn, without a message (106 of 331 pairs)",
    "lens_too_short": "WD3-02: a gene order beyond its chromosome's lens length is drawn on the next "
                      "chromosomes, without a message",
    "gff_end_before_start": "WD3-03: an end before the start is accepted and copied to the output table",
}


def _warnings(text):
    """PhyloTracer warnings only (matplotlib's font warnings depend on how much text is drawn)."""
    return sum(1 for line in text.splitlines() if "WARNING" in line.upper() and "phylotracer" in line)


_CLEAN = {}


def _clean(root):
    if "d" not in _CLEAN:
        d = os.path.join(root, "clean")
        args = build_case(d, CASE)
        proc = run_cli(d, [*args, "--output_dir", "out"])
        assert proc.returncode == 0, proc.stderr[-1500:]
        _CLEAN.update(d=d, stderr=proc.stderr,
                      out={**text_outputs(os.path.join(d, "out")), **rendered(os.path.join(d, "out"))})
    return _CLEAN


@needs_pdftoppm
@pytest.mark.parametrize("case", [pytest.param(c, marks=[pytest.mark.xfail(strict=True, reason=KNOWN[c])]
                                                if c in KNOWN else []) for c in CASES])
def test_haplofinder_genome_inputs_are_not_silent(case, tmp_path_factory):
    clean = _clean(str(tmp_path_factory.getbasetemp()))
    work = str(tmp_path_factory.mktemp(case))
    shutil.rmtree(work)
    args = build_case(work, CASE)
    edit_files, edit_args = CASES[case]
    if edit_files:
        edit_files(work)
    if edit_args:
        args = edit_args(args)
    proc = run_cli(work, [*args, "--output_dir", "out"], timeout=600)
    if "Traceback (most recent call last)" in proc.stderr:
        outcome = "traceback"
    elif proc.returncode != 0:
        outcome = "error"
    elif _warnings(proc.stderr) > _warnings(clean["stderr"]):
        outcome = "warned"
    elif {**text_outputs(os.path.join(work, "out")), **rendered(os.path.join(work, "out"))} == clean["out"]:
        outcome = "same"
    else:
        outcome = "silent_change"
    allowed = ("same", "warned") if case in SAME_EXPECTED else ("error", "warned", "same")
    if case in DOCUMENTED:
        allowed += ("silent_change",)
    assert outcome in allowed, f"{case}: {outcome}, exit {proc.returncode}; {proc.stderr[-700:]}"
