"""G2 determinism harness (watchdog round 1, 5_revision/57_watchdog_r1).

Every command that reads gene trees is run on a small subset of its example
(<= 40 families) and again with one input perturbed:

* ``gf_order``           family list in reverse order
* ``imap_order``         lines of the gene-to-species map (and other two-column maps) shuffled
* ``child_order``        children of every gene-tree node written in reverse order
* ``sptree_child_order`` children of every species-tree node written in reverse order
* ``threads``            ``--threads 3`` instead of the default 1

Text outputs (not run_info.json, not PDFs) must be byte-identical. For the two child-order
variants, Newick lines (lines starting with ``(`` and ending with ``;``) are compared in a
canonical child order, because a tree written in another child order is the same tree;
every other line (tables, IDs, pairs, counts) must still be identical.

A failing combination is marked ``xfail(strict=True, reason="WD1-<id>")`` with the finding
of FINDINGS.md, so a fix turns it into an XPASS that fails the suite until the mark is removed.
"""

import functools

import pytest

from _wd1_helpers import build_case, diff_outputs, first_difference, normalise_content, run_cli, text_outputs

GF = ["--input_GF_list", "{gf}"]
IMAP = ["--input_imap", "{f:gene2sps.imap}"]
SP = ["--input_sps_tree", "{f:sptree.nwk}"]


def _case(dir_, gf, n, args, imaps=("gene2sps.imap",), sptree="sptree.nwk", threads=False, seq=None):
    return dict(dir=dir_, gf=gf, n=n, args=args, imaps=tuple(imaps), sptree=sptree, threads=threads, seq=seq)


CASES = {
    "Phylo_Rooter": _case("01_Phylo_Rooter", "GF_ID2path.imap", 12, ["Phylo_Rooter", *GF, *IMAP, *SP], threads=True),
    "Tree_Comparator_m1": _case("02_Tree_Comparator", "GF_ID2path.imap", 12,
                                ["Tree_Comparator", "--mode", "1", *GF, *IMAP], sptree=None, threads=True),
    "Tree_Comparator_m2": _case("02_Tree_Comparator", "GF_ID2path.imap", 12,
                                ["Tree_Comparator", "--mode", "2", *GF, *IMAP, *SP], threads=True),
    "Tree_Comparator_mulrf": _case("02_Tree_Comparator", "GF_ID2path.imap", 12,
                                   ["Tree_Comparator", "--mode", "1", "--metric", "mulrf", *GF, *IMAP],
                                   sptree=None, threads=True),
    "PhyloTree_CollapseExpand": _case("03_PhyloTree_CollapseExpand", "GF_ID2path.imap", 12,
                                      ["PhyloTree_CollapseExpand", *GF, "--support_value", "50"],
                                      imaps=(), sptree=None, threads=True),
    "PhyloSupport_Scaler": _case("04_PhyloSupport_Scaler", "GF_ID2path.imap", 12,
                                 ["PhyloSupport_Scaler", *GF, "--scale_to", "100"], imaps=(), sptree=None,
                                 threads=True),
    "BranchLength_NumericConverter": _case("05_BranchLength_NumericConverter", "GF_ID2path.imap", 12,
                                           ["BranchLength_NumericConverter", *GF], imaps=(), sptree=None,
                                           threads=True),
    "OrthoFilter_LB": _case("06_OrthoFilter_LB", "GF_ID2path.imap", 12, ["OrthoFilter_LB", *GF, *IMAP],
                            sptree=None, threads=True),
    "OrthoFilter_Mono": _case("07_OrthoFilter_Mono", "GF_ID2path.imap", 12,
                              ["OrthoFilter_Mono", *GF, "--input_taxa", "{f:Clade.imap}", *IMAP, *SP],
                              imaps=("gene2sps.imap", "Clade.imap"), threads=True),
    "TreeTopology_Summarizer": _case("08_TreeTopology_Summarizer", "GF_ID2path.imap", 40,
                                     ["TreeTopology_Summarizer", *GF, *IMAP], sptree=None),
    "GD_Detector_relaxed": _case("10_GD_Detector", "GF_ID2path.imap", 12,
                                 ["GD_Detector", *GF, *IMAP, *SP, "--subclade_support", "50"], threads=True),
    "GD_Detector_strict": _case("10_GD_Detector", "GF_ID2path.imap", 12,
                                ["GD_Detector", *GF, *IMAP, *SP, "--gdtype_mode", "strict"], threads=True),
    "GD_Detector_ils": _case("10_GD_Detector", "GF_ID2path.imap", 12,
                             ["GD_Detector", *GF, *IMAP, *SP, "--ils_check"], threads=True),
    "GD_Loss_Tracker_parsimony": _case("12_GD_Loss_Tracker", "GF_ID2path.imap", 12,
                                       ["GD_Loss_Tracker", *GF, *SP, *IMAP], threads=True),
    "GD_Loss_Tracker_accumulate": _case("12_GD_Loss_Tracker", "GF_ID2path.imap", 12,
                                        ["GD_Loss_Tracker", *GF, *SP, *IMAP, "--node_count_mode", "accumulate"],
                                        threads=True),
    "Ortho_Retriever": _case("14_Ortho_Retriever", "GF_ID2path.imap", 12,
                             ["Ortho_Retriever", *GF, *IMAP, "--input_gene_length", "{f:gene2length.imap}"],
                             imaps=("gene2sps.imap", "gene2length.imap"), sptree=None),
    "Hybrid_Tracer": _case("15_Hybrid_Tracer", "gf.txt", 5,
                           ["Hybrid_Tracer", *GF, "--input_Seq_GF_list", "{seq}", *SP, *IMAP], seq="gf_aln.txt"),
    "HaploFinder": _case("17_Haplofinder", "gf.txt", 40,
                         ["HaploFinder", *GF, *IMAP, *SP, "--species_a", "ard", "--species_b", "arh",
                          "--species_a_gff", "{f:ard.gff}", "--species_b_gff", "{f:arh.gff}",
                          "--species_a_lens", "{f:ard.lens}", "--species_b_lens", "{f:arh.lens}"],
                         imaps=("gene2sps.imap", "ard.gff", "arh.gff")),
}

VARIANTS = ("gf_order", "imap_order", "child_order", "sptree_child_order", "threads")

# Known byte-level failures (FINDINGS.md of 5_revision/57_watchdog_r1)
_GF_ORDER = ("Phylo_Rooter", "Tree_Comparator_m1", "Tree_Comparator_mulrf", "TreeTopology_Summarizer",
             "GD_Detector_relaxed", "GD_Detector_strict", "GD_Detector_ils", "GD_Loss_Tracker_parsimony",
             "GD_Loss_Tracker_accumulate", "Ortho_Retriever", "Hybrid_Tracer")
_CHILD_ORDER = ("GD_Detector_relaxed", "GD_Detector_strict", "GD_Detector_ils", "GD_Loss_Tracker_parsimony",
                "GD_Loss_Tracker_accumulate", "Ortho_Retriever", "Hybrid_Tracer", "OrthoFilter_LB")
_SPTREE_ORDER = ("GD_Detector_relaxed", "GD_Detector_strict", "GD_Detector_ils", "GD_Loss_Tracker_parsimony",
                 "GD_Loss_Tracker_accumulate", "Hybrid_Tracer")
KNOWN = {**{(c, "gf_order"): "WD1-01" for c in _GF_ORDER},
         **{(c, "child_order"): "WD1-02" for c in _CHILD_ORDER},
         **{(c, "sptree_child_order"): "WD1-03" for c in _SPTREE_ORDER}}
# WD1-05 (GD_Loss_Tracker imap order) and WD1-04 (Hybrid_Tracer P1/P2 orientation) fixed in 58
# content-level failures (after removing order, running IDs and labels)
KNOWN_CONTENT = {("Hybrid_Tracer", "child_order"): "WD1-02"}


def biological_content(folder):
    """Compare losses by species membership, retaining the identity of the missing side."""
    import json
    from pathlib import Path
    directory = Path(folder) / "out"
    outputs = text_outputs(str(directory))
    if (directory/"gd_lineages.json").exists():
        mappings = json.loads((directory/"gd_lineages.json").read_text())
        for filename, text in list(outputs.items()):
            if not filename.startswith("gd_result_"):
                continue
            header, *data = text.splitlines()
            fields = header.split("\t")
            columns = [i for i, col in enumerate(fields) if col in ("gd_type", "gd_type_ils_checked")]
            converted = []
            for line in data:
                row = line.split("\t")
                for col in columns:
                    if row[col] in ("AXBB", "AABX"):
                        sides = mappings[row[fields.index("level")]]
                        row[col] = "single:" + "|".join(sides["A" if row[col] == "AXBB" else "B"])
                converted.append("\t".join(row))
            outputs[filename] = "\n".join([header] + converted)
    return normalise_content(outputs)


def _params():
    for case, spec in CASES.items():
        for variant in VARIANTS:
            if variant == "threads" and not spec["threads"]:
                continue
            if variant == "imap_order" and not spec["imaps"]:
                continue
            if variant == "sptree_child_order" and not spec["sptree"]:
                continue
            marks = []
            if (case, variant) in KNOWN:
                marks.append(pytest.mark.xfail(strict=True, reason=KNOWN[(case, variant)]))
            yield pytest.param(case, variant, id=f"{case}-{variant}", marks=marks)


@functools.lru_cache(maxsize=None)
def _base(case, root):
    import os
    work = os.path.join(root, f"{case}-base")
    args = build_case(work, CASES[case])
    proc = run_cli(work, [*args, "--output_dir", "out"])
    return work, proc.returncode, proc.stderr[-2000:]


@pytest.mark.parametrize("case, variant", list(_params()))
def test_outputs_do_not_depend_on_input_order(case, variant, tmp_path_factory):
    root = str(tmp_path_factory.getbasetemp())
    base_dir, code, err = _base(case, root)
    assert code == 0, f"{case} base run failed: {err}"
    work = tmp_path_factory.mktemp(f"{case}-{variant}")
    args = build_case(str(work), CASES[case], variant)
    proc = run_cli(work, [*args, "--output_dir", "out"])
    assert proc.returncode == 0, proc.stderr[-2000:]
    canonical = variant in ("child_order", "sptree_child_order")
    a = text_outputs(f"{base_dir}/out", canonical_trees=canonical)
    b = text_outputs(f"{work}/out", canonical_trees=canonical)
    assert a, f"{case}: no text output"
    different = diff_outputs(a, b)
    detail = "; ".join(f"{n}: {first_difference(a.get(n, ''), b.get(n, ''))}" for n in different[:4])
    assert different == [], f"{case}/{variant}: {len(different)} file(s) differ: {detail}"


def _content_params():
    for case, spec in CASES.items():
        for variant in ("gf_order", "imap_order", "child_order", "sptree_child_order"):
            if (variant == "imap_order" and not spec["imaps"]) or (variant == "sptree_child_order" and not spec["sptree"]):
                continue
            if (case, variant) not in KNOWN:
                continue  # byte-identical already
            marks = []
            if (case, variant) in KNOWN_CONTENT:
                marks.append(pytest.mark.xfail(strict=True, reason=KNOWN_CONTENT[(case, variant)]))
            yield pytest.param(case, variant, id=f"{case}-{variant}", marks=marks)


@pytest.mark.parametrize("case, variant", list(_content_params()))
def test_content_does_not_depend_on_input_order(case, variant, tmp_path_factory):
    """Where bytes differ (KNOWN), the content must not: same rows up to order, running IDs,
    gene-tree node numbers N#, copy letters A/B, species-tree numbers S# (mapped to leaf sets)."""
    root = str(tmp_path_factory.getbasetemp())
    base_dir, code, err = _base(case, root)
    assert code == 0, err
    work = tmp_path_factory.mktemp(f"{case}-{variant}-content")
    args = build_case(str(work), CASES[case], variant)
    proc = run_cli(work, [*args, "--output_dir", "out"])
    assert proc.returncode == 0, proc.stderr[-2000:]
    a, b = biological_content(base_dir), biological_content(work)
    different = sorted(n for n in set(a) | set(b) if a.get(n) != b.get(n))
    detail = "; ".join(f"{n}: -{sorted(set(a.get(n, [])) - set(b.get(n, [])))[:1]} "
                       f"+{sorted(set(b.get(n, [])) - set(a.get(n, [])))[:1]}" for n in different[:3])
    assert different == [], f"{case}/{variant}: content differs: {detail[:1500]}"
