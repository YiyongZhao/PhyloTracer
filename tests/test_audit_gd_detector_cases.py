"""GD_Detector: hand-derived cases (single-agent audit 2026-12-11, item P2).

Convention (README, OUTCOME decisions; Tree2GD): A and B are the two child
lineages of the mapped species-tree node, A = first-written child. Raw slots
are ``copy1-A, copy2-A, copy1-B, copy2-B`` (copy = gene-tree child of the GD
node); ``normalize_model`` maps XABB -> AXBB and AAXB -> AABX. Expected labels
below are derived by hand from that rule, not from the code.
"""

import os
import subprocess
import sys

import pandas as pd
import pytest
from ete3 import PhyloTree

from phylotracer import annotate_gene_tree, num_sptree, num_tre_node
from phylotracer.GD_Detector import (
    classify_gd_relaxed,
    classify_gd_strict,
    get_model,
    get_model_strict,
    normalize_model,
)

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))

# lineage A = (A1,A2), lineage B = (B1,B2)
SP = "((A1,A2),(B1,B2));"


def _gd(gene_newick, sp_newick=SP):
    sp = PhyloTree(sp_newick)
    num_sptree(sp)
    gt = PhyloTree(gene_newick)
    num_tre_node(gt)
    annotate_gene_tree(gt, sp)
    return gt, sp


# child species sets -> (raw relaxed model, normalized label); gene IDs are unique
CASES = [
    # {A,B} | {A,B}
    ("((A1_1,B1_1),(A1_2,B1_2));", "AABB", "AABB"),
    # {A} | {A,B}
    ("((A1_1,A2_1),(A1_2,B1_1));", "AAXB", "AABX"),
    # {B} | {A,B}
    ("((B1_1,B2_1),(A1_1,B1_2));", "XABB", "AXBB"),
]


def _swap_children(newick):
    t = PhyloTree(newick)
    t.children = t.children[::-1]
    return t.write(format=9)


@pytest.mark.parametrize("gene, raw, label", CASES)
def test_relaxed_raw_slots_and_label(gene, raw, label):
    gt, sp = _gd(gene)
    assert get_model(gt, sp) == raw
    assert normalize_model(raw) == label
    assert classify_gd_relaxed(gt, sp)[0] == label


@pytest.mark.parametrize("gene, raw, label", CASES)
def test_relaxed_label_does_not_depend_on_gene_child_order(gene, raw, label):
    gt1, sp1 = _gd(gene)
    gt2, sp2 = _gd(_swap_children(gene))
    r1, r2 = classify_gd_relaxed(gt1, sp1), classify_gd_relaxed(gt2, sp2)
    assert r1[0] == r2[0] == label
    names1 = None if r1[1] is None else set((sp1 & r1[1]).get_leaf_names())
    names2 = None if r2[1] is None else set((sp2 & r2[1]).get_leaf_names())
    assert names1 == names2
    # the lineage that kept one copy: A for AXBB, B for AABX
    expected = {"AABB": None, "AXBB": {"A1", "A2"}, "AABX": {"B1", "B2"}}[label]
    assert names1 == expected  # (was "... and lineage", a constant non-empty dict)


# strict typing: lineage A = ((A1,A2),(A3,A4)) is two levels deep
SP_DEEP = "(((A1,A2),(A3,A4)),(B1,B2));"
SP_DEEP_ROTATED = "(((A4,A3),(A2,A1)),(B2,B1));"
COPY1 = "(((A1_1,A2_1),(A3_1,A4_1)),(B1_1,B2_1))"


@pytest.mark.parametrize("sp_newick", [SP_DEEP, SP_DEEP_ROTATED])
@pytest.mark.parametrize("copy2, deepvar, raw", [
    # copy2 reaches lineage A only through (A1,A2): LCA one level below lineage A
    ("((A1_2,A2_2),(B1_2,B2_2))", 0, "AXBB"),
    ("((A1_2,A2_2),(B1_2,B2_2))", 1, "AABB"),
    ("((A1_2,A2_2),(B1_2,B2_2))", 2, "AABB"),
    # same depth, other clade (A3,A4): same result
    ("((A3_2,A4_2),(B1_2,B2_2))", 0, "AXBB"),
    ("((A3_2,A4_2),(B1_2,B2_2))", 1, "AABB"),
    # A1 + A3: LCA is lineage A itself (gap 0)
    ("((A1_2,A3_2),(B1_2,B2_2))", 0, "AABB"),
    # a single leaf two levels below lineage A
    ("(A1_2,(B1_2,B2_2))", 1, "AXBB"),
    ("(A1_2,(B1_2,B2_2))", 2, "AABB"),
])
def test_strict_depth_gap_below_at_above(sp_newick, copy2, deepvar, raw):
    gt, sp = _gd(f"({COPY1},{copy2});", sp_newick)
    assert get_model_strict(gt, sp, deepvar) == raw
    # relaxed ignores depth
    assert get_model(gt, sp) == "AABB"
    gt2, sp2 = _gd(f"({copy2},{COPY1});", sp_newick)
    assert classify_gd_strict(gt2, sp2, deepvar)[0] == normalize_model(raw)


# ---------------------------------------------------------------- CLI gates

SP4 = "((A,B),(C,D));"
# child species sets {A,B} | {A,C}: shared 1, observed union 3, mapped clade (root) 4 species
GENE = "((A_1:1,B_1:1)100:1,(A_2:1,C_1:1)100:1);"


def _run_detector(tmp_path, *extra):
    (tmp_path / "t.nwk").write_text(GENE + "\n")
    (tmp_path / "gf.tsv").write_text(f"F1\t{tmp_path / 't.nwk'}\n")
    (tmp_path / "imap.tsv").write_text("A_1\tA\nA_2\tA\nB_1\tB\nC_1\tC\nD_1\tD\n")
    (tmp_path / "sp.nwk").write_text(SP4 + "\n")
    out = tmp_path / ("out" + "_".join(extra).replace(".", "p").replace("-", ""))
    env = dict(os.environ, PYTHONPATH=REPO_ROOT, PYTHONHASHSEED="0")
    p = subprocess.run(
        [sys.executable, "-m", "phylotracer.Phylo_Tracer", "GD_Detector", "--input_GF_list", "gf.tsv",
         "--input_imap", "imap.tsv", "--input_sps_tree", "sp.nwk", "--gd_support", "0",
         "--subclade_support", "0", "--dup_species_num", "1", *extra, "--output_dir", str(out)],
        cwd=tmp_path, env=env, capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-2000:]
    return pd.read_csv(out / "gd_result_relaxed.txt", sep="\t", dtype=str)


def test_dup_species_proportion_denominator_is_mapped_clade(tmp_path):
    # README: shared species / species under the mapped species-tree node = 1/4
    accepted = _run_detector(tmp_path, "--dup_species_proportion", "0.25", "--deepvar", "2")
    assert len(accepted) and set(accepted["dup_ratio"]) == {"25.00%"}
    assert set(accepted["GD_dup_sps"]) == {"1"} and set(accepted["gd_type"]) == {"AABX"}
    # rejection control: identical except 0.30 (1/3 would pass, 1/4 must not)
    assert _run_detector(tmp_path, "--dup_species_proportion", "0.30", "--deepvar", "2").empty


@pytest.mark.parametrize("deepvar, n_events", [(1, 0), (2, 1), (3, 1)])
def test_deepvar_below_at_above_depth_difference(tmp_path, deepvar, n_events):
    # shared species {A}: LCA = leaf A (depth 2); mapped node = root (depth 0); difference 2
    df = _run_detector(tmp_path, "--dup_species_proportion", "0", "--deepvar", str(deepvar))
    assert df["gd_id"].nunique() == n_events
