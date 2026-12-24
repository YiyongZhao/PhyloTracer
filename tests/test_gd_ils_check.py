"""Topological conflicts at gene duplication nodes."""

import os
import subprocess
import sys

import pandas as pd
import pytest
from ete3 import PhyloTree

from phylotracer import annotate_gene_tree, num_sptree, num_tre_node
from phylotracer.GD_Detector import _raw_model, classify_gd_relaxed
from phylotracer.gd_ils_check import classify_gd_ils_checked

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
SP = "((A1,A2),(B1,B2));"


def _tree(gene_newick):
    sp = PhyloTree(SP)
    num_sptree(sp)
    gt = PhyloTree(gene_newick)
    num_tre_node(gt)
    annotate_gene_tree(gt, sp)
    return gt, sp


def _node(gt, genes):
    return gt.get_common_ancestor(*genes)


def _type(gt, sp, node, accepted):
    raw, la, lb = _raw_model(node, sp)
    return classify_gd_ils_checked(node, raw, la, lb, accepted)


def test_clean_duplication_keeps_release_type():
    gt, sp = _tree("((A1_1,B1_1),(A1_2,B1_2));")
    assert classify_gd_relaxed(gt, sp)[0] == "AABB"
    assert _type(gt, sp, gt, [gt])[:2] == ("AABB", "-")


def test_true_single_copy_lineage_stays_aabx():
    # B1 has one gene: lineage B really carries one copy
    gt, sp = _tree("((A1_1,B1_1),(A1_2,A2_1));")
    assert classify_gd_relaxed(gt, sp)[0] == "AABX"
    assert _type(gt, sp, gt, [gt])[:2] == ("AABX", "-")


def test_sister_genes_of_one_species_are_one_copy():
    # B1_1 and B1_2 are sisters: a species-specific (terminal) duplication, which ILS between the two
    # WGD copies cannot produce under DLCoal. Monophyly masking counts them as one copy: AABX stays.
    gt, sp = _tree("((A1_1,(B1_1,B1_2)),(A1_2,A2_1));")
    assert classify_gd_relaxed(gt, sp)[0] == "AABX"
    assert _type(gt, sp, gt, [gt]) == ("AABX", "-", [])


def test_two_copies_of_a_species_in_one_child_count_as_retained():
    # B1_1 and B1_2 are both in child 1 but not sisters (B2_1 lies between them): two copies -> AABB
    gt, sp = _tree("((A1_1,(B1_1,(B2_1,B1_2))),(A1_2,A2_1));")
    assert classify_gd_relaxed(gt, sp)[0] == "AABX"
    label, note, lineages = _type(gt, sp, gt, [gt])
    assert (label, note) == ("AABB", "second_copy_in_gd_clade")
    lineage_b = sp.get_common_ancestor("B1", "B2").name
    assert lineages == [lineage_b]


def test_single_species_clade_counts_once_next_to_a_second_copy():
    # B1 has a sister pair (one copy) plus a non-sister gene: two copies in child 1 -> AABB
    gt, sp = _tree("((A1_1,((B1_1,B1_2),(B2_1,B1_3))),(A1_2,A2_1));")
    assert classify_gd_relaxed(gt, sp)[0] == "AABX"
    assert _type(gt, sp, gt, [gt])[:2] == ("AABB", "second_copy_in_gd_clade")


def test_genes_just_outside_the_gd_node_make_the_type_uncertain():
    gt, sp = _tree("(((A1_1,B1_1),(A1_2,A2_1)),B2_1);")
    gd = _node(gt, ["A1_1", "A2_1"])
    assert classify_gd_relaxed(gd, sp)[0] == "AABX"
    assert _type(gt, sp, gd, [gd])[:2] == ("uncertain", "genes_outside_gd_clade")


def test_outside_genes_count_only_up_to_the_next_accepted_duplication():
    # gd maps to lineage A (A1 in both children, A2 in one); A2_2 sits outside gd
    gt, sp = _tree("((A1_1,(A1_2,A2_1)),(A2_2,B1_1));")
    gd = _node(gt, ["A1_1", "A2_1"])
    release = classify_gd_relaxed(gd, sp)[0]
    assert release in ("AXBB", "AABX")
    # the root is not an accepted duplication: A2_2 is in the envelope of gd
    assert _type(gt, sp, gd, [gd])[:2] == ("uncertain", "genes_outside_gd_clade")
    # the root (another mapping) is an accepted duplication: the envelope stops at gd
    assert gt.map != gd.map
    assert _type(gt, sp, gd, [gd, gt])[:2] == (release, "-")


def test_inner_duplication_of_the_same_level_is_uncertain():
    gt, sp = _tree("((A1_1,(B1_1,(A1_2,B1_2))),(A2_1,B2_1));")
    inner = _node(gt, ["B1_1", "B1_2"])
    assert inner.map == gt.map            # both map to the root of the species tree
    assert _type(gt, sp, inner, [gt, inner])[:2] == ("uncertain", "nested_same_level")


# ---------------------------------------------------------------- CLI: opt-in columns only

GENE = "((A1_1:1,(B1_1:1,(B2_1:1,B1_2:1)100:1)100:1)100:1,(A1_2:1,A2_1:1)100:1);"
IMAP = "A1_1\tA1\nA1_2\tA1\nA2_1\tA2\nB1_1\tB1\nB1_2\tB1\nB2_1\tB2\n"


def _run(tmp_path, command, *extra):
    (tmp_path / "t.nwk").write_text(GENE + "\n")
    (tmp_path / "gf.tsv").write_text(f"F1\t{tmp_path / 't.nwk'}\n")
    (tmp_path / "imap.tsv").write_text(IMAP)
    (tmp_path / "sp.nwk").write_text(SP + "\n")
    out = tmp_path / ("out_" + command + "_".join(extra).replace("-", ""))
    env = dict(os.environ, PYTHONPATH=REPO_ROOT, PYTHONHASHSEED="0")
    p = subprocess.run(
        [sys.executable, "-m", "phylotracer.Phylo_Tracer", command, "--input_GF_list", "gf.tsv",
         "--input_imap", "imap.tsv", "--input_sps_tree", "sp.nwk", "--gd_support", "0",
         "--dup_species_num", "1", "--deepvar", "2", *extra, "--output_dir", str(out)],
        cwd=tmp_path, env=env, capture_output=True, text=True)
    return p, out


def test_gd_detector_columns_only_with_the_option(tmp_path):
    p, out = _run(tmp_path, "GD_Detector")
    assert p.returncode == 0, p.stderr[-2000:]
    plain = pd.read_csv(out / "gd_result_relaxed.txt", sep="\t", dtype=str)
    assert "gd_type_ils_checked" not in plain.columns
    p, out2 = _run(tmp_path, "GD_Detector", "--ils_check")
    assert p.returncode == 0, p.stderr[-2000:]
    checked = pd.read_csv(out2 / "gd_result_relaxed.txt", sep="\t", dtype=str)
    assert list(checked.columns[:len(plain.columns)]) == list(plain.columns)
    assert checked[plain.columns].equals(plain)
    # the GD at the species-tree root (holds A1); the nested B-lineage GD is a separate row group
    (gd_id,) = checked.loc[checked["species"] == "A1", "gd_id"].unique()
    top = checked[checked["gd_id"] == gd_id]
    assert set(top["gd_type"]) == {"AABX"}
    assert set(top["gd_type_ils_checked"]) == {"AABB"}
    assert top["ils_check_note"].str.startswith("second_copy_in_gd_clade:").all()
    raw = pd.read_csv(out / "gd_type_relaxed.tsv", sep="\t")
    summary = pd.read_csv(out2 / "gd_type_relaxed.tsv", sep="\t")
    assert summary.iloc[:, :len(raw.columns)].equals(raw)
    labels = ["AABB", "AXBB", "AABX", "Complex", "uncertain"]
    columns = [f"{label}_ils_checked" for label in labels]
    assert list(summary.columns[len(raw.columns):]) == columns
    assert summary[columns].sum(axis=1).equals(summary["GD"])
    row = summary.set_index("Newick_label").loc[top.iloc[0]["level"]]
    assert len(top) > 1 and row["AABX"] == row["AABB_ils_checked"] == 1
    assert row["AABX_ils_checked"] == 0


def test_uncertain_is_counted_as_one_event(tmp_path, monkeypatch):
    monkeypatch.setitem(globals(), "GENE", "(((A1_1:1,B1_1:1)100:1,(A1_2:1,A2_1:1)100:1)100:1,B2_1:1);")
    p, out = _run(tmp_path, "GD_Detector", "--ils_check")
    assert p.returncode == 0, p.stderr[-2000:]
    summary = pd.read_csv(out / "gd_type_relaxed.tsv", sep="\t")
    assert summary["uncertain_ils_checked"].sum() == 1
    assert (summary.loc[summary.GD == 0].filter(like="_ils_checked") == 0).all().all()


def test_gd_detector_ils_check_needs_relaxed_mode(tmp_path):
    p, _ = _run(tmp_path, "GD_Detector", "--ils_check", "--gdtype_mode", "strict")
    assert p.returncode != 0 and "--ils_check" in p.stderr


