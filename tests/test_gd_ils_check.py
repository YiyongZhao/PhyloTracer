"""--ils_check of GD_Detector and GD_Loss_Tracker (gd_ils_check; 5_revision/39_gd_type_and_loss_ils).

Expected labels are derived by hand from the rule in the module docstring, not from the code.
Species tree ((A1,A2),(B1,B2)): lineage A = (A1,A2), lineage B = (B1,B2).
"""

import os
import subprocess
import sys

import pandas as pd
import pytest
from ete3 import PhyloTree

from phylotracer import annotate_gene_tree, num_sptree, num_tre_node
from phylotracer.GD_Detector import _raw_model, classify_gd_relaxed
from phylotracer.GD_Loss_Tracker import classify_species_copy_state
from phylotracer.gd_ils_check import (
    classify_gd_ils_checked,
    ils_checked_loss_state,
    loss_context,
)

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


def test_both_copies_of_a_species_in_one_child_count_as_retained():
    # ILS put both B1 copies into child 1: release AABX, ILS check AABB
    gt, sp = _tree("((A1_1,(B1_1,B1_2)),(A1_2,A2_1));")
    assert classify_gd_relaxed(gt, sp)[0] == "AABX"
    label, note, lineages = _type(gt, sp, gt, [gt])
    assert (label, note) == ("AABB", "second_copy_in_gd_clade")
    lineage_b = sp.get_common_ancestor("B1", "B2").name
    assert lineages == [lineage_b]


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


def _loss(gt, sp, node, accepted, species):
    mapped = sp & node.map
    loss_type = classify_species_copy_state(species, node, mapped, {lf.name.split("_")[0] for lf in gt})[0]
    return loss_type, ils_checked_loss_state(loss_type, species, node, accepted, context=loss_context(node, accepted))


def test_loss_state_both_genes_in_one_child_is_no_loss():
    gt, sp = _tree("((A1_1,(B1_1,B1_2)),(A1_2,A2_1));")
    assert _loss(gt, sp, gt, [gt], "B1") == ("2_1", ("2_2", "second_copy_in_gd_clade"))
    assert _loss(gt, sp, gt, [gt], "A2") == ("2_1", ("2_1", "-"))      # one gene: one copy lost
    assert _loss(gt, sp, gt, [gt], "B2") == ("2_0", ("2_0", "-"))      # absent from the family


def test_loss_state_genes_outside_the_gd_node_is_uncertain():
    gt, sp = _tree("(((A1_1,B1_1),(A1_2,A2_1)),B2_1);")
    gd = _node(gt, ["A1_1", "A2_1"])
    assert _loss(gt, sp, gd, [gd], "B2") == ("2_0", ("uncertain", "genes_outside_gd_clade"))


def test_loss_state_na_passes_through():
    assert ils_checked_loss_state("NA", "B1", None, [], context=(False, {}, {})) == ("NA", "-")


# ---------------------------------------------------------------- CLI: opt-in columns only

GENE = "((A1_1:1,(B1_1:1,B1_2:1)100:1)100:1,(A1_2:1,A2_1:1)100:1);"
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
    assert set(checked["gd_type"]) == {"AABX"}
    assert set(checked["gd_type_ils_checked"]) == {"AABB"}
    assert checked["ils_check_note"].str.startswith("second_copy_in_gd_clade:").all()
    assert (out / "gd_type_relaxed.tsv").read_text() == (out2 / "gd_type_relaxed.tsv").read_text()


def test_gd_detector_ils_check_needs_relaxed_mode(tmp_path):
    p, _ = _run(tmp_path, "GD_Detector", "--ils_check", "--gdtype_mode", "strict")
    assert p.returncode != 0 and "--ils_check" in p.stderr


def test_gd_loss_tracker_columns_only_with_the_option(tmp_path):
    p, out = _run(tmp_path, "GD_Loss_Tracker")
    assert p.returncode == 0, p.stderr[-2000:]
    plain = pd.read_csv(out / "gd_loss.csv", dtype=str)
    assert "Species loss type (ILS check)" not in plain.columns
    p, out2 = _run(tmp_path, "GD_Loss_Tracker", "--ils_check")
    assert p.returncode == 0, p.stderr[-2000:]
    checked = pd.read_csv(out2 / "gd_loss.csv", dtype=str)
    assert checked.drop(columns=["Species loss type (ILS check)", "ILS check note"]).equals(plain)
    top = checked[checked["GD burst node"] != "B1"]          # the root GD (B1_1,B1_2 is a B1-level GD)
    row = dict(zip(top["Species"], top["Species loss type (ILS check)"]))
    assert row == {"A1": "2_2", "A2": "2_1", "B1": "2_2", "B2": "2_0"}
    for name in ("gd_loss_events.tsv", "gd_loss_node_summary.tsv"):
        assert (out / name).read_text() == (out2 / name).read_text()
