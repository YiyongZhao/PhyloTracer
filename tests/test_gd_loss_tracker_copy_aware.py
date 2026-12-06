"""Copy-aware parsimony grouping in GD_Loss_Tracker.

Parsimony clade covers must not merge species that lost *different* GD copies:
their common ancestor still carried both copies, so a single ancestral loss
there is an impossible history.
"""

import os
import subprocess
import sys

import pandas as pd
import pytest
from ete3 import Tree

from phylotracer.GD_Loss_Tracker import (
    LOSS_TYPE_1_0,
    LOSS_TYPE_2_0,
    LOSS_TYPE_2_1,
    classify_copy_specific_transitions,
    infer_parsimony_transition_keys,
)

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
SPECIES_TREE = "((A,B),(C,D));"  # numbered by PhyloTracer as ((A,B)S0,(C,D)S1)S2


# ----------------------------------------------------------------------
# classify_copy_specific_transitions
# ----------------------------------------------------------------------


def _leaf_sets(newick):
    t = Tree(newick, format=1)
    return {n.name: set(n.get_leaf_names()) for n in t.traverse()}


def test_copy_labels_identify_which_copy_is_lost():
    sets = _leaf_sets("((A,B)S0,(C,D)S1)S2;")
    left, right = {"A", "B", "C"}, {"A", "B", "D"}
    keys_c = classify_copy_specific_transitions(
        "S2(2)->S1(2)->C(1)", "S2(2)->S1(2)->C(1)", sets, left, right
    )
    keys_d = classify_copy_specific_transitions(
        "S2(2)->S1(2)->D(1)", "S2(2)->S1(2)->D(1)", sets, left, right
    )
    assert keys_c == [("C", LOSS_TYPE_2_1, "B")]
    assert keys_d == [("D", LOSS_TYPE_2_1, "A")]


def test_copy_labels_for_2_0_and_1_0():
    sets = _leaf_sets("((A,B)S0,(C,D)S1)S2;")
    # A absent from both children -> 2_0 at A; C keeps only copy A, D absent -> 1_0
    left, right = {"B", "C"}, {"B"}
    assert classify_copy_specific_transitions(
        "S2(2)->S0(2)->A(0)", "S2(2)->S0(2)->A(0)", sets, left, right
    ) == [("A", LOSS_TYPE_2_0, "AB")]
    assert classify_copy_specific_transitions(
        "S2(2)->S1(1)->D(0)", "S2(2)->S1(1)->D(0)", sets, left, right
    ) == [("S1", LOSS_TYPE_2_1, "B"), ("D", LOSS_TYPE_1_0, "A")]


def test_copy_labels_use_display_names_for_terminal():
    sets = _leaf_sets("((A,B)S0,(C,D)S1)S2;")
    keys = classify_copy_specific_transitions(
        "S2(2)->S1(2)->C(1)", "S2(2)->S1(2)->Taxon_C(1)", sets, {"A", "B", "C"}, {"A", "B", "D"}
    )
    assert keys == [("Taxon_C", LOSS_TYPE_2_1, "B")]


def test_copy_labels_return_none_when_numeric_path_disagrees():
    sets = _leaf_sets("((A,B)S0,(C,D)S1)S2;")
    # numeric state 1 at S1 contradicts A/B presence (both copies under S1)
    assert classify_copy_specific_transitions(
        "S2(2)->S1(1)->C(1)", "S2(2)->S1(1)->C(1)", sets, {"A", "B", "C"}, {"A", "B", "D"}
    ) is None
    assert classify_copy_specific_transitions("NA", "NA", sets, set(), set()) is None


# ----------------------------------------------------------------------
# infer_parsimony_transition_keys
# ----------------------------------------------------------------------


def _row(species, raw_keys, copy_keys, path):
    return {
        "species_voucher": species,
        "raw_transition_keys": raw_keys,
        "copy_transition_keys": copy_keys,
        "path_node_order": {name: i for i, name in enumerate(path)},
    }


def _mapped_clade():
    return Tree("((A,B)S0,(C,D)S1)S2;", format=1)


def test_parsimony_does_not_merge_losses_of_different_copies():
    rows = [
        _row("A", [], [], ["S2", "S0", "A"]),
        _row("B", [], [], ["S2", "S0", "B"]),
        _row("C", [("C", "2_1")], [("C", "2_1", "B")], ["S2", "S1", "C"]),
        _row("D", [("D", "2_1")], [("D", "2_1", "A")], ["S2", "S1", "D"]),
    ]
    out = {r["species_voucher"]: r["effective_transition_keys"] for r in
           infer_parsimony_transition_keys(rows, _mapped_clade(), {})}
    assert out["C"] == [("C", "2_1")]
    assert out["D"] == [("D", "2_1")]
    assert out["A"] == [] and out["B"] == []


def test_parsimony_still_merges_losses_of_the_same_copy():
    rows = [
        _row("A", [("S0", "2_1")], [("S0", "2_1", "B")], ["S2", "S0", "A"]),
        _row("B", [("S0", "2_1")], [("S0", "2_1", "B")], ["S2", "S0", "B"]),
        _row("C", [], [], ["S2", "S1", "C"]),
        _row("D", [], [], ["S2", "S1", "D"]),
    ]
    out = {r["species_voucher"]: r["effective_transition_keys"] for r in
           infer_parsimony_transition_keys(rows, _mapped_clade(), {})}
    assert out["A"] == [("S0", "2_1")]
    assert out["B"] == [("S0", "2_1")]


def test_parsimony_falls_back_to_type_only_without_copy_keys():
    rows = [
        _row("A", [], None, ["S2", "S0", "A"]),
        _row("B", [], None, ["S2", "S0", "B"]),
        _row("C", [("C", "2_1")], None, ["S2", "S1", "C"]),
        _row("D", [("D", "2_1")], None, ["S2", "S1", "D"]),
    ]
    for r in rows:
        r.pop("copy_transition_keys")
    out = {r["species_voucher"]: r["effective_transition_keys"] for r in
           infer_parsimony_transition_keys(rows, _mapped_clade(), {})}
    # legacy behaviour retained for callers that do not supply copy labels
    assert out["C"] == [("S1", "2_1")]
    assert out["D"] == [("S1", "2_1")]


# ----------------------------------------------------------------------
# End-to-end through the CLI
# ----------------------------------------------------------------------


def _run_loss_tracker(tmp_path, gene_tree, mode="parsimony"):
    (tmp_path / "sp.nwk").write_text(SPECIES_TREE + "\n")
    (tmp_path / "gt.nwk").write_text(gene_tree + "\n")
    (tmp_path / "GF.imap").write_text(f"OG1\t{tmp_path / 'gt.nwk'}\n")
    leaves = Tree(gene_tree).get_leaf_names()
    (tmp_path / "g2s.imap").write_text("".join(f"{g}\t{g.split('_')[0]}\n" for g in leaves))
    out = tmp_path / "out"
    env = dict(os.environ, PYTHONPATH=REPO_ROOT)
    proc = subprocess.run(
        [sys.executable, "-m", "phylotracer.Phylo_Tracer", "GD_Loss_Tracker",
         "--input_GF_list", str(tmp_path / "GF.imap"),
         "--input_imap", str(tmp_path / "g2s.imap"),
         "--input_sps_tree", str(tmp_path / "sp.nwk"),
         "--node_count_mode", mode,
         "--output_dir", str(out)],
        cwd=tmp_path, env=env, capture_output=True, text=True,
    )
    assert proc.returncode == 0, proc.stderr
    assert "Copy-aware transition labels do not reproduce" not in proc.stderr
    summary = pd.read_csv(out / "gd_loss_node_summary.tsv", sep="\t")
    return summary, pd.read_csv(out / "gd_loss.csv")


def _losses(summary, col):
    rows = summary[summary[col] > 0]
    return dict(zip(rows["Node"], rows[col]))


def test_cli_same_copy_lost_is_one_ancestral_loss(tmp_path):
    # A and B both lack copy B -> one 2_1 at S0
    tree = "(((A_1:1,B_1:1)100:1,(C_1:1,D_1:1)100:1)100:1,(C_2:1,D_2:1)100:1)100;"
    summary, _ = _run_loss_tracker(tmp_path, tree)
    assert _losses(summary, "P2_1") == {"S0": 1}


def test_cli_different_copies_lost_are_two_terminal_losses(tmp_path):
    # C lacks copy B, D lacks copy A -> S1 keeps both copies; two terminal 2_1
    tree = "(((A_1:1,B_1:1)100:1,C_1:1)100:1,((A_2:1,B_2:1)100:1,D_2:1)100:1)100;"
    summary, csv = _run_loss_tracker(tmp_path, tree)
    assert _losses(summary, "P2_1") == {"C": 1, "D": 1}
    assert "S1" not in set(summary["Node"])
    # "GD loss pattern" lists internal S-nodes only; both losses are terminal now
    assert csv["GD loss pattern"].isna().all()


def test_cli_accumulate_mode_unchanged_by_copy_grouping(tmp_path):
    tree = "(((A_1:1,B_1:1)100:1,C_1:1)100:1,((A_2:1,B_2:1)100:1,D_2:1)100:1)100;"
    summary, _ = _run_loss_tracker(tmp_path, tree, mode="accumulate")
    assert _losses(summary, "C2_1") == {"C": 1, "D": 1}
