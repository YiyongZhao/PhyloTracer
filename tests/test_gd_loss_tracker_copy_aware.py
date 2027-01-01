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


def _run_loss_tracker(tmp_path, gene_tree, mode="parsimony", species_tree=SPECIES_TREE, with_events=False):
    (tmp_path / "sp.nwk").write_text(species_tree + "\n")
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
    csv = pd.read_csv(out / "gd_loss.csv", keep_default_na=False)
    if with_events:
        events = pd.read_csv(out / "gd_loss_events.tsv", sep="\t", keep_default_na=False)
        return summary, csv, events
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
    s1 = summary[summary["Node"] == "S1"].iloc[0]
    assert (s1["P2_2"], s1["P2_1"], s1["P2_0"], s1["Node loss count"]) == (1, 0, 0, 0)
    # "GD loss pattern" lists internal S-nodes only; both losses are terminal now
    assert csv["GD loss pattern"].isna().all()


def test_explicit_parsimony_preserves_distinct_opposite_losses(tmp_path):
    summary, _ = _run_loss_tracker(tmp_path, EX2, mode="parsimony")
    assert _losses(summary, "P2_1") == {"C": 1, "D": 1}


# ----------------------------------------------------------------------
# Copy-resolved outputs: Lost copy / Retained copy path / events table
# ----------------------------------------------------------------------

EX1 = "(((A_1:1,B_1:1)100:1,(C_1:1,D_1:1)100:1)100:1,(C_2:1,D_2:1)100:1)100;"
EX2 = "(((A_1:1,B_1:1)100:1,C_1:1)100:1,((A_2:1,B_2:1)100:1,D_2:1)100:1)100;"
# richer case: B loses copy B at the tip; (E,G) loses copy B (2_1, internal);
# G is absent from the whole family (1_0 at G, flagged as missing data)
SP6 = "((((A,B),C),(D,(E,G))),F);"
RICH = ("((((A_1:1,B_1:1)100:1,C_1:1)100:1,(D_1:1,E_1:1)100:1)100:1,"
        "((A_2:1,C_2:1)100:1,D_2:1)100:1)100;")


def _check_copy_consistency(csv, events, summary, mode):
    """Cross-file invariants that must hold for any input."""
    # 1. per species: Lost copy agrees with the A/B gene columns
    for _, r in csv.iterrows():
        has_a = r["GD subclade A genes"] not in ("NA", "")
        has_b = r["GD subclade B genes"] not in ("NA", "")
        expected = {(True, True): "none", (True, False): "B",
                    (False, True): "A", (False, False): "AB"}[(has_a, has_b)]
        assert r["Lost copy"] in (expected, "NA"), r.to_dict()
    # 2. per event: every affected species lacks the lost copy; for 2_1 at least one
    #    affected species still carries the retained copy (later 1_0 losses are allowed)
    for _, e in events.iterrows():
        sub = csv[(csv["Tree ID"].astype(str) == str(e["Tree ID"]))
                  & (csv["GD ID"].astype(str) == str(e["GD ID"]))]
        retained_seen = False
        for sp in str(e["Affected species"]).split(","):
            row = sub[sub["Species"] == sp].iloc[0]
            a_genes, b_genes = row["GD subclade A genes"], row["GD subclade B genes"]
            if e["Lost copy"] in ("A", "AB"):
                assert a_genes in ("NA", ""), (e.to_dict(), sp)
            if e["Lost copy"] in ("B", "AB"):
                assert b_genes in ("NA", ""), (e.to_dict(), sp)
            if e["Lost copy"] == "A" and b_genes not in ("NA", ""):
                retained_seen = True
            if e["Lost copy"] == "B" and a_genes not in ("NA", ""):
                retained_seen = True
        if e["Loss type"] == "2_1":
            assert retained_seen, e.to_dict()
            assert e["Retained copy genes"] not in ("NA", ""), e.to_dict()
    # 3. events reproduce the node summary exactly (formal 2_0 and 2_1 losses only)
    prefix = "P" if mode == "parsimony" else "C"
    assert set(events["Loss type"]).issubset({"2_0", "2_1"})
    for t in ("2_0", "2_1"):
        ev = events[events["Loss type"] == t]
        if mode == "parsimony":
            got = ev.groupby("Loss node").size().to_dict()
        else:
            got = ev.groupby("Loss node")["N affected species"].sum().to_dict()
        want = {n: v for n, v in zip(summary["Node"], summary[prefix + t]) if v > 0}
        assert {k: int(v) for k, v in got.items()} == want, (t, got, want)


@pytest.mark.parametrize("tree,sp", [(EX1, SPECIES_TREE), (EX2, SPECIES_TREE), (RICH, SP6)])
def test_copy_outputs_are_internally_consistent(tmp_path, tree, sp):
    mode = "parsimony"
    summary, csv, events = _run_loss_tracker(tmp_path, tree, mode, sp, with_events=True)
    _check_copy_consistency(csv, events, summary, mode)


def test_copy_outputs_same_copy_lost(tmp_path):
    summary, csv, events = _run_loss_tracker(tmp_path, EX1, with_events=True)
    assert events[["Loss node", "Loss type", "Lost copy", "Retained copy", "Affected species",
                   "Retained copy genes"]].values.tolist() == [["S0", "2_1", "B", "A", "A,B", "A_1,B_1"]]
    by_sp = csv.set_index("Species")
    assert by_sp.loc["A", "Lost copy"] == "B"
    assert by_sp.loc["C", "Lost copy"] == "none"
    assert by_sp.loc["A", "Retained copy path"] == "S2(AB)->S0(A)->A(A)"
    assert set(csv["GD loss pattern by copy"]) == {"S0:2_1[B]"}


def test_copy_outputs_different_copies_lost(tmp_path):
    summary, csv, events = _run_loss_tracker(tmp_path, EX2, with_events=True)
    got = events[["Loss node", "Lost copy", "Retained copy", "Retained copy genes"]].values.tolist()
    assert got == [["C", "B", "A", "C_1"], ["D", "A", "B", "D_2"]]
    by_sp = csv.set_index("Species")
    assert by_sp.loc["C", "Retained copy path"] == "S2(AB)->S1(AB)->C(A)"
    assert by_sp.loc["D", "Retained copy path"] == "S2(AB)->S1(AB)->D(B)"


def test_species_absent_from_family_is_flagged_in_events(tmp_path):
    summary, csv, events = _run_loss_tracker(tmp_path, RICH, species_tree=SP6, with_events=True)
    # By default, species absent from the family are classified and marked
    assert (csv.set_index("Species").loc["G", "Lost copy"]) == "AB"
    assert (csv.set_index("Species").loc["G", "Species in family"]) == "no"
    flagged = events[events["Affected species absent from family"].str.contains("G")]
    assert not flagged.empty
    internal = events[(events["Loss type"] == "2_1") & (events["Affected species"] == "E,G")]
    assert internal[["Lost copy", "Retained copy", "Retained copy genes"]].values.tolist() == [["B", "A", "E_1"]]
    by_sp = csv.set_index("Species")
    assert by_sp.loc["B", "Lost copy"] == "B"
    assert by_sp.loc["E", "Retained copy path"].endswith("->E(A)")
