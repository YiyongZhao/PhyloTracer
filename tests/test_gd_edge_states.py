"""Hand-calculated tests for directed-edge dual-copy state accounting (P2_2, P2_1, P2_0)."""

import os
import subprocess
import sys

import pandas as pd
import pytest
from ete3 import Tree

from phylotracer.GD_Loss_Tracker import (
    EDGE_STATE_2_0,
    EDGE_STATE_2_1,
    EDGE_STATE_2_2,
    NODE_SUMMARY_COLUMNS,
    summarize_directed_edge_states,
    write_gd_loss_events_tsv,
    write_gd_loss_node_summary_tsv,
)

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
SP_ABC = "((A,B),C);"  # PhyloTracer numbering: ((A,B)S0,C)S1;
SP_ABC_NUMED = "((A,B)S0,C)S1;"


def _run_tracker(tmp_path, families, species_tree=SP_ABC, out_name="out", extra_args=()):
    """Run GD_Loss_Tracker via CLI on hand-built gene families."""
    sp_path = tmp_path / "sp.nwk"
    sp_path.write_text(species_tree + "\n")

    gf_lines = []
    imap_lines = []
    for fam, newick in families.items():
        gt_path = tmp_path / f"{fam}.nwk"
        gt_path.write_text(newick + "\n")
        gf_lines.append(f"{fam}\t{gt_path}")
        for leaf in Tree(newick).get_leaf_names():
            sp = leaf.split("_", 1)[0]
            imap_lines.append(f"{leaf}\t{sp}")

    gf_path = tmp_path / "gf.tsv"
    imap_path = tmp_path / "imap.tsv"
    gf_path.write_text("\n".join(gf_lines) + "\n")
    imap_path.write_text("\n".join(imap_lines) + "\n")

    out_dir = tmp_path / out_name
    env = dict(os.environ, PYTHONPATH=REPO_ROOT, PYTHONHASHSEED="0")
    proc = subprocess.run(
        [
            sys.executable,
            "-m",
            "phylotracer.Phylo_Tracer",
            "GD_Loss_Tracker",
            "--input_GF_list",
            str(gf_path),
            "--input_imap",
            str(imap_path),
            "--input_sps_tree",
            str(sp_path),
            "--output_dir",
            str(out_dir),
            *extra_args,
        ],
        cwd=tmp_path,
        env=env,
        capture_output=True,
        text=True,
    )
    assert proc.returncode == 0, proc.stderr[-2000:]

    summary = pd.read_csv(out_dir / "gd_loss_node_summary.tsv", sep="\t", keep_default_na=False)
    events = pd.read_csv(out_dir / "gd_loss_events.tsv", sep="\t", keep_default_na=False)
    csv_df = pd.read_csv(out_dir / "gd_loss.csv", dtype=str, keep_default_na=False)
    numed_tree = Tree(str(out_dir / "numed_sptree.nwk"), format=1)
    return summary, events, csv_df, numed_tree


def _summary_map(summary_df):
    """Map Node -> (GD, Loss, P2_2, P2_1, P2_0) as integers."""
    assert list(summary_df.columns) == NODE_SUMMARY_COLUMNS
    result = {}
    for _, row in summary_df.iterrows():
        assert row["Mode"] == "parsimony"
        gd = int(row["GD event count"])
        loss = int(row["Node loss count"])
        p22 = int(row["P2_2"])
        p21 = int(row["P2_1"])
        p20 = int(row["P2_0"])
        assert loss == p21 + p20
        result[row["Node"]] = (gd, loss, p22, p21, p20)
    return result


def _assert_tree_conservation(summary_map, tree):
    """Verify P2_2(child)+P2_1(child)+P2_0(child) == P2_2(parent)+GD(parent) on all edges."""
    root = tree.name
    root_stats = summary_map.get(root, (0, 0, 0, 0, 0))
    assert root_stats[1:] == (0, 0, 0, 0), f"Root {root} must have no incoming edge: {root_stats}"
    for parent in tree.traverse("preorder"):
        p_gd, _, p_22, _, _ = summary_map.get(parent.name, (0, 0, 0, 0, 0))
        rhs = p_22 + p_gd
        for child in parent.get_children():
            _, _, c_22, c_21, c_20 = summary_map.get(child.name, (0, 0, 0, 0, 0))
            lhs = c_22 + c_21 + c_20
            assert lhs == rhs, (
                f"Conservation failed on {parent.name}->{child.name}: "
                f"child={c_22}+{c_21}+{c_20}={lhs} != parent={p_22}+{p_gd}={rhs}"
            )


# ----------------------------------------------------------------------
# 1. Zero events
# ----------------------------------------------------------------------


def test_zero_events_direct_and_cli(tmp_path):
    out_tsv = tmp_path / "empty_summary.tsv"
    report = write_gd_loss_node_summary_tsv([], str(out_tsv))
    df = pd.read_csv(out_tsv, sep="\t")
    assert list(df.columns) == NODE_SUMMARY_COLUMNS
    assert df.empty
    assert report["all_conserved"] is True
    assert report["violations"] == []

    # Gene tree with no duplications at all
    summary, events, _, numed = _run_tracker(tmp_path, {"F0": "((A_1:1,B_1:1)100:1,C_1:1)100;"})
    assert list(summary.columns) == NODE_SUMMARY_COLUMNS
    assert summary.empty
    assert events.empty
    _assert_tree_conservation(_summary_map(summary), numed)


# ----------------------------------------------------------------------
# 2. Hand-drawn ((A,B)S0,C)S1 counterexamples
# ----------------------------------------------------------------------


def test_counterexample_abc_opposite_copy_losses(tmp_path):
    """((A,B)S0,C)S1: A keeps copy A, B keeps copy B, C keeps both copies.

    S1 -> S0 retains both copies (P2_2=1); A and B suffer separate terminal 2_1 losses.
    """
    gt = "((A_1:1,C_1:1)100:1,(B_2:1,C_2:1)100:1)100;"
    summary, events, csv_df, numed = _run_tracker(
        tmp_path, {"F1": gt}, extra_args=("--dup_species_num", "1")
    )
    smap = _summary_map(summary)

    assert smap == {
        "S1": (1, 0, 0, 0, 0),
        "S0": (0, 0, 1, 0, 0),
        "A": (0, 1, 0, 1, 0),
        "B": (0, 1, 0, 1, 0),
        "C": (0, 0, 1, 0, 0),
    }
    _assert_tree_conservation(smap, numed)

    # Events table contains only the two terminal 2_1 losses
    assert set(events["Loss type"]) == {"2_1"}
    assert events[["Loss node", "Loss type", "Lost copy", "Retained copy"]].values.tolist() == [
        ["A", "2_1", "B", "A"],
        ["B", "2_1", "A", "B"],
    ]
    # Original paths preserved in gd_loss.csv
    by_sp = csv_df.set_index("Species")
    assert by_sp.loc["A", "GD loss path"] == "S1(2)->S0(2)->A(1)"
    assert by_sp.loc["B", "GD loss path"] == "S1(2)->S0(2)->B(1)"
    assert by_sp.loc["C", "GD loss path"] == "S1(2)->C(2)"


def test_counterexample_abc_upstream_2_1_then_downstream_1_0(tmp_path):
    """((A,B)S0,C)S1: S1->S0 loses copy B (2_1), then S0->B loses copy A (1_0).

    B's 1_0 must NOT appear in summary (never mapped to P2_2) and must NOT appear
    in gd_loss_events.tsv, while gd_loss.csv keeps the raw path S1(2)->S0(1)->B(0).
    """
    # Include B_out outside the GD so B is observed in the gene family (disjoint from {A,C}, so only 1 GD)
    gt = "(((A_1:1,C_1:1)100:1,C_2:1)100:1,B_out:1)100;"
    summary, events, csv_df, numed = _run_tracker(
        tmp_path, {"F1": gt}, extra_args=("--dup_species_num", "1")
    )
    smap = _summary_map(summary)

    assert smap == {
        "S1": (1, 0, 0, 0, 0),
        "S0": (0, 1, 0, 1, 0),
        "C": (0, 0, 1, 0, 0),
    }
    assert "A" not in smap and "B" not in smap
    _assert_tree_conservation(smap, numed)

    # gd_loss_events.tsv emits ONLY 2_1 / 2_0 (no 1_0 row for B)
    assert list(events["Loss type"]) == ["2_1"]
    assert events[["Loss node", "Loss type", "Lost copy", "Retained copy"]].values.tolist() == [
        ["S0", "2_1", "B", "A"],
    ]
    # Original path and retained copy path preserved in gd_loss.csv
    by_sp = csv_df.set_index("Species")
    assert by_sp.loc["B", "GD loss path"] == "S1(2)->S0(1)->B(0)"
    assert by_sp.loc["B", "Retained copy path"] == "S1(AB)->S0(A)->B(-)"


# ----------------------------------------------------------------------
# 3. Terminal 2_2 / 2_1 / 2_0 & Root has no incoming edge
# ----------------------------------------------------------------------


def test_terminal_2_2_2_1_2_0_and_root_has_no_incoming_edge(tmp_path):
    """((A,B)S0,C)S1: two GDs at root S1 produce terminal 2_2, 2_1, and 2_0 on A, B, C."""
    # F1: A retains both (2_2), B loses both (2_0), C retains both (2_2)
    f1 = "((((A_1:1,C_1:1)100:1,(A_2:1,C_2:1)100:1)100:1,B_out:1)100:1,C_out:1)100;"
    # F2: S0 loses both (2_0 at S0), C retains both (2_2) — wait: GD at S1 requires A or B on one side,
    # so make A keep copy A only (2_1), B keep both (2_2), C keep both (2_2)
    f2 = "(((A_1:1,B_1:1)100:1,C_1:1)100:1,(B_2:1,C_2:1)100:1)100;"
    summary, events, _, numed = _run_tracker(tmp_path, {"F1": f1, "F2": f2})
    smap = _summary_map(summary)

    # F1: S1->S0(2_2), S1->C(2_2), S0->A(2_2), S0->B(2_0)
    # F2: S1->S0(2_2), S1->C(2_2), S0->A(2_1), S0->B(2_2)
    assert smap == {
        "S1": (2, 0, 0, 0, 0),
        "S0": (0, 0, 2, 0, 0),
        "A": (0, 1, 1, 1, 0),
        "B": (0, 1, 1, 0, 1),
        "C": (0, 0, 2, 0, 0),
    }
    _assert_tree_conservation(smap, numed)
    assert set(events["Loss type"]) == {"2_1", "2_0"}
    assert len(events) == 2


def test_root_incoming_edge_and_bad_directions_are_rejected():
    """Explicitly check root-no-incoming-edge, reversed direction, and outside-birth-clade."""
    tree = Tree(SP_ABC_NUMED, format=1)
    records = [
        {
            "tre_id": "F1",
            "gd_id": "1",
            "gd_level_name": "S0",
            "directed_edge_states": [
                ("PARENT_FAKE", "S1", EDGE_STATE_2_2, None),  # root cannot have incoming edge
                ("A", "S0", EDGE_STATE_2_1, None),            # reversed edge direction
                ("S1", "S0", EDGE_STATE_2_2, None),           # outside/above birth node S0
                ("S0", "A", EDGE_STATE_2_2, None),            # valid
                ("S0", "B", EDGE_STATE_2_1, None),            # valid
            ],
        }
    ]
    rows, report = summarize_directed_edge_states(records, sptree=tree)
    smap = {r["Node"]: (r["GD event count"], r["Node loss count"], r["P2_2"], r["P2_1"], r["P2_0"]) for r in rows}
    assert "S1" not in smap
    assert smap["S0"] == (1, 0, 0, 0, 0)
    assert smap["A"] == (0, 0, 1, 0, 0)
    assert smap["B"] == (0, 1, 0, 1, 0)
    # Valid edges S0->A and S0->B are conserved; S1->S0 was flagged for edge_outside_birth_clade
    by_edge = {(e["parent"], e["child"]): e for e in report["edges"]}
    assert by_edge[("S0", "A")]["determinable"] and by_edge[("S0", "A")]["conserved"]
    assert by_edge[("S0", "B")]["determinable"] and by_edge[("S0", "B")]["conserved"]
    assert "edge_outside_birth_clade" in by_edge[("S1", "S0")]["reasons"]


# ----------------------------------------------------------------------
# 4. Nested GD
# ----------------------------------------------------------------------


def test_nested_gd_conservation(tmp_path):
    """Nested GD: outer GD at S1 (all 2_2) + inner GD at S0 (A=2_2, B=2_1)."""
    # Outer GD at S1: left has an inner GD at S0 (A_1a,B_1a) + (A_1b) plus C_1; right has (A_2,B_2)+C_2
    gt = (
        "((((A_1a:1,B_1a:1)100:1,A_1b:1)100:1,C_1:1)100:1,"
        "((A_2:1,B_2:1)100:1,C_2:1)100:1)100;"
    )
    summary, events, _, numed = _run_tracker(
        tmp_path, {"FN": gt}, extra_args=("--dup_species_num", "1")
    )
    smap = _summary_map(summary)

    # Outer GD at S1: S1->S0 (2_2), S1->C (2_2), S0->A (2_2), S0->B (2_2)
    # Inner GD at S0: S0->A (2_2), S0->B (2_1)
    assert smap == {
        "S1": (1, 0, 0, 0, 0),
        "S0": (1, 0, 1, 0, 0),
        "A": (0, 0, 2, 0, 0),
        "B": (0, 1, 1, 1, 0),
        "C": (0, 0, 1, 0, 0),
    }
    _assert_tree_conservation(smap, numed)
    assert events[["GD burst node", "Loss node", "Loss type", "Lost copy"]].values.tolist() == [
        ["S0", "B", "2_1", "B"],
    ]


# ----------------------------------------------------------------------
# 5. Missing / unobserved species (--no-include_unobserved_species)
# ----------------------------------------------------------------------


def test_missing_unobserved_species_never_forges_p2_2(tmp_path):
    """When B is absent from family and --no-include_unobserved_species is set,
    S0->B is unknown (0/0/0), never forged into P2_2, and conservation reports reason.
    """
    # B is absent from the entire gene family; A and C retain both copies
    gt = "((A_1:1,C_1:1)100:1,(A_2:1,C_2:1)100:1)100;"
    # Add B to imap via a second dummy gene tree without GD so imap knows species B
    f_ref = "((A_r:1,B_r:1)100:1,C_r:1)100;"
    summary, events, csv_df, numed = _run_tracker(
        tmp_path,
        {"F1": gt, "FREF": f_ref},
        extra_args=("--no-include_unobserved_species",),
    )
    smap = _summary_map(summary)

    # S0 still has both copies from A -> P2_2(S0)=1; A -> P2_2(A)=1; C -> P2_2(C)=1
    # B is unobserved -> NOT P2_0 and NOT forged into P2_2!
    assert smap == {
        "S1": (1, 0, 0, 0, 0),
        "S0": (0, 0, 1, 0, 0),
        "A": (0, 0, 1, 0, 0),
        "C": (0, 0, 1, 0, 0),
    }
    assert "B" not in smap
    assert events.empty
    assert csv_df.set_index("Species").loc["B", "Species final loss type"] == "NA"

    # Direct conservation check reports unobserved_species on S0->B
    records = [
        {
            "tre_id": "F1",
            "gd_id": "1",
            "gd_level_name": "S1",
            "directed_edge_states": [
                ("S1", "S0", EDGE_STATE_2_2, None),
                ("S0", "A", EDGE_STATE_2_2, None),
            ],
        },
        {
            "tre_id": "F1",
            "gd_id": "1",
            "gd_level_name": "S1",
            "directed_edge_states": [
                ("S1", "S0", EDGE_STATE_2_2, None),
                ("S0", "B", "unknown", "unobserved_species"),
            ],
        },
        {
            "tre_id": "F1",
            "gd_id": "1",
            "gd_level_name": "S1",
            "directed_edge_states": [
                ("S1", "C", EDGE_STATE_2_2, None),
            ],
        },
    ]
    _, report = summarize_directed_edge_states(records, sptree=numed)
    by_edge = {(e["parent"], e["child"]): e for e in report["edges"]}
    assert by_edge[("S1", "S0")]["determinable"] and by_edge[("S1", "S0")]["conserved"]
    assert by_edge[("S1", "C")]["determinable"] and by_edge[("S1", "C")]["conserved"]
    assert by_edge[("S0", "A")]["determinable"] and by_edge[("S0", "A")]["conserved"]
    assert not by_edge[("S0", "B")]["determinable"]
    assert "unobserved_species" in by_edge[("S0", "B")]["reasons"]
    assert report["violations"] == []


# ----------------------------------------------------------------------
# 6. Filtering (target_species, gd_node, parsimony_min_support_species)
# ----------------------------------------------------------------------


def test_target_species_filter_does_not_forge_p2_2(tmp_path):
    """--target_species A keeps only A's path; B and C are NOT forged into P2_2."""
    gt = "((A_1:1,C_1:1)100:1,(B_2:1,C_2:1)100:1)100;"
    summary, events, _, numed = _run_tracker(
        tmp_path, {"F1": gt}, extra_args=("--dup_species_num", "1", "--target_species", "A")
    )
    smap = _summary_map(summary)
    assert smap == {
        "S1": (1, 0, 0, 0, 0),
        "S0": (0, 0, 1, 0, 0),
        "A": (0, 1, 0, 1, 0),
    }
    assert "B" not in smap and "C" not in smap
    assert events[["Loss node", "Loss type"]].values.tolist() == [["A", "2_1"]]

    # Direct check confirms filtered_by_target_species reason without violations
    records = [
        {
            "tre_id": "F1",
            "gd_id": "1",
            "gd_level_name": "S1",
            "target_species_filtered": True,
            "directed_edge_states": [
                ("S1", "S0", EDGE_STATE_2_2, None),
                ("S0", "A", EDGE_STATE_2_1, None),
            ],
        }
    ]
    _, report = summarize_directed_edge_states(records, sptree=numed)
    assert "filtered_by_target_species" in report["global_reasons"]
    assert report["violations"] == []


def test_gd_node_filter_preserves_conservation(tmp_path):
    """--gd_node A,B selects only the S0 GD and keeps conservation intact."""
    gt = (
        "((((A_1a:1,B_1a:1)100:1,A_1b:1)100:1,C_1:1)100:1,"
        "((A_2:1,B_2:1)100:1,C_2:1)100:1)100;"
    )
    summary, _, _, numed = _run_tracker(
        tmp_path, {"FN": gt}, extra_args=("--dup_species_num", "1", "--gd_node", "A,B")
    )
    smap = _summary_map(summary)
    assert smap == {
        "S0": (1, 0, 0, 0, 0),
        "A": (0, 0, 1, 0, 0),
        "B": (0, 1, 0, 1, 0),
    }
    _assert_tree_conservation(smap, numed)


def test_parsimony_min_support_species_filter_does_not_forge_p2_2(tmp_path):
    """Rejecting internal clade S0 via --parsimony_min_support_species 3 must NOT forge P2_2(S0)=1."""
    sp4 = "(((A,B),C),D);"  # ((A,B)S0,C)S1, D -> S2
    # GD at S1: A and B both lose copy B -> S1->S0 is 2_1 on clade size 2 (< 3)
    gt = "((((A_1:1,B_1:1)100:1,C_1:1)100:1,C_2:1)100:1,D_1:1)100;"
    summary, events, _, numed = _run_tracker(
        tmp_path,
        {"F1": gt},
        species_tree=sp4,
        extra_args=("--dup_species_num", "1", "--parsimony_min_support_species", "3"),
    )
    smap = _summary_map(summary)
    # S0's 2_1 was rejected by min_support_species=3, so S0 must NOT be forged to P2_2=1
    assert "S0" not in smap
    assert smap == {
        "S1": (1, 0, 0, 0, 0),
        "C": (0, 0, 1, 0, 0),
    }
    assert events.empty

    # Direct check confirms filtered_by_parsimony_min_support_species reason
    records = [
        {
            "tre_id": "F1",
            "gd_id": "1",
            "gd_level_name": "S1",
            "directed_edge_states": [
                ("S1", "S0", "filtered", "filtered_by_parsimony_min_support_species"),
            ],
        },
        {
            "tre_id": "F1",
            "gd_id": "1",
            "gd_level_name": "S1",
            "directed_edge_states": [
                ("S1", "C", EDGE_STATE_2_2, None),
            ],
        },
    ]
    _, report = summarize_directed_edge_states(records, sptree=numed)
    by_edge = {(e["parent"], e["child"]): e for e in report["edges"]}
    assert not by_edge[("S1", "S0")]["determinable"]
    assert "filtered_by_parsimony_min_support_species" in by_edge[("S1", "S0")]["reasons"]
    assert by_edge[("S1", "C")]["determinable"] and by_edge[("S1", "C")]["conserved"]
    assert report["violations"] == []


# ----------------------------------------------------------------------
# 7. Duplicate records deduplication & conflict detection
# ----------------------------------------------------------------------


def test_duplicate_records_counted_once_per_event_and_edge(tmp_path):
    """Duplicate rows for the same (tre_id, gd_id) and edge must only be counted once."""
    tree = Tree(SP_ABC_NUMED, format=1)
    rec_a = {
        "tre_id": "F1",
        "gd_id": "1",
        "gd_level_name": "S1",
        "loss_path": "S1(2)->S0(2)->A(1)",
        "loss_type": "2_1",
        "loss_confidence": "observable",
    }
    rec_b = {
        "tre_id": "F1",
        "gd_id": "1",
        "gd_level_name": "S1",
        "loss_path": "S1(2)->S0(2)->B(1)",
        "loss_type": "2_1",
        "loss_confidence": "observable",
    }
    rec_c = {
        "tre_id": "F1",
        "gd_id": "1",
        "gd_level_name": "S1",
        "loss_path": "S1(2)->C(2)",
        "loss_type": "2_2",
        "loss_confidence": "observable",
    }
    # Duplicate every record three times
    out_tsv = tmp_path / "dedup_summary.tsv"
    report = write_gd_loss_node_summary_tsv(
        [rec_a, rec_a, rec_b, rec_b, rec_c, rec_c],
        str(out_tsv),
        sptree=tree,
    )
    df = pd.read_csv(out_tsv, sep="\t")
    smap = _summary_map(df)
    assert smap == {
        "S1": (1, 0, 0, 0, 0),
        "S0": (0, 0, 1, 0, 0),
        "A": (0, 1, 0, 1, 0),
        "B": (0, 1, 0, 1, 0),
        "C": (0, 0, 1, 0, 0),
    }
    assert report["all_conserved"] is True
    assert report["violations"] == []

    # Conflicting duplicate records on the same edge flag conflicting_edge_states
    conflict_rec = dict(rec_c, loss_path="S1(2)->C(0)", loss_type="2_0")
    _, conflict_report = summarize_directed_edge_states([rec_c, conflict_rec], sptree=tree)
    by_edge = {(e["parent"], e["child"]): e for e in conflict_report["edges"]}
    assert "conflicting_edge_states" in by_edge[("S1", "C")]["reasons"]


# ----------------------------------------------------------------------
# 8. ILS flags preserved on 2_1 / 2_0 events, no 1_0 exported
# ----------------------------------------------------------------------


def test_ils_check_preserves_flags_on_2_1_and_2_0_only(tmp_path):
    """--ils_check annotates 2_1 / 2_0 events without emitting 1_0 or altering summary."""
    gt = "(((A_1:1,C_1:1)100:1,C_2:1)100:1,B_out:1)100;"
    sum_plain, ev_plain, _, _ = _run_tracker(
        tmp_path, {"F1": gt}, out_name="plain", extra_args=("--dup_species_num", "1")
    )
    sum_ils, ev_ils, _, _ = _run_tracker(
        tmp_path,
        {"F1": gt},
        out_name="ils",
        extra_args=("--dup_species_num", "1", "--ils_check"),
    )
    assert sum_plain.equals(sum_ils)
    assert list(ev_plain["Loss type"]) == ["2_1"]
    assert list(ev_ils["Loss type"]) == ["2_1"]
    assert "Loss check" in ev_ils.columns and "Check note" in ev_ils.columns
    assert ev_ils.loc[0, "Loss check"] == "mixed"
    assert "outside_gene" in ev_ils.loc[0, "Check note"]


def test_events_tsv_filters_out_1_0_and_never_maps_to_2_2(tmp_path):
    """Direct call to write_gd_loss_events_tsv drops 1_0 and keeps only 2_1 / 2_0."""
    out_events = tmp_path / "events.tsv"
    records = [
        {
            "tre_id": "F1",
            "gd_id": "1",
            "gd_gene_tree_node": "N1",
            "gd_level_name": "S1",
            "species_display": "B",
            "loss_confidence": "observable",
            "gene1": "NA",
            "gene2": "NA",
            "effective_copy_keys_for_export": [("S0", "2_1", "B"), ("B", "1_0", "A")],
        }
    ]
    write_gd_loss_events_tsv(records, str(out_events))
    df = pd.read_csv(out_events, sep="\t", keep_default_na=False)
    assert list(df["Loss type"]) == ["2_1"]
    assert list(df["Loss node"]) == ["S0"]
