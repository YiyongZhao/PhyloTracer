"""GD_Loss_Visualizer counts against new P2_2/P2_1/P2_0 tables and legacy compatibility."""

import logging

import pytest
from test_gd_loss_cases import copy_legacy_results

from phylotracer import GD_Loss_Visualizer as V

NUMBERED_TREE = "((((X,Y)S0,V)S1,(Z,W)S2)S3,O)S4;\n"


def _nonzero_states(counts):
    out = {}
    for node, c in counts.items():
        trimmed = {k: c.get(k, 0) for k in ("2_2", "2_1", "2_0")}
        if any(trimmed.values()):
            out[node] = trimmed
    return out


def _write_new_summary(path):
    path.write_text(
        "\n".join([
            "Node\tMode\tGD event count\tNode loss count\tP2_2\tP2_1\tP2_0",
            "S4\tparsimony\t0\t0\t0\t0\t0",
            "S3\tparsimony\t2\t0\t0\t0\t0",
            "S2\tparsimony\t1\t0\t2\t0\t0",
            "S1\tparsimony\t0\t0\t2\t0\t0",
            "S0\tparsimony\t0\t2\t0\t1\t1",
            "Y\tparsimony\t0\t1\t0\t1\t0",
        ]) + "\n",
        encoding="utf-8",
    )


def _write_csv(path):
    path.write_text(
        "\n".join([
            "Tree ID,GD ID,GD burst node,Species,Species final loss type,GD loss pattern,GD loss path",
            "F1,1,S3,X,2_0,S0:2_0,S3(2)->S1(2)->S0(0)->X(0)",
            "F1,1,S3,Y,2_0,S0:2_0,S3(2)->S1(2)->S0(0)->Y(0)",
            "F2,2,S3,X,2_1,S0:2_1,S3(2)->S1(2)->S0(1)->X(1)",
            "F2,2,S3,Y,2_0,S0:2_1,S3(2)->S1(2)->S0(1)->Y(0)",
            "F3,3,S2,Z,2_2,NA,S2(2)->Z(2)",
        ]) + "\n",
        encoding="utf-8",
    )


def test_new_node_summary_counts_match_p22_p21_p20(tmp_path, caplog):
    summary = tmp_path / "gd_loss_node_summary.tsv"
    _write_new_summary(summary)
    caplog.set_level(logging.WARNING)
    counts, resolved, used = V.load_node_summary_counts(str(summary))
    assert used and resolved == "parsimony"
    assert _nonzero_states(counts) == {
        "S2": {"2_2": 2, "2_1": 0, "2_0": 0},
        "S1": {"2_2": 2, "2_1": 0, "2_0": 0},
        "S0": {"2_2": 0, "2_1": 1, "2_0": 1},
        "Y": {"2_2": 0, "2_1": 1, "2_0": 0},
    }
    assert counts["S0"]["total"] == 2
    assert counts["S2"]["total"] == 0
    assert counts["S2"]["state_total"] == 2
    assert not caplog.records


def test_legacy_parsimony_summary_warns_and_never_maps_p1_0_to_p2_2(tmp_path, caplog):
    legacy = tmp_path / "gd_loss_node_summary.tsv"
    legacy.write_text(
        "\n".join([
            "Node\tMode\tGD event count\tNode loss count\tP2_0\tP2_1\tP1_0",
            "S0\tparsimony\t0\t2\t1\t1\t0",
            "Y\tparsimony\t0\t4\t0\t0\t4",
        ]) + "\n",
        encoding="utf-8",
    )
    caplog.set_level(logging.WARNING)
    counts, resolved, used = V.load_node_summary_counts(str(legacy))
    assert used and resolved == "parsimony"
    assert counts["Y"]["2_2"] == 0
    assert counts["Y"]["total"] == 0
    assert _nonzero_states(counts) == {"S0": {"2_2": 0, "2_1": 1, "2_0": 1}}
    assert any("legacy" in r.getMessage().lower() and "P1_0" in r.getMessage() for r in caplog.records)


def test_legacy_accumulate_summary_warns_and_never_maps_c1_0_to_p2_2(tmp_path, caplog):
    legacy_dir = tmp_path / "legacy_acc"
    copy_legacy_results(legacy_dir)
    caplog.set_level(logging.WARNING)
    counts, resolved, used = V.load_node_summary_counts(str(legacy_dir / "gd_loss_node_summary.tsv"))
    assert used and resolved == "parsimony"
    assert counts["Y"]["2_2"] == 0
    assert _nonzero_states(counts) == {"S0": {"2_2": 0, "2_1": 2, "2_0": 2}}
    assert any("legacy" in r.getMessage().lower() and "C1_0" in r.getMessage() for r in caplog.records)


def test_parsimony_csv_only_fallback_warns_and_writes_png_svg_only(tmp_path, caplog):
    lone = tmp_path / "lone"
    lone.mkdir()
    csv_path = lone / "gd_loss.csv"
    tree_path = lone / "numed_sptree.nwk"
    _write_csv(csv_path)
    tree_path.write_text(NUMBERED_TREE, encoding="utf-8")

    sptree = V.load_visualizer_species_tree(str(csv_path), str(tree_path))
    counts, used = V.get_node_event_counts(str(csv_path), "parsimony")
    assert used and _nonzero_states(counts) == {"S0": {"2_2": 0, "2_1": 1, "2_0": 1}}

    caplog.set_level(logging.WARNING)
    V.visualizer_sptree(str(csv_path), sptree, output_file=str(tmp_path / "p"))
    assert all((tmp_path / f"p.{ext}").is_file() for ext in ("png", "svg"))
    assert not (tmp_path / "p.pdf").exists()
    assert any("terminal branches" in r.getMessage() for r in caplog.records)


def test_no_warning_when_new_node_summary_present(tmp_path, caplog):
    work = tmp_path / "complete"
    work.mkdir()
    csv_path = work / "gd_loss.csv"
    tree_path = work / "numed_sptree.nwk"
    _write_csv(csv_path)
    tree_path.write_text(NUMBERED_TREE, encoding="utf-8")
    _write_new_summary(work / "gd_loss_node_summary.tsv")

    caplog.set_level(logging.WARNING)
    sptree = V.load_visualizer_species_tree(str(csv_path), str(tree_path))
    V.visualizer_sptree(str(csv_path), sptree, output_file=str(tmp_path / "p"))
    assert all((tmp_path / f"p.{ext}").is_file() for ext in ("png", "svg"))
    assert not (tmp_path / "p.pdf").exists()
    assert not caplog.records
