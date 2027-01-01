"""GD_Loss_Visualizer fallback to gd_loss_events.tsv when node summary is absent."""

import logging

from test_gd_loss_cases import copy_legacy_results
from test_loss_visualizer_counts import NUMBERED_TREE, _nonzero_states, _write_csv

from phylotracer import GD_Loss_Visualizer as V


def _write_new_events(path):
    path.write_text(
        "\n".join([
            "Tree ID\tGD ID\tGD node\tGD burst node\tCount mode\tLoss node\tLoss type\t"
            "Lost copy\tRetained copy\tN affected species\tAffected species\t"
            "Affected species absent from family\tRetained copy genes",
            "F1\t1\tN1\tS3\tparsimony\tS0\t2_0\tAB\t-\t2\tX,Y\tNA\tNA",
            "F2\t2\tN2\tS3\tparsimony\tS0\t2_1\tA\tB\t2\tX,Y\tNA\tFX_2",
            "F2\t2\tN2\tS3\tparsimony\tY\t2_1\tB\t-\t1\tY\tNA\tNA",
        ]) + "\n",
        encoding="utf-8",
    )


def test_new_events_table_rebuilds_2_1_and_2_0_with_zero_p2_2(tmp_path, caplog):
    events = tmp_path / "gd_loss_events.tsv"
    _write_new_events(events)
    caplog.set_level(logging.WARNING)
    counts, resolved, used = V.load_loss_events_counts(str(events))
    assert used and resolved == "parsimony"
    assert _nonzero_states(counts) == {
        "S0": {"2_2": 0, "2_1": 1, "2_0": 1},
        "Y": {"2_2": 0, "2_1": 1, "2_0": 0},
    }
    assert not caplog.records


def test_legacy_events_table_warns_and_ignores_1_0(tmp_path, caplog):
    legacy = tmp_path / "legacy"
    copy_legacy_results(legacy)
    caplog.set_level(logging.WARNING)
    counts, resolved, used = V.load_loss_events_counts(str(legacy / "gd_loss_events.tsv"))
    assert used and resolved == "parsimony"
    assert "Y" not in counts
    assert _nonzero_states(counts) == {"S0": {"2_2": 0, "2_1": 1, "2_0": 1}}
    assert any("legacy" in r.getMessage().lower() and "1_0" in r.getMessage() for r in caplog.records)


def test_visualizer_uses_events_when_node_summary_is_missing_and_warns_about_p2_2(tmp_path, caplog):
    lone = tmp_path / "lone"
    lone.mkdir()
    csv_path = lone / "gd_loss.csv"
    tree_path = lone / "numed_sptree.nwk"
    _write_csv(csv_path)
    tree_path.write_text(NUMBERED_TREE, encoding="utf-8")
    _write_new_events(lone / "gd_loss_events.tsv")

    sptree = V.load_visualizer_species_tree(str(csv_path), str(tree_path))
    caplog.set_level(logging.INFO)
    V.visualizer_sptree(str(csv_path), sptree, output_file=str(tmp_path / "p"))
    assert all((tmp_path / f"p.{ext}").is_file() for ext in ("png", "svg"))
    assert not (tmp_path / "p.pdf").exists()
    msgs = [r.getMessage() for r in caplog.records]
    assert not any("terminal branches" in m for m in msgs)
    assert any("P2_2" in m and "gd_loss_events.tsv" in m for m in msgs)
    assert any("Node-loss source:" in m and "gd_loss_events.tsv [loss events]" in m for m in msgs)
