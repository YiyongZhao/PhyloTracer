"""GD_Loss_Visualizer counts against the tracker's tables (regression review 2026-12-11).

Uses the hand-built families of test_audit_gd_loss_cases. Expected parsimony node
losses: S0 2_0 = 1 (F1), S0 2_1 = 1 (F2), Y 1_0 = 1 (F2, terminal branch).
Accumulate: S0 2_0 = 2, S0 2_1 = 2, Y 1_0 = 1.

``GD loss pattern`` lists internal nodes only (docs/gd_loss_tracker.rst), so a
CSV without its node summary cannot show the Y loss: the visualizer must warn.
"""

import logging
import shutil

import pytest
from test_audit_gd_loss_cases import _run, copy_legacy_results

from phylotracer import GD_Loss_Visualizer as V

EXPECTED = {
    "parsimony": {"S0": {"2_0": 1, "2_1": 1, "1_0": 0}, "Y": {"2_0": 0, "2_1": 0, "1_0": 1}},
    "accumulate": {"S0": {"2_0": 2, "2_1": 2, "1_0": 0}, "Y": {"2_0": 0, "2_1": 0, "1_0": 1}},
}


@pytest.fixture(scope="module")
def outputs(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("lossvis")
    _run(tmp, "parsimony", "--node_count_mode", "parsimony")
    copy_legacy_results(tmp / "accumulate")
    return tmp


def _nonzero(counts):
    out = {}
    for node, c in counts.items():
        trimmed = {k: c.get(k, 0) for k in ("2_0", "2_1", "1_0")}
        if any(trimmed.values()):
            out[node] = trimmed
    return out


@pytest.mark.parametrize("mode", ["parsimony", "accumulate"])
def test_node_summary_counts_match_hand_counts(outputs, mode):
    counts, resolved, used = V.load_node_summary_counts(
        str(outputs / mode / "gd_loss_node_summary.tsv"), mode)
    assert used and resolved == mode
    assert _nonzero(counts) == EXPECTED[mode]


def test_accumulate_path_fallback_matches_node_summary(outputs):
    counts = V.get_cumulative_counts_from_paths(str(outputs / "accumulate" / "gd_loss.csv"))
    assert _nonzero(counts) == EXPECTED["accumulate"]


def test_parsimony_csv_only_fallback_warns_about_terminal_losses(outputs, tmp_path, caplog):
    lone = tmp_path / "lone"
    lone.mkdir()
    shutil.copy(outputs / "parsimony" / "gd_loss.csv", lone / "gd_loss.csv")
    sptree = V.load_visualizer_species_tree(
        str(lone / "gd_loss.csv"), str(outputs / "parsimony" / "numed_sptree.nwk"))
    counts, used = V.get_node_event_counts(str(lone / "gd_loss.csv"), "parsimony")
    # Documented limitation: internal nodes only, the Y terminal loss is absent.
    assert used and _nonzero(counts) == {"S0": EXPECTED["parsimony"]["S0"]}
    caplog.set_level(logging.WARNING)
    V.visualizer_sptree(str(lone / "gd_loss.csv"), sptree, output_file=str(tmp_path / "p.pdf"))
    assert any("terminal branches are not shown" in r.getMessage() for r in caplog.records)


def test_no_warning_when_node_summary_present(outputs, tmp_path, caplog):
    caplog.set_level(logging.WARNING)
    csv = str(outputs / "parsimony" / "gd_loss.csv")
    sptree = V.load_visualizer_species_tree(csv, str(outputs / "parsimony" / "numed_sptree.nwk"))
    V.visualizer_sptree(csv, sptree, output_file=str(tmp_path / "p.pdf"))
    assert not any("terminal branches are not shown" in r.getMessage() for r in caplog.records)
