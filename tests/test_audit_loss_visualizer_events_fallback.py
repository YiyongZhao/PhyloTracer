"""GD_Loss_Visualizer without gd_loss_node_summary.tsv (audit round 2).

Without the node summary the visualizer fell back to 'GD loss pattern' in
gd_loss.csv, which lists internal nodes only, so terminal-branch losses
disappeared (with a warning). gd_loss_events.tsv from the same Tracker run holds
the same assignments, terminal branches included; the visualizer now rebuilds
the counts from it. Expected counts are the hand counts of
test_audit_loss_visualizer_counts plus a check against the bundled example.
"""

import logging
import os
import shutil

import pytest
from test_audit_gd_loss_cases import _run, copy_legacy_results
from test_audit_loss_visualizer_counts import EXPECTED, _nonzero

from phylotracer import GD_Loss_Visualizer as V

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
EXAMPLE = os.path.join(REPO_ROOT, "example_data", "12_GD_Loss_Tracker", "gd_loss_tracker")


@pytest.fixture(scope="module")
def outputs(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("lossvis_ev")
    _run(tmp, "parsimony", "--node_count_mode", "parsimony")
    copy_legacy_results(tmp / "accumulate")
    return tmp


@pytest.mark.parametrize("mode", ["parsimony", "accumulate"])
def test_events_table_gives_the_hand_counts(outputs, mode):
    counts, resolved, used = V.load_loss_events_counts(str(outputs / mode / "gd_loss_events.tsv"), None)
    assert used and resolved == mode
    assert _nonzero(counts) == EXPECTED[mode]


@pytest.mark.parametrize("mode", ["parsimony", "accumulate"])
def test_events_table_equals_node_summary_on_example(mode, outputs):
    directory = EXAMPLE if mode == "parsimony" else outputs
    ev, m1, u1 = V.load_loss_events_counts(os.path.join(directory, mode, "gd_loss_events.tsv"), mode)
    ns, m2, u2 = V.load_node_summary_counts(os.path.join(directory, mode, "gd_loss_node_summary.tsv"), mode)
    assert u1 and u2 and m1 == m2 == mode
    assert _nonzero(ev) == _nonzero(ns)


def test_visualizer_uses_events_when_node_summary_is_missing(outputs, tmp_path, caplog):
    lone = tmp_path / "lone"
    lone.mkdir()
    for name in ("gd_loss.csv", "gd_loss_events.tsv"):
        shutil.copy(outputs / "parsimony" / name, lone / name)
    sptree = V.load_visualizer_species_tree(
        str(lone / "gd_loss.csv"), str(outputs / "parsimony" / "numed_sptree.nwk"))
    caplog.set_level(logging.INFO)
    V.visualizer_sptree(str(lone / "gd_loss.csv"), sptree, output_file=str(tmp_path / "p.pdf"))
    msgs = [r.getMessage() for r in caplog.records]
    assert not any("terminal branches are not shown" in m for m in msgs)
    assert any("Node-loss source:" in m and "gd_loss_events.tsv [loss events]" in m for m in msgs)
