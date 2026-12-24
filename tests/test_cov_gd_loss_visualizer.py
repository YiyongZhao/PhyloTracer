"""GD_Loss_Visualizer: the drawn labels must match hand-counted GD births and losses.

Uses the hand-built families of test_audit_gd_loss_cases on the species tree
((((X,Y),V),(Z,W)),O), numbered S0 = (X,Y), S1 = ((X,Y),V), S2 = (Z,W),
S3 = MRCA of V and Z, S4 = root:

    GD births: F1 and F2 at S3, F3 at S2           -> "S3 B=2", "S2 B=1"
    parsimony losses: S0 2_0 = 1 (F1), 2_1 = 1 (F2); Y 1_0 = 1 (F2, terminal)
                                                    -> S0 "P=2", "P20/21/10=1/1/0"; Y "P=1", "P20/21/10=0/0/1"
    accumulate: S0 2_0 = 2, 2_1 = 2; Y 1_0 = 1      -> S0 "C=4", "C20/21/10=2/2/0"; Y "C=1", "C20/21/10=0/0/1"
"""

import shutil

import pytest
from ete3 import Tree
from test_audit_gd_loss_cases import _run, copy_legacy_results

from phylotracer.GD_Loss_Visualizer import (
    format_event_birth_summary,
    format_node_loss_breakdown,
    identify_loss_detail,
    normalize_visualizer_mode,
    parse_node_loss_events,
    parse_path_count_summary,
)

from _cov_helpers import example, needs_qt, pdf_text, run, svg_also, svg_texts

LEAVES = ["X", "Y", "V", "Z", "W", "O"]
EXPECTED = {
    "parsimony": ("P", "#006400", {"S0": ("P=2", "P20/21/10=1/1/0"), "Y": ("P=1", "P20/21/10=0/0/1")}),
    "accumulate": ("C", "#ff8c00", {"S0": ("C=4", "C20/21/10=2/2/0"), "Y": ("C=1", "C20/21/10=0/0/1")}),
}


@pytest.fixture(scope="module")
def tracker(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("lossvis_cov")
    _run(tmp, "parsimony", "--node_count_mode", "parsimony")
    copy_legacy_results(tmp / "accumulate")
    return tmp


def _draw(tracker, mode, tmp_path, monkeypatch, species_tree=None, files=("gd_loss.csv", "gd_loss_node_summary.tsv",
                                                                           "gd_loss_events.tsv", "numed_sptree.nwk")):
    work = tmp_path / mode
    work.mkdir()
    for name in files:
        shutil.copy(tracker / mode / name, work / name)
    svg_also(monkeypatch)
    out = tmp_path / f"{mode}.pdf"
    code = run(monkeypatch, tmp_path, "GD_Loss_Visualizer", "--gd_loss_result", work / "gd_loss.csv",
               "--input_sps_tree", species_tree or (work / "numed_sptree.nwk"), "--output", out)
    assert code == 0
    pdf_text(out)
    return svg_texts(tmp_path / f"{mode}.svg")


def _row_y(texts, name):
    return next(t["y"] for t in texts if t["text"] == name and t["fill"] == "#000000")


@needs_qt
@pytest.mark.parametrize("mode", ["parsimony", "accumulate"])
def test_births_and_losses_drawn_match_the_hand_counts(tracker, tmp_path, monkeypatch, mode):
    label, colour, losses = EXPECTED[mode]
    texts = _draw(tracker, mode, tmp_path, monkeypatch)
    pairs = {(t["text"], t["fill"]) for t in texts}
    for leaf in LEAVES:
        assert (leaf, "#000000") in pairs
    # GD births (blue): only S3 and S2
    births = sorted(t["text"] for t in texts if "B=" in t["text"] and t["fill"] == "#0000ff" and t["text"][0] == "S")
    assert births == ["S2 B=1", "S3 B=2"]
    # loss labels: exactly the hand-counted ones, in the mode colour
    drawn = sorted(t["text"] for t in texts if t["fill"] == colour and t["text"].startswith(label)
                   and not t["text"].startswith(f"{label}20/21/10: "))
    assert drawn == sorted(x for pair in losses.values() for x in pair)
    by_text = {t["text"]: t for t in texts if t["fill"] == colour}
    # the S0 labels sit under the branch of S0, between its leaves X and Y; the Y labels on Y's row
    y_x, y_y = _row_y(texts, "X"), _row_y(texts, "Y")
    s0_total, y_total = losses["S0"][0], losses["Y"][0]
    assert min(y_x, y_y) - 5 < by_text[s0_total]["y"] < max(y_x, y_y) + 5
    assert abs(by_text[y_total]["y"] - y_y) < abs(by_text[y_total]["y"] - y_x)
    # legend in the mode colour
    assert any(t["text"].startswith(f"  {label}: ") for t in texts if t["fill"] == colour)


@needs_qt
def test_unnumbered_species_tree_is_replaced_by_the_tracker_tree(tracker, tmp_path, monkeypatch, caplog):
    (tmp_path / "plain.nwk").write_text("((((X,Y),V),(Z,W)),O);\n")
    texts = _draw(tracker, "parsimony", tmp_path, monkeypatch, species_tree=tmp_path / "plain.nwk")
    assert "using tracker-generated numbered tree" in caplog.text
    assert sorted(t["text"] for t in texts if "B=" in t["text"] and t["text"][0] == "S") == ["S2 B=1", "S3 B=2"]


@needs_qt
def test_csv_alone_gives_internal_losses_and_a_warning(tracker, tmp_path, monkeypatch, caplog):
    texts = _draw(tracker, "parsimony", tmp_path, monkeypatch, files=("gd_loss.csv", "numed_sptree.nwk"))
    assert "losses on terminal branches are not shown" in caplog.text
    drawn = sorted(t["text"] for t in texts if t["fill"] == "#006400" and t["text"].startswith("P")
                   and not t["text"].startswith("P20/21/10: "))
    # the terminal Y loss cannot be recovered from gd_loss.csv alone
    assert drawn == ["P20/21/10=1/1/0", "P=2"]


@needs_qt
def test_example_tables_are_drawn(tmp_path, monkeypatch, tracker):
    for mode in ("parsimony", "accumulate"):
        folder = (example("12_GD_Loss_Tracker", "gd_loss_tracker", mode)
                  if mode == "parsimony" else tracker / mode)
        out = tmp_path / f"{mode}.pdf"
        assert run(monkeypatch, tmp_path, "GD_Loss_Visualizer", "--gd_loss_result", f"{folder}/gd_loss.csv",
                   "--input_sps_tree", f"{folder}/numed_sptree.nwk", "--output", out) == 0
        text = pdf_text(out)
        assert ("P20/21/10" if mode == "parsimony" else "C20/21/10") in text
        leaves = Tree(f"{folder}/numed_sptree.nwk", format=1).get_leaf_names()
        assert all(leaf in text for leaf in leaves)


# ---------------------------------------------------------------- parsing by hand

@pytest.mark.parametrize("mode, expected", [
    ("Accumulate ", "accumulate"), ("parsimony", "parsimony"), ("", "parsimony"), (None, "parsimony"),
    ("other", "parsimony"),
])
def test_mode_names(mode, expected):
    assert normalize_visualizer_mode(mode) == expected


def test_path_count_summary_keeps_node_events_and_known_types():
    parsed = parse_path_count_summary("S0:2-0; S1:2_1; Y:1-0; S2:3_0; 2_1; junk")
    assert parsed == {"node_events": "S0|2_0;S1|2_1;Y|1_0", "types": "2_0;2_1;1_0;2_1"}
    assert parse_path_count_summary("NA") == {"node_events": "NA", "types": "NA"}
    assert parse_path_count_summary("") == {"node_events": "NA", "types": "NA"}


def test_node_loss_events():
    assert parse_node_loss_events("S0|2_0; Y|1-0;bad;S1|3_3") == [("S0", "2_0"), ("Y", "1_0")]
    assert parse_node_loss_events("NA") == []


def test_loss_transitions_along_a_path():
    assert identify_loss_detail("S4(2)->S3(2)->S1(1)->S0(0)->X(0)") == [("S1", "2_1"), ("S0", "1_0")]
    assert identify_loss_detail("S4(2)->S0(0)") == [("S0", "2_0")]
    assert identify_loss_detail("S4(2)") == []


def test_label_formats():
    assert format_event_birth_summary(3) == "B=3"
    assert format_node_loss_breakdown({"2_0": 1, "1_0": 4}, "P") == "P20/21/10=1/0/4"
