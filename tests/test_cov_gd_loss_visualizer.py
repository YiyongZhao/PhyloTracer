"""GD_Loss_Visualizer: drawn pie charts, legend, and labels for P2_2/P2_1/P2_0.

Uses the species tree ((((X,Y),V),(Z,W)),O), numbered S0=(X,Y), S1=((X,Y),V),
S2=(Z,W), S3=MRCA(V,Z), S4=root.
"""

import logging
import xml.etree.ElementTree as ET

import pytest
from ete3 import Tree
from test_gd_loss_cases import copy_legacy_results

from phylotracer.GD_Loss_Visualizer import (
    STATE_COLORS,
    STATE_ORDER,
    build_state_pie_spec,
    format_event_birth_summary,
    format_node_loss_breakdown,
    identify_loss_detail,
    normalize_visualizer_mode,
    parse_node_loss_events,
    parse_path_count_summary,
)

from _cov_helpers import example, figure_text, needs_qt, run, svg_texts

LEAVES = ["X", "Y", "V", "Z", "W", "O"]
NUMBERED_TREE = "((((X,Y)S0,V)S1,(Z,W)S2)S3,O)S4;\n"


def _write_new_tracker_bundle(work):
    """Create a tracker output bundle using the new P2_2/P2_1/P2_0 schema."""
    work.mkdir(parents=True, exist_ok=True)
    (work / "numed_sptree.nwk").write_text(NUMBERED_TREE, encoding="utf-8")
    (work / "gd_loss.csv").write_text(
        "\n".join([
            "Tree ID,GD ID,GD burst node,Species,Species final loss type,GD loss pattern,GD loss path",
            "F1,1,S3,X,2_0,S0:2_0,S3(2)->S1(2)->S0(0)->X(0)",
            "F1,1,S3,Y,2_0,S0:2_0,S3(2)->S1(2)->S0(0)->Y(0)",
            "F1,1,S3,V,2_2,S0:2_0,S3(2)->S1(2)->V(2)",
            "F2,2,S3,X,2_1,S0:2_1,S3(2)->S1(2)->S0(1)->X(1)",
            "F2,2,S3,Y,2_0,S0:2_1,S3(2)->S1(2)->S0(1)->Y(0)",
            "F2,2,S3,V,2_2,S0:2_1,S3(2)->S1(2)->V(2)",
            "F3,3,S2,Z,2_2,NA,S2(2)->Z(2)",
            "F3,3,S2,W,2_2,NA,S2(2)->W(2)",
        ]) + "\n",
        encoding="utf-8",
    )
    (work / "gd_loss_node_summary.tsv").write_text(
        "\n".join([
            "Node\tMode\tGD event count\tNode loss count\tP2_2\tP2_1\tP2_0",
            "S4\tparsimony\t0\t0\t0\t0\t0",
            "S3\tparsimony\t2\t0\t0\t0\t0",
            "S2\tparsimony\t1\t0\t2\t0\t0",
            "S1\tparsimony\t0\t0\t2\t0\t0",
            "S0\tparsimony\t0\t2\t0\t1\t1",
            "V\tparsimony\t0\t0\t2\t0\t0",
            "Z\tparsimony\t0\t0\t3\t0\t0",
            "W\tparsimony\t0\t0\t3\t0\t0",
            "Y\tparsimony\t0\t1\t0\t1\t0",
        ]) + "\n",
        encoding="utf-8",
    )
    (work / "gd_loss_events.tsv").write_text(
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
    return work


def _row_y(texts, name):
    return next(t["y"] for t in texts if t["text"] == name and t["fill"] == "#000000")


def _svg_pie_fills(svg_path):
    root = ET.parse(svg_path).getroot()
    fills = set()
    has_embedded_png = False
    for elem in root.iter():
        tag = elem.tag.rsplit("}", 1)[-1]
        if tag == "image":
            href = elem.get("href") or elem.get("{http://www.w3.org/1999/xlink}href") or ""
            if "image/png" in href:
                has_embedded_png = True
        fill = (elem.get("fill") or "").strip().lower()
        if fill:
            fills.add(fill)
        style = elem.get("style") or ""
        for part in style.split(";"):
            if part.strip().lower().startswith("fill:"):
                fills.add(part.split(":", 1)[1].strip().lower())
    return fills, has_embedded_png


@needs_qt
def test_new_summary_pie_legend_and_labels_drawn(tmp_path, monkeypatch):
    work = _write_new_tracker_bundle(tmp_path / "new_run")
    out = tmp_path / "figures_new"
    code = run(
        monkeypatch, tmp_path, "GD_Loss_Visualizer",
        "--gd_loss_result", work / "gd_loss.csv",
        "--input_sps_tree", work / "numed_sptree.nwk",
        "--output_dir", out,
    )
    assert code == 0
    raw_text = figure_text(out / "gd_loss_visualizer")
    svg_path = out / "gd_loss_visualizer.svg"
    texts = svg_texts(svg_path)
    pairs = {(t["text"], t["fill"]) for t in texts}

    for leaf in LEAVES:
        assert (leaf, "#000000") in pairs

    # GD births (blue): S3 and S2
    births = sorted(t["text"] for t in texts if "B=" in t["text"] and t["fill"] == "#0000ff" and t["text"][0] == "S")
    assert births == ["S2 B=1", "S3 B=2"]

    # New P22/21/20 breakdown and P=<loss> labels
    assert "P22/21/20=0/1/1" in raw_text
    assert "P22/21/20=2/0/0" in raw_text
    assert "P22/21/20=3/0/0" in raw_text
    assert "P22/21/20=0/1/0" in raw_text
    assert "P=2" in raw_text

    # Legend contains the 3 formal categories and no legacy categories
    assert "P2_2" in raw_text and "P2_1" in raw_text and "P2_0" in raw_text
    for forbidden in ("P1_0", "C1_0", "P20/21/10", "C20/21/10", "accumulate"):
        assert forbidden not in raw_text

    # Editable SVG contains pie/legend state colors and no embedded raster PNG
    fills, has_embedded_png = _svg_pie_fills(svg_path)
    assert not has_embedded_png
    for color in STATE_COLORS.values():
        assert color.lower() in fills

    # Node positions: S0's P=2 sits between X and Y; Y's label sits closer to Y than X
    by_text = {t["text"]: t for t in texts if t["fill"] == "#006400"}
    y_x, y_y = _row_y(texts, "X"), _row_y(texts, "Y")
    assert min(y_x, y_y) - 5 < by_text["P=2"]["y"] < max(y_x, y_y) + 5
    assert by_text["P22/21/20=0/1/1"]["y"] >= by_text["P=2"]["y"]
    assert abs(by_text["P22/21/20=0/1/0"]["y"] - y_y) < abs(by_text["P22/21/20=0/1/0"]["y"] - y_x)


@needs_qt
def test_legacy_output_stem_option_writes_png_svg_without_pdf(tmp_path, monkeypatch):
    work = _write_new_tracker_bundle(tmp_path / "stem_run")
    stem = tmp_path / "custom_stem"
    code = run(
        monkeypatch, tmp_path, "GD_Loss_Visualizer",
        "--gd_loss_result", work / "gd_loss.csv",
        "--input_sps_tree", work / "numed_sptree.nwk",
        "--output", stem,
    )
    assert code == 0
    text = figure_text(stem)
    assert "P2_2" in text and "P22/21/20=0/1/1" in text
    assert not (tmp_path / "custom_stem.pdf").exists()


@needs_qt
def test_unnumbered_species_tree_is_replaced_by_the_tracker_tree(tmp_path, monkeypatch, caplog):
    work = _write_new_tracker_bundle(tmp_path / "unnumbered")
    plain = tmp_path / "plain.nwk"
    plain.write_text("((((X,Y),V),(Z,W)),O);\n", encoding="utf-8")
    out = tmp_path / "figures_unnumbered"
    code = run(
        monkeypatch, tmp_path, "GD_Loss_Visualizer",
        "--gd_loss_result", work / "gd_loss.csv",
        "--input_sps_tree", plain,
        "--output_dir", out,
    )
    assert code == 0
    assert "using tracker-generated numbered tree" in caplog.text
    texts = svg_texts(out / "gd_loss_visualizer.svg")
    assert sorted(t["text"] for t in texts if "B=" in t["text"] and t["text"][0] == "S") == ["S2 B=1", "S3 B=2"]


@needs_qt
def test_csv_alone_gives_internal_losses_and_a_warning(tmp_path, monkeypatch, caplog):
    work = _write_new_tracker_bundle(tmp_path / "csv_only")
    (work / "gd_loss_node_summary.tsv").unlink()
    (work / "gd_loss_events.tsv").unlink()
    out = tmp_path / "figures_csv_only"
    caplog.set_level(logging.WARNING)
    code = run(
        monkeypatch, tmp_path, "GD_Loss_Visualizer",
        "--gd_loss_result", work / "gd_loss.csv",
        "--input_sps_tree", work / "numed_sptree.nwk",
        "--output_dir", out,
    )
    assert code == 0
    assert "losses on terminal branches" in caplog.text
    raw_text = figure_text(out / "gd_loss_visualizer")
    assert "P22/21/20=0/1/1" in raw_text
    assert "P22/21/20=0/1/0" not in raw_text


@needs_qt
def test_legacy_accumulate_table_warns_and_never_shows_accumulate_or_c1_0(tmp_path, monkeypatch, caplog):
    legacy = tmp_path / "legacy_acc"
    copy_legacy_results(legacy)
    out = tmp_path / "figures_legacy"
    caplog.set_level(logging.WARNING)
    code = run(
        monkeypatch, tmp_path, "GD_Loss_Visualizer",
        "--gd_loss_result", legacy / "gd_loss.csv",
        "--input_sps_tree", legacy / "numed_sptree.nwk",
        "--output_dir", out,
    )
    assert code == 0
    assert "legacy" in caplog.text.lower()
    raw_text = figure_text(out / "gd_loss_visualizer")
    assert "P22/21/20=0/2/2" in raw_text
    for forbidden in ("C=", "C20/21/10", "C1_0", "P1_0", "accumulate"):
        assert forbidden not in raw_text


@needs_qt
def test_example_tables_are_drawn_with_legacy_compatibility(tmp_path, monkeypatch, caplog):
    folder = example("12_GD_Loss_Tracker", "gd_loss_tracker", "parsimony")
    out = tmp_path / "figures_example"
    caplog.set_level(logging.WARNING)
    assert run(
        monkeypatch, tmp_path, "GD_Loss_Visualizer",
        "--gd_loss_result", f"{folder}/gd_loss.csv",
        "--input_sps_tree", f"{folder}/numed_sptree.nwk",
        "--output_dir", out,
    ) == 0
    text = figure_text(out / "gd_loss_visualizer")
    assert "P22/21/20" in text
    assert "P1_0" not in text
    assert "C1_0" not in text
    leaves = Tree(f"{folder}/numed_sptree.nwk", format=1).get_leaf_names()
    assert all(leaf in text for leaf in leaves)


# ---------------------------------------------------------------- parsing by hand

@pytest.mark.parametrize("mode, expected", [
    ("Accumulate ", "parsimony"), ("parsimony", "parsimony"), ("", "parsimony"), (None, "parsimony"),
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


def test_label_formats_and_pie_spec():
    assert format_event_birth_summary(3) == "B=3"
    assert format_node_loss_breakdown({"2_2": 5, "2_1": 2, "2_0": 1}) == "P22/21/20=5/2/1"
    spec = build_state_pie_spec({"2_2": 2, "2_1": 1, "2_0": 1})
    assert spec is not None
    percentages, colors = spec
    assert sum(percentages) == pytest.approx(100.0)
    assert percentages == [50.0, 25.0, 25.0]
    assert colors == [STATE_COLORS[s] for s in STATE_ORDER]
    assert build_state_pie_spec({"2_2": 0, "2_1": 0, "2_0": 0}) is None
