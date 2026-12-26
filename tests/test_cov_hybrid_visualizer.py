"""Hybrid_Visualizer: HyDe table parsing and summaries by hand, and leaf/node figures.

Hand-made HyDe table on the species tree (((A,B),C),(D,E)):

    hybrid B, parents A/C: gamma 0.3 (p 0.001) and, reported as C,B,A, 0.6 (p 0.002)
                           -> pooled as A-B-C: gamma 0.3 and 0.4, mean 0.35, p mean 0.0015
    hybrid C, parents A/D: gamma 0.5
    hybrid D, parents A/B: gamma 0.2
    hybrid E, parents Y/Z: species not in the tree
    rejected: gamma 1.2, p nan, Z = 99999.9, gamma "nan", short line
"""

import math
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from ete3 import Tree

import phylotracer.Hybrid_Visualizer as hv
from phylotracer import num_tre_node
from phylotracer.Hybrid_Visualizer import (
    _all_nan,
    _average_dataframes,
    calculate_gamma,
    calculate_pvalue,
    calculate_three_tup,
    from_summary_get_hyb_to_date,
    get_hybrid_dic,
    parse_hyde_out,
)

from _cov_helpers import example, figure_text, needs_qt, png_shape, run

SPTREE = "(((A:1,B:1):1,C:1):1,(D:1,E:1):1);"
HEADER = "Outgroup\tP1\tHybrid\tP2\tZscore\tPvalue\tGamma\n"
ROWS = [
    ("O", "A", "B", "C", 3.0, 0.001, 0.3),
    ("O", "C", "B", "A", 2.5, 0.002, 0.6),
    ("O", "A", "C", "D", 4.0, 0.01, 0.5),
    ("O", "A", "D", "B", 2.0, 0.02, 0.2),
    ("O", "Y", "E", "Z", 2.0, 0.02, 0.4),
    ("O", "A", "B", "D", 2.0, 0.02, 1.2),
    ("O", "A", "B", "D", 2.0, "nan", 0.4),
    ("O", "A", "B", "D", 99999.9, 0.0, 0.4),
    ("O", "A", "B", "D", 2.0, 0.01, "nan"),
]


@pytest.fixture(autouse=True)
def small_figures(monkeypatch):
    """Draw at low resolution to keep the tests fast.

    Node heat maps are 30 x 30 inches at 300 dpi (9000 px squared) and tree panels 3200 px
    high; at full size one node figure takes about 20 s. What the tests check (files, cell
    texts, colours, placeholders) does not depend on the resolution.
    """
    import ete3

    original_save = hv.plt.savefig

    def savefig(*args, **kwargs):
        kwargs["dpi"] = 20
        return original_save(*args, **kwargs)

    original_render = ete3.TreeNode.render

    def render(self, file_name, *args, **kwargs):
        if "h" in kwargs:
            kwargs["h"] = min(kwargs["h"], 300)
        return original_render(self, file_name, *args, **kwargs)

    monkeypatch.setattr(hv.plt, "savefig", savefig)
    monkeypatch.setattr(ete3.TreeNode, "render", render)


def _hyde(tmp_path, rows=ROWS, header=HEADER, name="hyde_filtered_out.txt"):
    path = tmp_path / name
    path.write_text(header + "".join("\t".join(map(str, r)) + "\n" for r in rows) + "A\tB\n")
    return str(path)


def test_records_are_filtered_and_parents_put_in_name_order(tmp_path):
    records = parse_hyde_out(_hyde(tmp_path))
    assert [r[:4] for r in records] == [
        ["A", "B", "C", "0.001"], ["A", "B", "C", "0.002"], ["A", "C", "D", "0.01"],
        ["A", "D", "B", "0.02"], ["Y", "E", "Z", "0.02"],
    ]
    # the reversed record C,B,A is stored as A,B,C with gamma 1 - 0.6
    assert [float(r[4]) for r in records] == pytest.approx([0.3, 0.4, 0.5, 0.2, 0.4])


def test_table_without_outgroup_column(tmp_path):
    rows = [(p1, h, p2, z, p, g) for _, p1, h, p2, z, p, g in ROWS[:4]]
    records = parse_hyde_out(_hyde(tmp_path, rows, header="P1\tHybrid\tP2\tZscore\tPvalue\tGamma\n"))
    assert [r[:3] for r in records] == [["A", "B", "C"], ["A", "B", "C"], ["A", "C", "D"], ["A", "D", "B"]]


def test_unfiltered_table_name_gives_a_warning(tmp_path, caplog):
    parse_hyde_out(_hyde(tmp_path, name="hyde_out.txt"))
    assert "without the significance filter" in caplog.text


def test_triples_are_grouped_by_key_and_by_hybrid(tmp_path):
    summary = calculate_three_tup(parse_hyde_out(_hyde(tmp_path)))
    # keys are (P1, Hybrid, P2) tuples
    assert {k: len(v) for k, v in summary.items()} == {
        ("A", "B", "C"): 2, ("A", "C", "D"): 1, ("A", "D", "B"): 1, ("Y", "E", "Z"): 1}
    assert get_hybrid_dic(summary) == {"B": [("A", "B", "C")], "C": [("A", "C", "D")], "D": [("A", "D", "B")],
                                       "E": [("Y", "E", "Z")]}


def test_means_skip_nan_and_minus_infinity():
    rows = [["A", "B", "C", "0.1", "0.2"], ["A", "B", "C", "0.3", "0.6"],
            ["A", "B", "C", "nan", "nan"], ["A", "B", "C", "-inf", "-inf"]]
    assert calculate_gamma(rows) == pytest.approx(0.4)
    assert calculate_pvalue(rows) == pytest.approx(0.2)
    assert calculate_gamma([]) == 0.0 and calculate_pvalue([]) == 0.0


def test_hybrid_matrices_hold_count_mean_gamma_and_mean_p(tmp_path):
    summary = calculate_three_tup(parse_hyde_out(_hyde(tmp_path)))
    leaves = ["A", "B", "C", "D", "E"]
    tup, gamma, pvalue = from_summary_get_hyb_to_date(summary, [("A", "B", "C")], leaves)
    assert tup.loc["A", "C"] == 2 and gamma.loc["A", "C"] == 0.35
    assert pvalue.loc["A", "C"] == pytest.approx(0.0015)
    assert int(tup.notna().sum().sum()) == 1


def test_dataframe_helpers():
    a = pd.DataFrame([[1.0, np.nan]], columns=["x", "y"])
    b = pd.DataFrame([[3.0, 2.0]], columns=["x", "y"])
    mean = _average_dataframes([a, b])
    # missing values count as 0 in the sum
    assert mean.loc[0, "x"] == 2.0 and mean.loc[0, "y"] == 1.0
    assert _average_dataframes([]) is None
    assert _all_nan(None) and _all_nan(pd.DataFrame()) and _all_nan(pd.DataFrame([[np.nan]]))
    assert not _all_nan(a)


def _placeholder_spy(monkeypatch):
    messages = []
    original = hv.save_placeholder_heatmap

    def spy(filename, message):
        messages.append(message)
        return original(filename, message)

    monkeypatch.setattr(hv, "save_placeholder_heatmap", spy)
    return messages


@needs_qt
def test_leaf_mode_draws_one_figure_per_hybrid(tmp_path, monkeypatch):
    messages = _placeholder_spy(monkeypatch)
    (tmp_path / "sp.nwk").write_text(SPTREE + "\n")
    hyde = _hyde(tmp_path)
    assert run(monkeypatch, tmp_path, "Hybrid_Visualizer", "--hyde_out", hyde, "--input_sps_tree", "sp.nwk",
               "--output_dir", "out") == 0
    out = tmp_path / "out"
    assert sorted(p.name for p in out.glob("*.png")) == ["B.png", "C.png", "D.png", "E.png"]
    assert sorted(p.name for p in out.glob("*.svg")) == ["B.svg", "C.svg", "D.svg", "E.svg"]
    for name in "BCDE":
        figure_text(out / name)
        svg_raw = (out / f"{name}.svg").read_text(encoding="utf-8")
        assert "<image" not in svg_raw and "base64" not in svg_raw
    # E's parents are not in the species tree: its panel is a placeholder
    assert messages == ["No valid HyDe summaries for hybrid E"]
    # intermediate images are removed
    assert not list(out.glob("*_hotmap.*")) and not list(out.glob("*_img_faces.*"))


@needs_qt
def test_node_mode_draws_one_figure_per_internal_node(tmp_path, monkeypatch):
    messages = _placeholder_spy(monkeypatch)
    (tmp_path / "sp.nwk").write_text(SPTREE + "\n")
    hyde = _hyde(tmp_path)
    assert run(monkeypatch, tmp_path, "Hybrid_Visualizer", "--hyde_out", hyde, "--input_sps_tree", "sp.nwk",
               "--node", "--output_dir", "out") == 0
    # postorder names: (A,B) N0, ((A,B),C) N1, (D,E) N2, root N3 (not drawn)
    names = [n.name for n in num_tre_node(Tree(SPTREE)).traverse("postorder") if not n.is_leaf()]
    assert names == ["N0", "N1", "N2", "N3"]
    out = tmp_path / "out"
    assert sorted(p.name for p in out.glob("*.png")) == ["N0.png", "N1.png", "N2.png"]
    assert sorted(p.name for p in out.glob("*.svg")) == ["N0.svg", "N1.svg", "N2.svg"]
    for name in ("N0", "N1", "N2"):
        figure_text(out / name)
        svg_raw = (out / f"{name}.svg").read_text(encoding="utf-8")
        assert "<image" not in svg_raw and "base64" not in svg_raw
    # N0 (A,B) and N1 (A,B,C): every pair of their hybrids has the parent A inside the clade;
    # N2 (D,E): hybrid D with parents A and B, both outside -> a real heat map
    assert sorted(messages) == ["No parent pairs outside node N0", "No parent pairs outside node N1"]


@needs_qt
def test_node_without_hybrids_gets_a_placeholder(tmp_path, monkeypatch):
    messages = _placeholder_spy(monkeypatch)
    (tmp_path / "sp.nwk").write_text("((A:1,B:1):1,(C:1,D:1):1);\n")
    hyde = _hyde(tmp_path, rows=[("O", "C", "A", "D", 3.0, 0.001, 0.3)])
    assert run(monkeypatch, tmp_path, "Hybrid_Visualizer", "--hyde_out", hyde, "--input_sps_tree", "sp.nwk",
               "--node", "--output_dir", "out") == 0
    # (A,B) is N0: hybrid A, parents C and D outside -> heat map; (C,D) is N1: no hybrid inside
    assert messages == ["No valid HyDe summaries for node N1"]


@needs_qt
def test_command_draws_the_example(tmp_path, monkeypatch):
    out = tmp_path / "out"
    assert run(monkeypatch, tmp_path, "Hybrid_Visualizer", "--hyde_out", example("16_Hybrid_Visualizer", "hyde_out.txt"),
               "--input_sps_tree", example("16_Hybrid_Visualizer", "sptree.nwk"), "--output_dir", out) == 0
    reference = sorted(p.name for p in Path(example("16_Hybrid_Visualizer", "hybrid_visualizer")).glob("*.png"))
    assert sorted(p.name for p in out.glob("*.png")) == reference == ["ard.png", "ari.png"]
    height, width = png_shape(out / "ard.png")[:2]
    assert math.isclose(height / width, 1.0, rel_tol=0.5)


@needs_qt
def test_species_names_with_hyphens(tmp_path, monkeypatch):
    """Species names are joined with '-' into triple keys; a hyphen inside a name must not break drawing."""
    (tmp_path / "sp.nwk").write_text("(((Ar-a:1,Ar-b:1):1,Ar-c:1):1,Ar-d:1);\n")
    hyde = _hyde(tmp_path, rows=[("Ar-d", "Ar-a", "Ar-b", "Ar-c", 3.0, 0.001, 0.3)])
    code = run(monkeypatch, tmp_path, "Hybrid_Visualizer", "--hyde_out", hyde, "--input_sps_tree", "sp.nwk",
               "--output_dir", "out")
    assert code == 0
    assert sorted(p.name for p in (tmp_path / "out").glob("*.png")) == ["Ar-b.png"]


def test_triples_whose_joined_names_coincide_stay_apart(tmp_path):
    # ('A-B', 'C', 'D') and ('A', 'B-C', 'D') both join to 'A-B-C-D': they are different hypotheses
    rows = [("O", "A-B", "C", "D", 3.0, 0.001, 0.3), ("O", "A", "B-C", "D", 3.0, 0.002, 0.6)]
    summary = calculate_three_tup(parse_hyde_out(_hyde(tmp_path, rows=rows)))
    assert {k: len(v) for k, v in summary.items()} == {("A-B", "C", "D"): 1, ("A", "B-C", "D"): 1}
    assert get_hybrid_dic(summary) == {"C": [("A-B", "C", "D")], "B-C": [("A", "B-C", "D")]}
    tup, gamma, _ = from_summary_get_hyb_to_date(summary, [("A", "B-C", "D")], ["A", "B-C", "D"])
    assert tup.loc["A", "D"] == 1 and gamma.loc["A", "D"] == 0.6


@needs_qt
def test_hyphenated_names_in_node_mode(tmp_path, monkeypatch):
    (tmp_path / "sp.nwk").write_text("(((Ar-a:1,Ar-b:1):1,Ar-c:1):1,(Ar-d:1,Ar-e:1):1);\n")
    hyde = _hyde(tmp_path, rows=[("Ar-e", "Ar-d", "Ar-b", "Ar-a", 3.0, 0.001, 0.3)])
    assert run(monkeypatch, tmp_path, "Hybrid_Visualizer", "--hyde_out", hyde, "--input_sps_tree", "sp.nwk",
               "--node", "--output_dir", "out") == 0
    assert sorted(p.name for p in (tmp_path / "out").glob("*.png")) == ["N0.png", "N1.png", "N2.png"]


# ---------------------------------------------------------------- drawn content

def _heatmap_spy(monkeypatch):
    """Record the cell texts of every heat map: ``{figure prefix: {(row, col): [texts]}}``.

    Cell (row r, column c) is drawn around x = c + 0.5, y = r + 0.5 (rows and
    columns in species-tree leaf order).
    """
    drawn = {}
    original = hv.plt.savefig

    def savefig(filename, *args, **kwargs):
        name = str(filename)
        if name.endswith("_hotmap.png"):
            cells = {}
            for ax in hv.plt.gcf().axes:
                for text in ax.texts:
                    x, y = text.get_position()
                    cells.setdefault((int(y), int(x)), []).append(text.get_text())
            drawn[os.path.basename(name)[: -len("_hotmap.png")]] = cells
        return original(filename, *args, **kwargs)

    monkeypatch.setattr(hv.plt, "savefig", savefig)
    return drawn


LEAF = {name: i for i, name in enumerate("ABCDE")}


def _svg_group_texts(svg_path, group_id):
    """Return ``[(text, fill_lower)]`` for every ``<text>`` inside ``<g id=group_id>``."""
    import xml.etree.ElementTree as ET

    root = ET.parse(str(svg_path)).getroot()
    target = next((el for el in root.iter() if el.get("id") == group_id), None)
    assert target is not None, f"missing SVG group {group_id!r} in {svg_path}"
    items = []

    def walk(elem, inherited_fill):
        fill = elem.get("fill") or inherited_fill
        if elem.tag.endswith("text"):
            text = "".join(elem.itertext())
            if text.strip():
                items.append((text.strip(), (fill or "").lower()))
        for child in elem:
            walk(child, fill)

    walk(target, None)
    return items


@needs_qt
def test_leaf_heat_maps_show_the_pooled_count_and_mean_gamma(tmp_path, monkeypatch):
    drawn = _heatmap_spy(monkeypatch)
    (tmp_path / "sp.nwk").write_text(SPTREE + "\n")
    assert run(monkeypatch, tmp_path, "Hybrid_Visualizer", "--hyde_out", _hyde(tmp_path), "--input_sps_tree",
               "sp.nwk", "--output_dir", "out") == 0
    # hybrid B: parents A (row) and C (column), 2 records, mean gamma (0.3 + 0.4) / 2
    assert drawn["B"] == {(LEAF["A"], LEAF["C"]): ["2", "0.350"]}
    assert drawn["C"] == {(LEAF["A"], LEAF["D"]): ["1", "0.500"]}
    assert drawn["D"] == {(LEAF["A"], LEAF["B"]): ["1", "0.200"]}
    # E's parents are not in the species tree: the panel holds only the placeholder message
    assert [t for texts in drawn["E"].values() for t in texts] == ["No valid HyDe summaries for hybrid E"]
    # the vector SVG tree panel shows the hybrid in red, every other species in black
    for hybrid in "BCD":
        svg_path = tmp_path / "out" / f"{hybrid}.svg"
        leaves = dict(_svg_group_texts(svg_path, "tree_left"))
        assert leaves == {name: ("#ff0000" if name == hybrid else "#000000") for name in "ABCDE"}
        heatmap_texts = {t for t, _ in _svg_group_texts(svg_path, "heatmap")}
        assert {"B": "0.350", "C": "0.500", "D": "0.200"}[hybrid] in heatmap_texts
    placeholder_texts = [t for t, _ in _svg_group_texts(tmp_path / "out" / "E.svg", "heatmap")]
    assert "No valid HyDe summaries for hybrid E" in " ".join(placeholder_texts)


@needs_qt
def test_node_heat_map_shows_pairs_outside_the_clade_with_the_row_parent_share(tmp_path, monkeypatch):
    drawn = _heatmap_spy(monkeypatch)
    (tmp_path / "sp.nwk").write_text(SPTREE + "\n")
    assert run(monkeypatch, tmp_path, "Hybrid_Visualizer", "--hyde_out", _hyde(tmp_path), "--input_sps_tree",
               "sp.nwk", "--node", "--output_dir", "out") == 0
    # N2 = (D,E): hybrid D, parents A and B. The lower triangle cell is row B, column A, and
    # gamma is given as the share of the row parent: 1 - 0.2 (the record is A,D,B with gamma 0.2)
    cells = {key: [t for t in texts if t] for key, texts in drawn["N2"].items()}
    cells = {key: texts for key, texts in cells.items() if texts}
    assert cells == {(LEAF["B"], LEAF["A"]): ["1", "0.800"]}
    # vector SVG tree panel: the clade of N2 in red, its label in blue
    svg_path = tmp_path / "out" / "N2.svg"
    texts = _svg_group_texts(svg_path, "tree_left")
    leaves = {text: fill for text, fill in texts if text in set("ABCDE")}
    assert leaves == {"A": "#000000", "B": "#000000", "C": "#000000", "D": "#ff0000", "E": "#ff0000"}
    assert ("N2", "#0000ff") in set(texts)
    assert "0.800" in {t for t, _ in _svg_group_texts(svg_path, "heatmap")}
