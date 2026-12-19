"""GD_Visualizer: parsing and counting of GD tables, and drawing on the species tree."""

from ete3 import Tree

from phylotracer.GD_Visualizer import (
    get_count_dic,
    gd_visualizer_main,
    mark_sptree,
    process_gd_result,
)

import pytest

from _cov_helpers import example, needs_qt, pdf_has_label, pdf_text, pie_fraction, run, svg_also, svg_items

TYPE_COLOURS = {"#1f77b4": "AABB", "#ff7f0e": "AXBB", "#2ca02c": "AABX", "#d62728": "Complex"}

HEADER = ("#tree_ID\tgd_id\tgd_support\tgene1\tgene2\tlevel\tspecies\tGD_dup_sps\tdup_ratio\t"
          "gd_type\tcomment\tgd_node\tsingle_copy_lineage\n")


def _row(tree, gd_id, level, gd_type, species="A"):
    return f"{tree}\t{gd_id}\t100\t{species}_1\t{species}_2\t{level}\t{species}\t2\t100.00%\t{gd_type}\t-\tN1\tNA\n"


def _gd_table(tmp_path):
    path = tmp_path / "gd_result_test.txt"
    path.write_text(
        HEADER
        # GD 1 at S1 has two gene-pair rows: it is one event
        + _row("F1", "1", "S1", "AABB", "A")
        + _row("F1", "1", "S1", "AABB", "B")
        + _row("F1", "2", "S1", "AXBB")
        # legacy label ABB is AXBB
        + _row("F2", "3", "S1", "ABB")
        + _row("F2", "4", "S0", "Complex")
        # too few columns: ignored
        + "F3\t5\t100\tA_1\n"
    )
    return path


def test_rows_are_parsed_and_legacy_labels_normalised(tmp_path):
    records = process_gd_result(str(_gd_table(tmp_path)))
    assert records == [
        ("1", "S1", "AABB"), ("1", "S1", "AABB"), ("2", "S1", "AXBB"),
        ("3", "S1", "AXBB"), ("4", "S0", "Complex"),
    ]


def test_each_gd_id_is_counted_once_per_node():
    counts = get_count_dic([
        ("1", "S1", "AABB"), ("1", "S1", "AABB"), ("2", "S1", "AXBB"),
        ("3", "S1", "AXBB"), ("4", "S0", "Complex"),
        # the same GD ID at another node is another event
        ("1", "S0", "AABB"),
    ])
    assert counts == {"S1": {"AABB": 1, "AXBB": 2}, "S0": {"Complex": 1, "AABB": 1}}


def test_empty_table_gives_no_counts(tmp_path):
    path = tmp_path / "gd.txt"
    path.write_text(HEADER)
    assert get_count_dic(process_gd_result(str(path))) == {}


@needs_qt
def test_species_tree_is_drawn_with_node_totals_and_present_types_only(tmp_path):
    sptree = Tree("((A:1,B:1)S1:1,C:1)S0;", format=1)
    taxa = {"A": "Alpha", "B": "Beta"}
    out = tmp_path / "gd.pdf"
    counts = {"S1": {"AABB": 1, "AXBB": 2}, "S0": {"Complex": 4}}
    mark_sptree(sptree, counts, taxa, output_pdf=str(out))
    text = pdf_text(out)
    # leaves are labelled with the taxa names; C has no taxa name and keeps its own
    for label in ("Alpha", "Beta", "C", "S0", "S1"):
        assert pdf_has_label(text, label)
    # totals per node (red numbers): 3 at S1, 4 at S0
    tokens = text.split()
    assert "3" in tokens and "4" in tokens
    # the legend lists only the GD types that occur
    for gd_type in ("AABB", "AXBB", "Complex"):
        assert pdf_has_label(text, gd_type)
    assert not pdf_has_label(text, "AABX")
    # the input tree keeps its leaf names
    assert sorted(sptree.get_leaf_names()) == ["A", "B", "C"]


@needs_qt
def test_default_output_is_named_after_the_gd_table(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    table = _gd_table(tmp_path)
    gd_visualizer_main(Tree("((A:1,B:1)S1:1,C:1)S0;", format=1), str(table), {})
    text = pdf_text(tmp_path / "gd_result_test.pdf")
    assert pdf_has_label(text, "AXBB") and pdf_has_label(text, "Complex")


@needs_qt
def test_command_draws_the_example_tables(tmp_path, monkeypatch):
    for mode in ("relaxed", "strict"):
        out = tmp_path / f"{mode}.pdf"
        code = run(
            monkeypatch, tmp_path, "GD_Visualizer",
            "--input_sps_tree", example("11_GD_Visualizer", "numed_sptree.nwk"),
            "--gd_result", example("11_GD_Visualizer", f"gd_result_{mode}.txt"),
            "--input_imap", example("11_GD_Visualizer", "gene2sps.imap"),
            "--output", out,
        )
        assert code == 0
        text = pdf_text(out)
        assert pdf_has_label(text, "GD") and pdf_has_label(text, "S28") and pdf_has_label(text, "ARH")


def test_command_with_a_missing_gd_table_stops_with_an_input_error(tmp_path, monkeypatch):
    code = run(
        monkeypatch, tmp_path, "GD_Visualizer",
        "--input_sps_tree", example("11_GD_Visualizer", "numed_sptree.nwk"),
        "--gd_result", tmp_path / "missing.txt",
        "--input_imap", example("11_GD_Visualizer", "gene2sps.imap"),
        "--output", tmp_path / "x.pdf",
    )
    assert code != 0
    assert not (tmp_path / "x.pdf").exists()


# ---------------------------------------------------------------- drawn content (SVG)

def node_marks(svg):
    """``{internal node id: (red total, {GD type: pie share})}`` read from the drawing.

    An internal node is drawn as a blue id (branch-bottom, column 0), the red total
    above it at the same x (branch-top) and the pie to the right on the total's line.
    """
    items = svg_items(svg)
    texts = [i for i in items if i["kind"] == "text"]
    wedges = [i for i in items if i["kind"] == "path" and i["fill"] in TYPE_COLOURS]
    marks = {}
    for node in (t for t in texts if t["fill"] == "#0000ff" and t["text"].startswith("S")):
        above = [t for t in texts if t["fill"] == "#ff0000" and abs(t["x"] - node["x"]) < 0.5
                 and 0 < node["y"] - t["y"] < 60 and t["text"].isdigit()]
        if not above:
            marks[node["text"]] = (None, {})
            continue
        total = max(above, key=lambda t: t["y"])
        pie = [w for w in wedges if w["x"] > total["x"] and abs(w["y"] - total["y"]) < 15]
        shares = {TYPE_COLOURS[w["fill"]]: pie_fraction(w["d"]) for w in pie}
        marks[node["text"]] = (int(total["text"]), {k: v for k, v in shares.items() if v > 0})
    return marks


@needs_qt
def test_node_totals_and_pie_shares_match_the_table(tmp_path, monkeypatch):
    svg_also(monkeypatch)
    sptree = Tree("(((A:1,B:1)S2:1,C:1)S1:1,D:1)S0;", format=1)
    counts = {"S1": {"AABB": 1, "AXBB": 2}, "S0": {"Complex": 4}, "S2": {"AABX": 1, "AABB": 3}}
    mark_sptree(sptree, counts, {}, output_pdf=str(tmp_path / "gd.pdf"))
    marks = node_marks(tmp_path / "gd.svg")
    assert set(marks) == {"S0", "S1", "S2"}
    assert marks["S0"][0] == 4 and marks["S0"][1] == pytest.approx({"Complex": 1.0}, abs=0.002)
    assert marks["S1"][0] == 3 and marks["S1"][1] == pytest.approx({"AABB": 1 / 3, "AXBB": 2 / 3}, abs=0.002)
    assert marks["S2"][0] == 4 and marks["S2"][1] == pytest.approx({"AABB": 0.75, "AABX": 0.25}, abs=0.002)
    # legend: one coloured circle per type that occurs
    circles = sorted(TYPE_COLOURS[i["fill"]] for i in svg_items(tmp_path / "gd.svg") if i["kind"] == "circle")
    assert circles == ["AABB", "AABX", "AXBB", "Complex"]


@needs_qt
def test_gd_detector_output_is_drawn_at_the_three_gd_nodes(tmp_path, monkeypatch):
    """End to end: a gene tree with three GDs, GD_Detector, then GD_Visualizer.

    GD1 at S(A,B,C,D), GD2 at S(A,B) and GD3 at S(C,D), each with both copies in
    both child lineages (AABB).
    """
    svg_also(monkeypatch)
    copy1 = "(((A_1:1,B_1:1)90:1,(A_3:1,B_3:1)90:1)95:1,(C_1:1,D_1:1)90:1)95:1"
    copy2 = "((A_2:1,B_2:1)90:1,((C_2:1,D_2:1)90:1,(C_4:1,D_4:1)90:1)95:1)95:1"
    tree = "((" + copy1 + "," + copy2 + ")99:1,E_1:3);"
    (tmp_path / "t.nwk").write_text(tree + "\n")
    (tmp_path / "gf.txt").write_text(f"T\t{tmp_path / 't.nwk'}\n")
    genes = sorted(Tree(tree).get_leaf_names())
    (tmp_path / "imap").write_text("".join(f"{g}\t{g[0]}\n" for g in genes))
    (tmp_path / "sp.nwk").write_text("(((A,B),(C,D)),E);\n")
    assert run(monkeypatch, tmp_path, "GD_Detector", "--input_GF_list", "gf.txt", "--input_imap", "imap",
               "--input_sps_tree", "sp.nwk", "--output_dir", "gd") == 0
    numbered = Tree(str(tmp_path / "gd" / "numed_sptree.nwk"), format=1)
    node_of = {frozenset(n.get_leaf_names()): n.name for n in numbered.traverse() if not n.is_leaf()}
    expected = {node_of[frozenset("ABCD")], node_of[frozenset("AB")], node_of[frozenset("CD")]}
    assert run(monkeypatch, tmp_path, "GD_Visualizer", "--input_sps_tree", tmp_path / "gd" / "numed_sptree.nwk",
               "--gd_result", tmp_path / "gd" / "gd_result_relaxed.txt", "--input_imap", "imap",
               "--output", tmp_path / "gd.pdf") == 0
    marks = node_marks(tmp_path / "gd.svg")
    drawn = {node: total for node, (total, _) in marks.items() if total}
    assert drawn == {node: 1 for node in expected}
    for node in expected:
        assert marks[node][1] == pytest.approx({"AABB": 1.0}, abs=0.002)


# Fixed 2026-12-12 (was a strict xfail): GD events whose level is not a node of the species tree
# were dropped without a message, so an unnumbered species tree gave a figure with no GD at all.
def test_gd_levels_missing_from_the_species_tree_are_reported(tmp_path, monkeypatch, caplog):
    table = _gd_table(tmp_path)
    (tmp_path / "sp.nwk").write_text("((A,B),C);\n")  # not numbered: no S0/S1 nodes
    (tmp_path / "imap").write_text("A_1\tA\n")
    code = run(monkeypatch, tmp_path, "GD_Visualizer", "--input_sps_tree", "sp.nwk", "--gd_result", table,
               "--input_imap", "imap", "--output", tmp_path / "gd.pdf")
    assert code != 0 or ("S1" in caplog.text and "S0" in caplog.text)


def test_unnumbered_species_tree_stops_with_an_input_error_naming_the_levels(tmp_path, monkeypatch, caplog):
    table = _gd_table(tmp_path)
    (tmp_path / "sp.nwk").write_text("((A,B),C);\n")
    (tmp_path / "imap").write_text("A_1\tA\n")
    code = run(monkeypatch, tmp_path, "GD_Visualizer", "--input_sps_tree", "sp.nwk", "--gd_result", table,
               "--input_imap", "imap", "--output", tmp_path / "gd.pdf")
    assert code == 2
    # 4 events: GD 1, 2, 3 at S1 and GD 4 at S0
    assert "4 GD events at 2 levels are not nodes of --input_sps_tree (S0, S1)" in caplog.text
    assert "numed_sptree.nwk" in caplog.text
    assert not (tmp_path / "gd.pdf").exists()


def test_numbered_tree_missing_one_level_stops_and_names_only_that_level(tmp_path, monkeypatch, caplog):
    table = _gd_table(tmp_path)
    (tmp_path / "sp.nwk").write_text("((A:1,B:1)S1:1,C:1)Sx;\n")   # S0 is not a node name
    (tmp_path / "imap").write_text("A_1\tA\n")
    code = run(monkeypatch, tmp_path, "GD_Visualizer", "--input_sps_tree", "sp.nwk", "--gd_result", table,
               "--input_imap", "imap", "--output", tmp_path / "gd.pdf")
    assert code == 2
    assert "1 GD events at 1 levels are not nodes of --input_sps_tree (S0)" in caplog.text
    assert not (tmp_path / "gd.pdf").exists()


def test_level_check_passes_when_every_level_is_a_node():
    from phylotracer.GD_Visualizer import check_levels_in_species_tree
    tree = Tree("((A:1,B:1)S0:1,C:1)S1;", format=1)
    check_levels_in_species_tree(tree, {"S0": {"AABB": 1}, "S1": {"Complex": 2}, "A": {"AABB": 1}})


def test_pdf_label_boundaries():
    assert pdf_has_label("S 1\nC o m p l e x", "S1")
    assert pdf_has_label("Topology\t0\tG ene\ttrees:\t2", "Topology 0 Gene trees: 2")
    assert pdf_has_label("T opology\t2", "Topology 2")
    for other in ("S10", "S 1 0", "S\n1", "XS1", "S2"):
        assert not pdf_has_label(other, "S1")
    assert not pdf_has_label("C o m p l x", "Complex")
    assert not pdf_has_label("AABB AXBB", "Complex")
    assert not pdf_has_label("Topology 0 Gene trees: 23", "Topology 0 Gene trees: 2")
    assert not pdf_has_label("Topology 0 Gene trees: 3", "Topology 0 Gene trees: 2")
