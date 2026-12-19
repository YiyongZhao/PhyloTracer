"""TreeTopology_Summarizer: absolute and relative tables on hand-checked trees, and the PDF panels.

Trees (species A-D, one gene per species unless stated):

    T1 ((A,B),(C,D))   T2 ((D,C),(B,A))  same rooted topology as T1
    T3 (((A,B),C),D)   T4 ((A,C),B)      T5 ((C,D),A)
    T6 (A_1,A_2)       one species: skipped and recorded
    T7 ((A_1,A_2),B)   not single-copy: skipped and recorded
    T8 (A,B,C)         root with three children: skipped and recorded

Absolute classes: {T1,T2}, {T3}, {T4}, {T5}.
Relative groups (same topology on the shared species): T5 restricted to
{A,C,D} is (A,(C,D)), as in T1 and T2, but not in T3 ((A,C),D) -> {T1,T2,T5};
T4 ((A,C),B) agrees with neither T1 nor T3 ((A,B),C) -> {T3}, {T4}.
"""


import pytest
from ete3 import Tree

import phylotracer.TreeTopology_Summarizer as tts
from phylotracer.TreeTopology_Summarizer import statistical_main, visualize_top_trees

from _cov_helpers import needs_qt, pdf_has_label, pdf_text, run, write_gf, write_imap
from _release_helpers import skipped_rows

TREES = {
    "T1": "((A_1:1,B_1:1):1,(C_1:1,D_1:1):1);",
    "T2": "((D_1:1,C_1:1):1,(B_1:1,A_1:1):1);",
    "T3": "(((A_1:1,B_1:1):1,C_1:1):1,D_1:1);",
    "T4": "((A_1:1,C_1:1):1,B_1:1);",
    "T5": "((C_1:1,D_1:1):1,A_1:1);",
    "T6": "(A_1:1,A_2:1);",
    "T7": "((A_1:1,A_2:1):1,B_1:1);",
    "T8": "(A_1:1,B_1:1,C_1:1);",
}
GENES = ["A_1", "A_2", "B_1", "C_1", "D_1"]


def _table(path):
    rows = [line.split("\t") for line in path.read_text().splitlines()]
    assert rows[0] == ["Topology_ID", "Topology_num", "Topology", "Tree_IDs"]
    return rows[1:]


def _same_topology(newick, expected):
    a, b = Tree(newick), Tree(expected)
    return set(a.get_leaf_names()) == set(b.get_leaf_names()) and a.robinson_foulds(b)[0] == 0


def _run(tmp_path, monkeypatch, *extra):
    gf = write_gf(tmp_path, TREES)
    imap = write_imap(tmp_path, GENES)
    code = run(monkeypatch, tmp_path, "TreeTopology_Summarizer", "--input_GF_list", gf,
               "--input_imap", imap, "--output_dir", "out", *extra)
    assert code == 0
    return tmp_path / "out"


@needs_qt
def test_absolute_and_relative_tables_and_skips(tmp_path, monkeypatch):
    out = _run(tmp_path, monkeypatch, "--visual_top", "2")

    absolute = _table(out / "absolute_topology.txt")
    assert [r[0] for r in absolute] == ["0", "1", "2", "3"]
    assert absolute[0][1:2] == ["2"] and sorted(absolute[0][3].split(",")) == ["T1", "T2"]
    assert _same_topology(absolute[0][2], "((A,B),(C,D));")
    # one-tree classes: the four-species tree first (longer topology string), then T4 and T5
    assert absolute[1][1] == "1" and absolute[1][3] == "T3"
    assert _same_topology(absolute[1][2], "(((A,B),C),D);")
    assert sorted(r[3] for r in absolute[2:]) == ["T4", "T5"]
    assert all(r[1] == "1" for r in absolute[1:])

    relative = _table(out / "relative_topology.txt")
    assert [r[1] for r in relative] == ["3", "1", "1"]
    assert relative[0][3] == "T1,T2,T5"
    # the representative of a group is its member with the most species
    assert _same_topology(relative[0][2], "((A,B),(C,D));")
    assert sorted(r[3] for r in relative[1:]) == ["T3", "T4"]

    listed = {i for r in absolute + relative for i in r[3].split(",")}
    assert listed == {"T1", "T2", "T3", "T4", "T5"}
    # since fix/smoke-bugs-20261212 the one-species and multi-copy trees are also listed
    assert sorted(r["tree_id"] for r in skipped_rows(out / "skipped_trees.tsv")) == ["T6", "T7", "T8"]

    # two panels per PDF (--visual_top 2), titled with the group size
    absolute_pdf = pdf_text(out / "merge_absolutely_top2.pdf")
    relative_pdf = pdf_text(out / "merge_relative_top2.pdf")
    assert pdf_has_label(absolute_pdf, "Topology 0 Gene trees: 2") and pdf_has_label(absolute_pdf, "Topology 1 Gene trees: 1")
    assert pdf_has_label(relative_pdf, "Topology 0 Gene trees: 3") and pdf_has_label(relative_pdf, "Topology 1 Gene trees: 1")
    assert not pdf_has_label(relative_pdf, "Topology 2")
    assert not pdf_has_label(absolute_pdf, "Topology 0 Gene trees: 3")


def test_tables_without_drawing(tmp_path, monkeypatch):
    """``top_n`` 0 writes the tables only (the command always draws at least one panel)."""
    gf = write_gf(tmp_path, TREES)
    from phylotracer import gene_id_transfer, read_and_return_dict

    imap = write_imap(tmp_path, GENES)
    gene2new, _, voucher2taxa, _ = gene_id_transfer(str(imap))
    tre_dic = read_and_return_dict(str(gf))
    monkeypatch.chdir(tmp_path)
    statistical_main(tre_dic, "topo", gene2new, voucher2taxa, 0)
    assert [r[1] for r in _table(tmp_path / "relative_topo.txt")] == ["3", "1", "1"]
    assert [r[1] for r in _table(tmp_path / "absolute_topo.txt")] == ["2", "1", "1", "1"]
    assert not list(tmp_path.glob("*.pdf"))


@needs_qt
def test_panels_merge_with_pypdf_when_pymupdf_is_missing(tmp_path, monkeypatch):
    monkeypatch.setattr(tts, "fitz", None)
    trees = {"((A,B),C);": [("x", None)] * 3, "((A,C),B);": [("y", None)]}
    out = tmp_path / "panels"  # no .pdf suffix: the suffix is added
    visualize_top_trees(trees, str(out), {}, top_n=5)
    text = pdf_text(tmp_path / "panels.pdf")
    assert pdf_has_label(text, "Topology 0 Gene trees: 3") and pdf_has_label(text, "Topology 1 Gene trees: 1")


@needs_qt
def test_missing_pdf_backends_raise_a_clear_error(tmp_path, monkeypatch):
    monkeypatch.setattr(tts, "fitz", None)
    monkeypatch.setattr(tts, "PdfReader", None)
    with pytest.raises(RuntimeError, match="install pymupdf or pypdf"):
        visualize_top_trees({"((A,B),C);": [("x", None)]}, str(tmp_path / "p.pdf"), {}, top_n=1)


def test_missing_ete3_drawing_classes_skip_the_figure(tmp_path, monkeypatch):
    monkeypatch.setattr(tts, "TreeStyle", None)
    visualize_top_trees({"((A,B),C);": [("x", None)]}, str(tmp_path / "p.pdf"), {}, top_n=1)
    assert not (tmp_path / "p.pdf").exists()


def test_visual_top_must_be_positive(tmp_path, monkeypatch):
    gf = write_gf(tmp_path, {"T1": TREES["T1"]})
    imap = write_imap(tmp_path, GENES)
    code = run(monkeypatch, tmp_path, "TreeTopology_Summarizer", "--input_GF_list", gf,
               "--input_imap", imap, "--visual_top", "0")
    assert code == 2
