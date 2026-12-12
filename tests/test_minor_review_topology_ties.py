"""Minor review fix 1 (TreeTopology_Summarizer): with tied counts the PDF panel numbers and the
Topology_ID of the txt tables used different orders, and ties in the absolute table followed the
input list order. One sort key (more trees first, then the topology string) is now used everywhere."""

import itertools

import pytest
from ete3 import Tree

import phylotracer.TreeTopology_Summarizer as tts
from phylotracer.TreeTopology_Summarizer import write_absolute_summary

# two topologies with two trees each and topology strings of equal length
TREES = {"t1": "((A,B),C);", "t2": "((A,C),B);", "t3": "((A,B),C);", "t4": "((A,C),B);"}


def _trees(order):
    return [(name, Tree(TREES[name])) for name in order]


def _ids(path):
    return [line.split("\t")[2] for line in path.read_text().splitlines()[1:]]


def test_absolute_table_ties_do_not_depend_on_the_input_order(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    tables = set()
    for order in itertools.permutations(TREES):
        write_absolute_summary("topo", _trees(order), {}, None)
        # Topology_ID, Topology_num, Topology (Tree_IDs keep the input order within a row)
        rows = [line.split("\t")[:3] for line in (tmp_path / "absolute_topo.txt").read_text().splitlines()]
        tables.add(repr(rows))
    assert len(tables) == 1
    assert _ids(tmp_path / "absolute_topo.txt") == ["((A,B),C);", "((A,C),B);"]


class _Stop(Exception):
    pass


@pytest.mark.parametrize("order", [("t1", "t2", "t3", "t4"), ("t2", "t1", "t4", "t3")])
def test_pdf_panels_are_numbered_like_the_txt_table(tmp_path, monkeypatch, order):
    """The first rendered panel (Topology 0) must be the topology with Topology_ID 0."""
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr("tempfile.tempdir", str(tmp_path))
    for name in ("TreeStyle", "NodeStyle", "TextFace"):
        monkeypatch.setattr(tts, name, object())
    rendered = []

    def first_panel(tree_str):
        rendered.append(tree_str)
        raise _Stop

    monkeypatch.setattr(tts, "read_tree", first_panel)
    with pytest.raises(_Stop):
        write_absolute_summary("topo", _trees(order), {}, 2)
    write_absolute_summary("topo", _trees(order), {}, None)
    assert rendered == [_ids(tmp_path / "absolute_topo.txt")[0]]
