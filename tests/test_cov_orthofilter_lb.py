"""OrthoFilter_LB in process on a hand-checked tree, both decision modes, the figure and error paths.

Tree ((A_1:1,B_1:1):1,(C_1:1,D_1:30):1): root-to-tip distances 2, 2, 2, 31, mean 9.25.

    D_1: RRBR = (31 - 9.25) / 9.25 = 2.351..., SRBR against its sister leaf C_1 = (31 - 2) / 2 = 14.5
    A_1, B_1, C_1: RRBR < 0, SRBR <= 0

Defaults (RRBR >= 5 OR SRBR >= 2.5) remove D_1; "and" keeps it unless --rrbr_cutoff <= 2.35.
After D_1 is removed the three remaining tips are all at distance 2: nothing else goes.
"""

import csv

import pytest
from ete3 import Tree

import phylotracer.OrthoFilter_LB as lb

from _cov_helpers import figure_text, needs_qt, run, svg_texts, write_gf, write_imap
from _release_helpers import skipped_rows

TREE = "((A_1:1,B_1:1):1,(C_1:1,D_1:30):1);"
GENES = ["A_1", "B_1", "C_1", "D_1"]


def _lb(monkeypatch, tmp_path, trees=None, *extra):
    gf = write_gf(tmp_path, trees or {"F1": TREE})
    imap = write_imap(tmp_path, GENES)
    return run(monkeypatch, tmp_path, "OrthoFilter_LB", "--input_GF_list", gf, "--input_imap", imap,
               "--output_dir", "out", *extra)


def _result(tmp_path, name="F1"):
    kept = set(Tree(str(tmp_path / "out" / "pruned_tree" / f"{name}.nwk")).get_leaf_names())
    rows = list(csv.DictReader(open(tmp_path / "out" / "delete_gene" / f"{name}.delete_gene.tsv"), delimiter="\t"))
    return kept, rows


@pytest.mark.parametrize("extra, removed", [
    ((), {"D_1"}),
    (("--lb_mode", "and"), set()),
    (("--lb_mode", "and", "--rrbr_cutoff", "2.3"), {"D_1"}),
    (("--srbr_cutoff", "15"), set()),
    (("--srbr_cutoff", "15", "--rrbr_cutoff", "2.3"), {"D_1"}),
])
def test_decision_modes_and_cutoffs(tmp_path, monkeypatch, extra, removed):
    assert _lb(monkeypatch, tmp_path, None, *extra) == 0
    kept, rows = _result(tmp_path)
    assert set(GENES) - kept == removed
    assert [r["gene"] for r in rows] == sorted(removed)
    if removed:
        assert float(rows[0]["root_relative_branch_ratio"]) == pytest.approx(21.75 / 9.25)
        assert float(rows[0]["sister_relative_branch_ratio"]) == pytest.approx(14.5)
        # the kept branch lengths are preserved: C_1 is still 2 from the root
        t = Tree(str(tmp_path / "out" / "pruned_tree" / "F1.nwk"))
        assert t.get_distance("C_1") == pytest.approx(2.0)


def test_tree_without_branch_lengths_is_skipped(tmp_path, monkeypatch):
    assert _lb(monkeypatch, tmp_path, {"F1": TREE, "F2": "((A_1,B_1),(C_1,D_1));"}) == 0
    rows = skipped_rows(tmp_path / "out" / "skipped_trees.tsv")
    assert [(r["tree_id"], r["category"]) for r in rows] == [("F2", "no_branch_lengths")]
    assert not (tmp_path / "out" / "pruned_tree" / "F2.nwk").exists()
    assert _result(tmp_path)[0] == {"A_1", "B_1", "C_1"}


def test_unexpected_error_in_one_tree(tmp_path, monkeypatch):
    original = lb.remove_long_branches

    def flaky(tree, *args):
        if args[4] == "F2":
            raise RuntimeError("boom")
        return original(tree, *args)

    monkeypatch.setattr(lb, "remove_long_branches", flaky)
    trees = {"F1": TREE, "F2": TREE}
    assert _lb(monkeypatch, tmp_path, trees) == 1
    (tmp_path / "out").rename(tmp_path / "strict_run")
    assert _lb(monkeypatch, tmp_path, trees, "--skip_trees_with_errors") == 0
    rows = skipped_rows(tmp_path / "out" / "skipped_trees.tsv")
    assert [r["tree_id"] for r in rows] == ["F2"] and "boom" in rows[0]["reason"]
    assert not (tmp_path / "out" / "delete_gene" / "F2.delete_gene.tsv").exists()
    assert _result(tmp_path)[0] == {"A_1", "B_1", "C_1"}


@needs_qt
def test_visual_shows_the_long_branch_gene_before_but_not_after(tmp_path, monkeypatch):
    import xml.etree.ElementTree as ET

    assert _lb(monkeypatch, tmp_path, None, "--visual") == 0
    out = tmp_path / "out"
    text = figure_text(out / "visual" / "F1")
    assert "F1_before" in text and "F1_after" in text
    assert not (out / "F1_before.png").exists() and not (out / "F1_after.png").exists()
    assert not (out / "F1_before.svg").exists() and not (out / "F1_after.svg").exists()
    root = ET.parse(str(out / "visual" / "F1.svg")).getroot()
    panels = [el for el in root if el.tag.endswith("g")]
    assert len(panels) == 2
    before_svg = tmp_path / "panel_before.svg"
    after_svg = tmp_path / "panel_after.svg"
    before_svg.write_text(ET.tostring(panels[0], encoding="unicode"), encoding="utf-8")
    after_svg.write_text(ET.tostring(panels[1], encoding="unicode"), encoding="utf-8")
    before = {t["text"]: t["fill"] for t in svg_texts(before_svg)}
    after = {t["text"]: t["fill"] for t in svg_texts(after_svg)}
    assert set(GENES) <= set(before)
    assert "D_1" not in after and {"A_1", "B_1", "C_1"} <= set(after)
    # gene labels in the colour of their species
    for gene in GENES:
        assert before[gene] == lb.stable_color_for_label(gene[0])
