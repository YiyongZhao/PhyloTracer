"""Follow-ups from the independent review of the fixes (2026-12-05)."""

import os
import subprocess
import sys

import pytest
from ete3 import PhyloTree, Tree

from phylotracer import get_node_support, infer_support_scale, read_phylo_tree, read_tree

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))


def _cli(cwd, *args):
    return subprocess.run([sys.executable, "-m", "phylotracer.Phylo_Tracer", *args], cwd=cwd,
                          env=dict(os.environ, PYTHONPATH=REPO, PYTHONHASHSEED="0"), capture_output=True, text=True)


def test_root_support_uses_the_labelled_root_child():
    # external rooting tools often label only one side of the root edge
    t = PhyloTree("((A_1,B_1)95,(C_1,D_1));")
    assert get_node_support(t, infer_support_scale(t)) == 95


def test_unrooting_keeps_a_label_that_sat_on_the_removed_root_child():
    import phylotracer.Phylo_Rooter as PR
    t = Tree("((A_1:1,B_1:1)95:0.5,(C_1:1,D_1:1):0.5);")
    u = PR._unroot_keep_lengths(t)
    internal = [n for n in u.traverse() if not n.is_leaf() and not n.is_root()]
    assert [n.support for n in internal] == [95]


def test_fallback_reads_plain_and_partial_multi_value_labels(tmp_path):
    p = tmp_path / "t.nwk"
    p.write_text("(((A_1,B_1)97,(C_1,D_1)88.5/95)/90,E_1);\n")
    t = read_tree(str(p))
    sup = sorted(n.support for n in t.traverse() if not n.is_leaf() and not n.is_root())
    assert sup == [88.5, 90, 97]


def test_unlabelled_node_in_a_percent_tree_is_not_treated_as_fully_supported():
    # documented decision: ete3's default 1.0 on an unlabelled node of a 0-100 tree reads as 1 %
    t = PhyloTree("(((A_1,B_1)90,(C_1,D_1)),E_1);")
    node = t.get_common_ancestor("C_1", "D_1")
    assert get_node_support(node, infer_support_scale(t)) == 1.0


def test_deep_criterion_does_not_depend_on_child_order_when_sides_are_equal():
    import phylotracer.Phylo_Rooter as PR
    from phylotracer import num_sptree
    # equal-size sides mapping to species-tree nodes of different depth
    sp = PhyloTree("((A,B),((C,D),(E,F)));"); num_sptree(sp)
    a = PhyloTree("((A_1,B_1),(C_1,D_1));")
    b = PhyloTree("((C_1,D_1),(A_1,B_1));")
    assert PR.calculate_tree_statistics(a, sp)[0] == PR.calculate_tree_statistics(b, sp)[0]


def _write(tmp_path, newick):
    (tmp_path / "t.nwk").write_text(newick + "\n")
    (tmp_path / "gf.txt").write_text(f"t\t{tmp_path / 't.nwk'}\n")
    leaves = Tree(newick, format=1).get_leaf_names()
    (tmp_path / "imap").write_text("".join(f"{g}\t{g.split('_')[0]}\n" for g in leaves))
    (tmp_path / "sp.nwk").write_text("((A,B),C);\n")


def test_gd_loss_tracker_reads_iqtree_dual_labels(tmp_path):
    _write(tmp_path, "(((A_1:1,B_1:1)90/99:1,(A_2:1,B_2:1)85/97:1)88/96:1,C_1:1);")
    p = _cli(tmp_path, "GD_Loss_Tracker", "--input_GF_list", "gf.txt", "--input_imap", "imap",
             "--input_sps_tree", "sp.nwk", "--output_dir", "out")
    assert p.returncode == 0, p.stderr[-1500:]
    assert "GD node" in (tmp_path / "out" / "gd_loss.csv").read_text()


def test_gd_detector_accepts_fractional_cutoffs(tmp_path):
    _write(tmp_path, "(((A_1:1,B_1:1)0.9:1,(A_2:1,B_2:1)0.9:1)0.9:1,C_1:1);")
    p = _cli(tmp_path, "GD_Detector", "--input_GF_list", "gf.txt", "--input_imap", "imap",
             "--input_sps_tree", "sp.nwk", "--gd_support", "0.5", "--subclade_support", "0.5", "--output_dir", "out")
    assert p.returncode == 0, p.stderr[-1500:]
    assert len((tmp_path / "out" / "gd_result_relaxed.txt").read_text().splitlines()) > 1


def test_root_selection_ignores_nan_scores():
    import phylotracer.Phylo_Rooter as PR
    C = PR._candidate_from_leaf_names
    assert PR._select_best_candidate([float("nan"), 0.3], [C("outgroup", ["a"]), C("TipDev", ["b"])]) == 1
    assert PR._select_best_candidate([float("nan")], [C("outgroup", ["a"])]) == 0
