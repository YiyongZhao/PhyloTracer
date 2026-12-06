"""Tree-level support scale handling (support_scale_mode="auto").

``judge_support`` converts every value <= 1 to percent, so a real 1 % bootstrap
and ete3's default root value 1.0 were both read as 100 %. The auto mode decides
the scale once per tree and takes the root's support from the root edge.
"""

import pytest
from ete3 import PhyloTree

from phylotracer import (
    annotate_gene_tree,
    find_dup_node,
    get_node_support,
    get_node_support_percent,
    infer_support_scale,
    judge_support,
    normalize_support_threshold,
    num_tre_node,
)


def _prep(gene_newick, sp_newick):
    gene_tree = PhyloTree(gene_newick, format=0)
    sp_tree = PhyloTree(sp_newick)
    num_tre_node(gene_tree)
    num_tre_node(sp_tree)
    annotate_gene_tree(gene_tree, sp_tree)
    return gene_tree, sp_tree


SP = "((A:1,B:1):1,(C:1,D:1):1);"


# ---------------------------------------------------------------- scale


def test_scale_is_percent_when_any_internal_value_above_one():
    t = PhyloTree("(((A_1,B_1)1,(C_1,D_1)95)95,E_1);")
    assert infer_support_scale(t) == 100.0


def test_scale_is_fraction_for_posterior_trees():
    t = PhyloTree("(((A_1,B_1)0.01,(C_1,D_1)0.95)0.95,E_1);")
    assert infer_support_scale(t) == 1.0


def test_scale_is_fraction_when_tree_has_no_supports():
    t = PhyloTree("(((A_1,B_1),(C_1,D_1)),E_1);")
    assert infer_support_scale(t) == 1.0


# ---------------------------------------------------------------- values


def test_one_percent_is_not_promoted_to_100_in_percent_tree():
    t = PhyloTree("(((A_1,B_1)1,(C_1,D_1)95)95,(E_1,F_1)95);")
    node = t.get_common_ancestor("A_1", "B_1")
    assert get_node_support_percent(node, infer_support_scale(t)) == 1
    # legacy helper keeps its historic behaviour for unmigrated callers
    assert judge_support(1, 50) is True


def test_fraction_tree_values_are_converted_to_percent():
    t = PhyloTree("(((A_1,B_1)0.83,(C_1,D_1)0.95)0.95,(E_1,F_1)0.95);")
    node = t.get_common_ancestor("A_1", "B_1")
    assert get_node_support_percent(node, infer_support_scale(t)) == pytest.approx(83)


def test_root_support_comes_from_root_edge_not_ete_default():
    # root carries no label (ete3 default 1.0); the rooted edge is stored on both children
    t = PhyloTree("((A_1,B_1)83,(C_1,D_1)83);")
    assert t.support == 1.0
    assert get_node_support(t, infer_support_scale(t)) == 83


def test_root_with_leaf_child_is_trivially_supported():
    t = PhyloTree("(E_1,((A_1,B_1)90,(C_1,D_1)90)1);")
    scale = infer_support_scale(t)
    assert get_node_support_percent(t, scale) == 100
    inner = t.get_children()[1]
    assert get_node_support_percent(inner, scale) == 100


def test_leaves_are_always_fully_supported():
    t = PhyloTree("((A_1,B_1)90,(C_1,D_1)90);")
    leaf = t & "A_1"
    assert get_node_support_percent(leaf, infer_support_scale(t)) == 100


def test_threshold_normalisation():
    assert normalize_support_threshold(0.5) == 50
    assert normalize_support_threshold(50) == 50
    assert normalize_support_threshold(1) == 1
    assert normalize_support_threshold(0) == 0


# ---------------------------------------------------------------- find_dup_node


def test_auto_mode_rejects_root_gd_when_root_edge_is_weak():
    # root GD: both children contain A and B; root edge support 30 < 50
    gt, sp = _prep("((A_1:1,B_1:1)30:1,(A_2:1,B_2:1)30:1);", SP)
    assert gt.support == 1.0
    assert find_dup_node(gt, sp, gd_support=50, support_scale_mode="legacy")  # old: 1.0 -> 100 %
    assert find_dup_node(gt, sp, gd_support=50, support_scale_mode="auto") == []


def test_auto_mode_keeps_root_gd_when_root_edge_is_strong():
    gt, sp = _prep("((A_1:1,B_1:1)83:1,(A_2:1,B_2:1)83:1);", SP)
    assert len(find_dup_node(gt, sp, gd_support=50, support_scale_mode="auto")) == 1


def test_auto_mode_rejects_internal_gd_with_one_percent_support():
    # the GD must not be a child of the root: both root children share the
    # root edge and get its (larger) support
    newick = "((((A_1:1,B_1:1)100:1,(A_2:1,B_2:1)100:1)1:1,(C_1:1,D_1:1)100:1)100:1,E_1:1);"
    gt, sp = _prep(newick, "(((A:1,B:1):1,(C:1,D:1):1):1,E:1);")
    legacy = find_dup_node(gt, sp, gd_support=50, support_scale_mode="legacy")
    auto = find_dup_node(gt, sp, gd_support=50, support_scale_mode="auto")
    assert len(legacy) == 1 and auto == []


def test_auto_mode_matches_legacy_on_unambiguous_supports():
    gt, sp = _prep("((A_1:1,B_1:1)80:1,(A_2:1,B_2:1)80:1)90;", SP)
    legacy = find_dup_node(gt, sp, gd_support=50, clade_support=50, support_scale_mode="legacy")
    auto = find_dup_node(gt, sp, gd_support=50, clade_support=50, support_scale_mode="auto")
    assert [n.name for n in legacy] == [n.name for n in auto]


def test_invalid_support_scale_mode_raises():
    gt, sp = _prep("((A_1:1,B_1:1)80:1,(A_2:1,B_2:1)80:1);", SP)
    with pytest.raises(ValueError):
        find_dup_node(gt, sp, support_scale_mode="bogus")
