"""Mutation round 1 (5_revision/59_mutation_tests): hand cases for surviving mutants of watchdog round 1
(57_watchdog_r1, WD1-M1 .. WD1-M3) in phylotracer/__init__.py, gd_ils_check.py and GD_Loss_Tracker.py.

Every expected value is derived by hand from the rule stated in the docstring of the function under test
(derivation in the comment of each test), not copied from the code's output.
"""

import pytest
from ete3 import PhyloTree, Tree

from phylotracer import (
    annotate_gene_tree,
    calculate_deepvar,
    find_dup_node,
    infer_support_scale,
    num_sptree,
    num_tre_node,
)
from phylotracer.GD_Detector import _raw_model
from phylotracer.GD_Loss_Tracker import classify_copy_transition, identify_loss_detail
from phylotracer.gd_ils_check import _type_from_levels, classify_gd_ils_checked


# ----------------------------------------------------------------------------- __init__ (WD1-M1)

def test_infer_support_scale_support_between_1_and_2_means_percent_scale():
    # rule: any non-root internal support above 1 -> 0-100 scale. 1.5 > 1 -> 100.0 (M021: "> 2" gives 1.0)
    assert infer_support_scale(Tree("((A,B)1.5,(C,D)0.9);")) == 100.0
    # all supports <= 1 -> 0-1 scale
    assert infer_support_scale(Tree("((A,B)1,(C,D)0.9);")) == 1.0


def _annotated(gene_newick, sp_newick="((A,B),C);"):
    sp = PhyloTree(sp_newick)
    num_sptree(sp)
    gt = PhyloTree(gene_newick)
    num_tre_node(gt)
    annotate_gene_tree(gt, sp)
    return gt, sp


def test_find_dup_node_skips_a_duplication_node_without_species_mapping():
    # GD at LCA(A_1, A_2): both children hold A and B (overlap 2 >= dup_species_num 2), supports 100 >= 50.
    gt, sp = _annotated("(((A_1,B_1)100,(A_2,B_2)100)100,C_1);")
    gd = gt.get_common_ancestor("A_1", "A_2")
    assert find_dup_node(gt, sp, gd_support=50, dup_species_num=2) == [gd]
    # the code skips a node that carries no "map" feature; it must not raise (M001: "and" -> AttributeError)
    gd.del_feature("map")
    assert find_dup_node(gt, sp, gd_support=50, dup_species_num=2) == []


def test_calculate_deepvar_unrelated_nodes_is_depth_difference_to_lca():
    # ((A,B)X,C)R: depth below the LCA R in edges: A 2, C 1 -> |2 - 1| = 1; X 1, C 1 -> 0; A 2, B... LCA X: 1, 1 -> 0
    t = Tree("((A,B)X,C)R;", format=1)
    A, B, C, X = (t & "A"), (t & "B"), (t & "C"), (t & "X")
    assert calculate_deepvar(A, C) == 1      # M025 / M027 send this pair to the ancestor branch -> 2
    assert calculate_deepvar(C, A) == 1
    assert calculate_deepvar(X, C) == 0
    assert calculate_deepvar(A, B) == 0
    # descendant first: R is an ancestor of A; A lies 2 edges below R
    assert calculate_deepvar(A, t) == 2


@pytest.mark.xfail(strict=True, reason="R59-B1: calculate_deepvar(ancestor, descendant) counts one edge less "
                                       "than calculate_deepvar(descendant, ancestor) (ete3 topology_only "
                                       "distance is asymmetric); function unused in the package")
def test_calculate_deepvar_is_symmetric_for_ancestor_pairs():
    # docstring: |d(a, LCA) - d(b, LCA)|; for R ancestor of A, LCA = R -> |0 - 2| = 2 in both orders
    t = Tree("((A,B)X,C)R;", format=1)
    assert calculate_deepvar(t, t & "A") == 2


# ----------------------------------------------------------------------------- gd_ils_check (WD1-M2)

@pytest.mark.parametrize("levels,label", [
    ((2, 2), "AABB"), ((1, 2), "AXBB"), ((2, 1), "AABX"),
    ((1, 1), "Complex"), ((0, 2), "Complex"), ((2, 0), "Complex"), ((1, 0), "Complex"), ((0, 1), "Complex"),
    ((0, 0), "Complex"),
])
def test_type_from_levels_table(levels, label):
    # AXBB = one copy in lineage A AND two in B; AABX the mirror; everything else that is not AABB is Complex
    # (M047 "and" -> "or" turns (1,1), (1,0), (0,2) into AXBB)
    assert _type_from_levels(*levels) == label


def test_ils_check_ignores_outside_genes_when_both_lineages_keep_two_copies():
    # species tree ((A1,A2),(B1,B2)); GD d = ((A1_1,B1_1),(A1_2,B1_2)): each copy covers A and B -> raw AABB,
    # both lineages at level 2. A1_3 sits outside d. The outside-gene rule applies only to a lineage still
    # single-copy (level < 2), so the label stays AABB with no note (M050 "level <= 2" -> uncertain).
    sp = PhyloTree("((A1,A2),(B1,B2));")
    num_sptree(sp)
    gt = PhyloTree("(((A1_1,B1_1),(A1_2,B1_2)),A1_3);")
    num_tre_node(gt)
    annotate_gene_tree(gt, sp)
    d = gt.get_common_ancestor("A1_1", "A1_2")
    raw, la, lb = _raw_model(d, sp)
    assert raw == "AABB"
    assert classify_gd_ils_checked(d, raw, la, lb, [d]) == ("AABB", "-", [])


# ----------------------------------------------------------------------------- GD_Loss_Tracker (WD1-M3)

@pytest.mark.parametrize("prev,curr,label", [
    (2, 2, "NA"), (1, 2, "NA"), (2, 1, "2_1"), (2, 0, "2_0"), (1, 0, "1_0"),
    # outside the 0-2 states: a drop of two or more copies is 2_0, a drop of one is 2_1 (M054: ">= 3")
    (3, 1, "2_0"), (4, 2, "2_0"), (3, 2, "2_1"), (4, 1, "2_0"),
])
def test_classify_copy_transition_table(prev, curr, label):
    assert classify_copy_transition(prev, curr) == label


def test_identify_loss_detail_of_the_tracker_module():
    # GD_Loss_Tracker keeps its own copy of identify_loss_detail (GD_Loss_Visualizer has another one).
    # S4(2)->S3(2)->S1(1)->S0(0): drops at S1 (2->1) and S0 (1->0); the node is the one reached after the drop
    assert identify_loss_detail("S4(2)->S3(2)->S1(1)->S0(0)->X(0)") == [("S1", "2_1"), ("S0", "1_0")]
    assert identify_loss_detail("S4(2)->S0(0)") == [("S0", "2_0")]
    assert identify_loss_detail("S4(2)->S2(2)") == []
    assert identify_loss_detail("S4(2)") == []
    assert identify_loss_detail("") == []
