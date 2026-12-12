"""
Tests for phylotracer.OrthoFilter_Mono module.
"""

import os
import sys
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

try:
    from ete3 import Tree
    HAS_ETE3 = True
except ImportError:
    HAS_ETE3 = False

from phylotracer.OrthoFilter_Mono import (
    build_leaf_annotations,
    compute_gene_tree_depths,
    compute_species_tree_depths,
    count_clade_leaves,
    rename_output_tre,
)


# =============================================
# build_leaf_annotations tests
# =============================================

@pytest.mark.skipif(not HAS_ETE3, reason="ete3 not installed")
class TestBuildLeafAnnotations:
    """Labels come from --input_taxa via a dict keyed by leaf; leaf names are never parsed for a label.

    Until 52_external_review_fixes the label was prefixed to the leaf name and read back up to the first
    "_", so "Clade_X" became "Clade" (and this file tested "A_B_C_D" -> clade "A" as expected).
    """

    def test_label_with_underscores_is_kept_whole(self):
        tree = Tree("((ABC_1,ABC_2),(DEF_1,GHI_1));")
        new2gene = {"ABC_1": "g1", "ABC_2": "g2", "DEF_1": "g3", "GHI_1": "g4"}
        taxa = {"g1": "Clade_X", "g2": "Clade_X", "g3": "A_B_C_D", "g4": "Clade_Y"}
        leaf_to_clade, leaf_to_voucher = build_leaf_annotations(tree, taxa, new2gene)
        assert leaf_to_clade == {"ABC_1": "Clade_X", "ABC_2": "Clade_X", "DEF_1": "A_B_C_D", "GHI_1": "Clade_Y"}
        assert leaf_to_voucher == {"ABC_1": "ABC", "ABC_2": "ABC", "DEF_1": "DEF", "GHI_1": "GHI"}

    def test_gene_without_label_is_unlabelled_not_its_voucher(self):
        tree = Tree("(ABC_1,DEF_1);")
        leaf_to_clade, _ = build_leaf_annotations(tree, {"g1": "X"}, {"ABC_1": "g1", "DEF_1": "g2"})
        assert leaf_to_clade == {"ABC_1": "X", "DEF_1": ""}

    def test_output_names_restored_from_renamed_ids(self):
        tree = Tree("(ABC_1,DEF_1);")
        rename_output_tre(tree, {"ABC_1": "gene_one_1", "DEF_1": "gene_two"})
        assert sorted(tree.get_leaf_names()) == ["gene_one_1", "gene_two"]


# =============================================
# compute_gene_tree_depths tests
# =============================================

@pytest.mark.skipif(not HAS_ETE3, reason="ete3 not installed")
class TestComputeGeneTreeDepths:
    def test_root_depth_zero(self):
        tree = Tree("((A,B),(C,D));")
        depths = compute_gene_tree_depths(tree)
        assert depths[tree] == 0

    def test_leaf_depth(self):
        tree = Tree("((A,B),(C,D));")
        depths = compute_gene_tree_depths(tree)
        leaf = tree & "A"
        assert depths[leaf] == 2

    def test_all_nodes_have_depths(self):
        tree = Tree("((A,B),(C,D));")
        depths = compute_gene_tree_depths(tree)
        for node in tree.traverse():
            assert node in depths


# =============================================
# compute_species_tree_depths tests
# =============================================

@pytest.mark.skipif(not HAS_ETE3, reason="ete3 not installed")
class TestComputeSpeciesTreeDepths:
    def test_root_depth_zero(self):
        st = Tree("((A,B),(C,D));")
        depths = compute_species_tree_depths(st)
        assert depths[st] == 0

    def test_consistent_with_gene_tree_depths(self):
        st = Tree("((A,B),(C,D));")
        depths = compute_species_tree_depths(st)
        leaf = st & "A"
        assert depths[leaf] == 2


# =============================================
# count_clade_leaves tests
# =============================================

@pytest.mark.skipif(not HAS_ETE3, reason="ete3 not installed")
class TestCountCladeLeaves:
    def test_all_target_clade(self):
        tree = Tree("((A,B),(C,D));")
        leaf_to_clade = {"A": "X", "B": "X", "C": "X", "D": "X"}
        target, total = count_clade_leaves(tree, leaf_to_clade, "X")
        assert target == 4
        assert total == 4

    def test_mixed_clades(self):
        tree = Tree("((A,B),(C,D));")
        leaf_to_clade = {"A": "X", "B": "Y", "C": "X", "D": "Y"}
        target, total = count_clade_leaves(tree, leaf_to_clade, "X")
        assert target == 2
        assert total == 4

    def test_no_target_clade(self):
        tree = Tree("((A,B),(C,D));")
        leaf_to_clade = {"A": "Y", "B": "Y", "C": "Y", "D": "Y"}
        target, total = count_clade_leaves(tree, leaf_to_clade, "X")
        assert target == 0
        assert total == 4

    def test_subtree_count(self):
        tree = Tree("((A,B),(C,D));")
        leaf_to_clade = {"A": "X", "B": "X", "C": "Y", "D": "Y"}
        left_child = tree.get_children()[0]
        target, total = count_clade_leaves(left_child, leaf_to_clade, "X")
        assert target == 2
        assert total == 2
