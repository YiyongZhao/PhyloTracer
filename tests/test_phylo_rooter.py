"""
Tests for phylotracer.Phylo_Rooter module.
"""

import os
import sys
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

try:
    from ete3 import Tree, PhyloTree
    HAS_ETE3 = True
except ImportError:
    HAS_ETE3 = False

from phylotracer.Phylo_Rooter import (
    get_species_map_and_depth,
    get_species_tree_basal_set,
    get_dynamic_basal_set,
    annotate_mapped_depths,
)


# =============================================
# get_species_map_and_depth tests
# =============================================

@pytest.mark.skipif(not HAS_ETE3, reason="ete3 not installed")
class TestGetSpeciesMapAndDepth:
    def test_root_has_depth_zero(self):
        st = Tree("((A,B),(C,D));")
        depths = get_species_map_and_depth(st)
        assert depths[st] == 0

    def test_leaves_have_depth_two(self):
        st = Tree("((A,B),(C,D));")
        depths = get_species_map_and_depth(st)
        leaf_a = st & "A"
        assert depths[leaf_a] == 2

    def test_internal_node_depth(self):
        st = Tree("((A,B),(C,D));")
        depths = get_species_map_and_depth(st)
        # Internal nodes at depth 1
        for child in st.get_children():
            assert depths[child] == 1

    def test_all_nodes_have_depth(self):
        st = Tree("((A,B),(C,D));")
        depths = get_species_map_and_depth(st)
        for node in st.traverse():
            assert node in depths

    def test_asymmetric_tree(self):
        st = Tree("(A,(B,(C,D)));")
        depths = get_species_map_and_depth(st)
        leaf_d = st & "D"
        assert depths[leaf_d] == 3


# =============================================
# get_species_tree_basal_set tests
# =============================================

@pytest.mark.skipif(not HAS_ETE3, reason="ete3 not installed")
class TestGetSpeciesTreeBasalSet:
    def test_returns_smaller_clade(self):
        st = Tree("((A,B,C),(D,E));")
        basal = get_species_tree_basal_set(st)
        assert basal == {"D", "E"}

    def test_balanced_tree(self):
        st = Tree("((A,B),(C,D));")
        basal = get_species_tree_basal_set(st)
        # Both clades have 2 leaves; either is valid
        assert len(basal) == 2

    def test_single_child_returns_all(self):
        st = Tree("(A);")
        basal = get_species_tree_basal_set(st)
        assert "A" in basal

    def test_asymmetric_returns_singleton(self):
        st = Tree("(A,(B,(C,D)));")
        basal = get_species_tree_basal_set(st)
        assert basal == {"A"}


# =============================================
# get_dynamic_basal_set tests
# =============================================

@pytest.mark.skipif(not HAS_ETE3, reason="ete3 not installed")
class TestGetDynamicBasalSet:
    def test_all_species_present(self):
        st = Tree("((A,B),(C,D));")
        gene_sps = {"A", "B", "C", "D"}
        basal = get_dynamic_basal_set(gene_sps, st)
        # Should return one of the root clades
        assert len(basal) > 0
        assert basal.issubset(gene_sps)

    def test_species_only_in_one_clade(self):
        st = Tree("((A,B),(C,D));")
        gene_sps = {"A", "B"}  # only in left clade
        basal = get_dynamic_basal_set(gene_sps, st)
        # Should recurse into the left clade
        assert basal.issubset({"A", "B"})

    def test_empty_species_set(self):
        st = Tree("((A,B),(C,D));")
        basal = get_dynamic_basal_set(set(), st)
        assert basal == set()

    def test_leaf_species_tree(self):
        st = Tree("A;")
        basal = get_dynamic_basal_set({"A"}, st)
        assert basal == {"A"}


# =============================================
# annotate_mapped_depths tests
# =============================================

@pytest.mark.skipif(not HAS_ETE3, reason="ete3 not installed")
class TestAnnotateMappedDepths:
    def test_leaves_get_mapped_depth(self):
        gt = Tree("((A_1,B_1),(C_1,D_1));")
        st = Tree("((A,B),(C,D));")
        result = annotate_mapped_depths(gt, st)
        for leaf in result.iter_leaves():
            assert hasattr(leaf, "mapped_depth")

    def test_none_gene_tree_returned(self):
        st = Tree("((A,B),(C,D));")
        assert annotate_mapped_depths(None, st) is None

    def test_none_species_tree_returned(self):
        gt = Tree("((A_1,B_1),(C_1,D_1));")
        result = annotate_mapped_depths(gt, None)
        assert result is gt

    def test_internal_nodes_get_mapped_depth(self):
        gt = Tree("((A_1,B_1),(C_1,D_1));")
        st = Tree("((A,B),(C,D));")
        result = annotate_mapped_depths(gt, st)
        for node in result.traverse():
            assert hasattr(node, "mapped_depth")

    def test_mapped_depth_root_is_zero(self):
        gt = Tree("((A_1,B_1),(C_1,D_1));")
        st = Tree("((A,B),(C,D));")
        result = annotate_mapped_depths(gt, st)
        # Root maps to root of species tree => depth 0
        assert result.mapped_depth == 0


# =============================================
# Outgroup handling, user step list of 2026-12-12 (steps 2-5)
# =============================================

from _release_helpers import cli as _cli, write_inputs as _write_inputs  # noqa: E402

_SP5 = "(((A,B),(C,D)),E);"
# Single-copy outgroup E. The composite score roots this tree at the duplication node
# above (A_1, B_1, B_2, C_1, C_2), i.e. on the branch with E_1 and D_1 on one side.
_GD_WINS = ("((E_1:1.04,D_1:0.46):0.26,((C_1:0.09,(B_1:0.36,A_1:1.42):0.08):1.23,"
            "(C_2:0.34,B_2:1.45):1.64):1.8);")
_SP10 = "(O1,(O2,(((A,B),(C,D)),((E,F),(G,H)))));"
# SimPhy family (rooter benchmark 2026-12-12, c2lowDL_highILS_s12_108): two O1 genes and no
# branch that separates exactly them; the composite score picks a TipDev root.
_O1_SPLIT = ("(O1_1_0:0.0129389100,((B_0_0:0.0069729300,(G_0_0:0.0020312000,(H_0_0:0.0018950600,"
             "(E_0_0:0.0005872600,F_0_0:0.0008923900):0.0002687100):0.0000269200):0.0005116100):0.0033217700,"
             "O1_0_0:0.0046469300):0.0017614300,(O2_0_0:0.0025610800,((C_0_0:0.0011298400,"
             "D_0_0:0.0041844100):0.0081405000,A_0_0:0.0077069400):0.0018317200):0.0049927700);")


def _rooter(tmp_path, trees, species, mode, out):
    _write_inputs(tmp_path, trees, species_tree=species)
    p = _cli(tmp_path, "Phylo_Rooter", "--input_GF_list", "gf.txt", "--input_imap", "imap",
             "--input_sps_tree", "sp.nwk", "--root_mode", mode, "--output_dir", out)
    assert p.returncode == 0, p.stderr[-1500:]
    return tmp_path / out


def _root_sides(path):
    t = Tree(str(path))
    return sorted(sorted(c.get_leaf_names()) for c in t.children)


@pytest.mark.skipif(not HAS_ETE3, reason="ete3 not installed")
def test_step2_single_copy_outgroup_wins_over_a_duplication_root(tmp_path):
    comp = _rooter(tmp_path, {"T": _GD_WINS}, _SP5, "composite", "comp")
    assert ["D_1", "E_1"] in _root_sides(comp / "T.nwk")
    og = _rooter(tmp_path, {"T": _GD_WINS}, _SP5, "outgroup_first", "og")
    assert ["E_1"] in _root_sides(og / "T.nwk")


@pytest.mark.skipif(not HAS_ETE3, reason="ete3 not installed")
@pytest.mark.parametrize("mode, expected", [("outgroup_first", {"outgroup"}), ("composite", None)])
def test_step2_without_a_clean_branch_only_outgroup_candidates_compete(tmp_path, monkeypatch, mode, expected):
    import phylotracer.Phylo_Rooter as PR
    seen = []
    original = PR._select_best_candidate

    def spy(scores, candidates):
        seen.append({c.method for c in candidates})
        return original(scores, candidates)

    monkeypatch.setattr(PR, "_select_best_candidate", spy)
    (tmp_path / "T.nwk").write_text(_O1_SPLIT + chr(10))
    names = {g: g for g in Tree(_O1_SPLIT).get_leaf_names()}
    weights = {"deep": .3, "var": .1, "GD": .3, "species_overlap": .1, "gd_consistency": .1, "RF": .1}
    record = PR.root_one_tree("T", str(tmp_path / "T.nwk"), names, names, Tree(_SP10), weights,
                              str(tmp_path), root_mode=mode)
    assert len(seen) == 1
    if expected is None:          # composite: outgroup, GD and statistical candidates together
        assert len(seen[0]) > 1 and "outgroup" in seen[0]
        assert "root_basis" not in record
    else:
        assert seen[0] == expected
        assert record["root_basis"] == "outgroup_candidates"
