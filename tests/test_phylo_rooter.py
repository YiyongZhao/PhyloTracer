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
@pytest.mark.parametrize("mode, expected", [("outgroup_first", "outgroup_rule"), ("composite", None)])
def test_step2_without_a_clean_branch_no_gd_or_statistical_root_competes(tmp_path, monkeypatch, mode, expected):
    """outgroup_first: the outgroup rule (step 4) roots the tree, no six-criterion scoring;
    composite: outgroup, GD and statistical candidates are scored together, as before."""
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
    if expected is None:          # composite: outgroup, GD and statistical candidates together
        assert len(seen) == 1 and len(seen[0]) > 1 and "outgroup" in seen[0]
        assert "root_basis" not in record
    else:
        assert seen == []
        assert record["root_basis"] == expected


# ---- step 3: outgroup layers, --outgroup FILE, second-layer consistency ----

def _old_dynamic_basal_set(species, node):
    """get_dynamic_basal_set before step 3 (reference for the compatibility test)."""
    if node.is_leaf():
        return {node.name}
    children = node.get_children()
    sets = [set(c.get_leaf_names()) for c in children]
    flags = [not species.isdisjoint(s) for s in sets]
    if sum(flags) >= 2:
        valid = sorted([(children[i], len(sets[i])) for i, f in enumerate(flags) if f], key=lambda x: x[1])
        return set(valid[0][0].get_leaf_names())
    if sum(flags) == 1:
        return _old_dynamic_basal_set(species, children[flags.index(True)])
    return set()


@pytest.mark.skipif(not HAS_ETE3, reason="ete3 not installed")
def test_step3_layers_of_the_acceptance_species_tree():
    from phylotracer.Phylo_Rooter import get_outgroup_layers
    sp = Tree("(((A,B),O2),O1);")
    assert get_outgroup_layers({"A", "B", "O2", "O1"}, sp) == [{"O1"}, {"O2"}, {"A"}]
    assert get_outgroup_layers({"A", "B", "O2"}, sp) == [{"O2"}, {"A"}]
    assert get_outgroup_layers({"A", "O1"}, sp) == [{"O1"}]
    assert get_outgroup_layers({"A"}, sp) == []


@pytest.mark.skipif(not HAS_ETE3, reason="ete3 not installed")
def test_step3_dynamic_basal_set_is_the_first_layer_and_unchanged():
    import itertools
    from phylotracer.Phylo_Rooter import get_outgroup_layers
    for nwk in ("(((A,B),O2),O1);", "(O1,(O2,(((A,B),(C,D)),((E,F),(G,H)))));", "((A,B,C),(D,(E,F)));",
                "((((A,B),C),D),((E,F),(G,(H,I))));"):
        sp = Tree(nwk)
        names = sp.get_leaf_names()
        for k in range(1, len(names) + 1):
            for sub in itertools.combinations(names, k):
                sub = set(sub)
                assert get_dynamic_basal_set(sub, sp) == _old_dynamic_basal_set(sub, sp)
                layers = get_outgroup_layers(sub, sp)
                if layers:
                    assert get_dynamic_basal_set(sub, sp) == layers[0]


def _basis_rows(out):
    import csv
    with open(out / "root_basis.tsv") as fh:
        return {r["tree_id"]: r for r in csv.DictReader(fh, delimiter="\t")}


_SP_L = "(((A,B),O2),O1);"
_CONSISTENT = "((O2_1:1,(A_1:1,B_1:1):1):1,O1_1:3);"
_NESTED_O2 = "((A_1:1,(O2_1:1,B_1:1):1):1,O1_1:3);"
_NO_O1 = "((A_1:1,B_1:1):1,(A_2:1,B_2:1):1,O2_1:3);"


@pytest.mark.skipif(not HAS_ETE3, reason="ete3 not installed")
def test_step3_first_layer_roots_and_second_layer_is_checked(tmp_path):
    out = _rooter(tmp_path, {"OK": _CONSISTENT, "NEST": _NESTED_O2, "NOO1": _NO_O1}, _SP_L, "outgroup_first", "og")
    rows = _basis_rows(out)
    assert ["O1_1"] in _root_sides(out / "OK.nwk") and ["O1_1"] in _root_sides(out / "NEST.nwk")
    assert (rows["OK"]["outgroup_layer"], rows["OK"]["outgroup_conflict"]) == ("1", "0")
    assert (rows["NEST"]["outgroup_layer"], rows["NEST"]["outgroup_conflict"]) == ("1", "1")
    assert ["O2_1"] in _root_sides(out / "NOO1.nwk")
    assert rows["NOO1"]["outgroup_layer"] == "2" and rows["NOO1"]["outgroup_source"] == "dynamic"


@pytest.mark.skipif(not HAS_ETE3, reason="ete3 not installed")
def test_step3_manual_outgroup_file(tmp_path):
    (tmp_path / "og.txt").write_text("O2\n")
    _write_inputs(tmp_path, {"OK": _CONSISTENT}, species_tree=_SP_L)
    p = _cli(tmp_path, "Phylo_Rooter", "--input_GF_list", "gf.txt", "--input_imap", "imap", "--input_sps_tree",
             "sp.nwk", "--outgroup", "og.txt", "--output_dir", "man")
    assert p.returncode == 0, p.stderr[-1500:]
    assert ["O2_1"] in _root_sides(tmp_path / "man" / "OK.nwk")           # manual O2 instead of O1
    assert _basis_rows(tmp_path / "man")["OK"]["outgroup_layer"] == "manual"
    (tmp_path / "og1.txt").write_text("O1\n")
    _write_inputs(tmp_path, {"NOO1": _NO_O1}, species_tree=_SP_L)
    p = _cli(tmp_path, "Phylo_Rooter", "--input_GF_list", "gf.txt", "--input_imap", "imap", "--input_sps_tree",
             "sp.nwk", "--outgroup", "og1.txt", "--output_dir", "absent")
    assert p.returncode == 0, p.stderr[-1500:]
    row = _basis_rows(tmp_path / "absent")["NOO1"]
    assert (row["outgroup_source"], row["outgroup_layer"]) == ("manual_absent", "2")
    assert ["O2_1"] in _root_sides(tmp_path / "absent" / "NOO1.nwk")
    (tmp_path / "bad.txt").write_text("Z\n")
    p = _cli(tmp_path, "Phylo_Rooter", "--input_GF_list", "gf.txt", "--input_imap", "imap", "--input_sps_tree",
             "sp.nwk", "--outgroup", "bad.txt", "--output_dir", "bad")
    assert p.returncode != 0 and "not in the species tree" in (p.stderr + p.stdout)


@pytest.mark.skipif(not HAS_ETE3, reason="ete3 not installed")
def test_step3_conflict_rule_on_duplications():
    from phylotracer.Phylo_Rooter import outgroup_layer_conflict
    o1, o2 = {"O1"}, {"O2"}
    # duplication before the O2 split, both copies keep O2: consistent
    t = Tree("((O1_1,(O2_1,(A_1,B_1))),(O1_2,(O2_2,(A_2,B_2))));")
    assert outgroup_layer_conflict(t, o1, o2) == 0
    t = Tree("(O1_1,((O2_1,(A_1,B_1)),(O2_2,(A_2,B_2))));")
    assert outgroup_layer_conflict(t, o1, o2) == 0
    # one copy lost its O2 gene: reported
    t = Tree("(O1_1,((O2_1,(A_1,B_1)),(A_2,B_2)));")
    assert outgroup_layer_conflict(t, o1, o2) == 1
    assert outgroup_layer_conflict(Tree("(O1_1,(A_1,B_1));"), o1, None) == "NA"


# ---- step 4: outgroup rule (S_IO/S_AD on OrthoFinder's candidate branches) ----

def _rule_root(nwk, species_tree, outgroup):
    from phylotracer.Phylo_Rooter import outgroup_rule_root, _materialize_root_candidate
    t = Tree(nwk)
    res = outgroup_rule_root(t, set(outgroup), Tree(species_tree))
    rooted = _materialize_root_candidate(t, res["candidate"])
    return sorted(sorted(c.get_leaf_names()) for c in rooted.children), res


@pytest.mark.skipif(not HAS_ETE3, reason="ete3 not installed")
def test_step4_old_duplication_roots_between_the_two_paralog_clades(tmp_path):
    """((O1a,(A1,B1)),(O1b,(A2,B2))): the outgroup duplicated before the outgroup split."""
    tree = "((O_1:1,(A_1:1,B_1:1):1):1,(O_2:1,(A_2:1,B_2:1):1):1);"
    sides, res = _rule_root(tree, "((A,B),O);", {"O"})
    assert sides == [["A_1", "B_1", "O_1"], ["A_2", "B_2", "O_2"]]
    assert res["n_tied"] == 1
    out = _rooter(tmp_path, {"DUP": tree}, "((A,B),O);", "outgroup_first", "og")
    assert ["A_1", "B_1", "O_1"] in _root_sides(out / "DUP.nwk")
    assert "\toutgroup_rule\t" in (out / "root_basis.tsv").read_text()


@pytest.mark.skipif(not HAS_ETE3, reason="ete3 not installed")
def test_step4_ingroup_gene_next_to_the_outgroup_clade_stays_with_the_ingroup():
    """An ingroup gene placed just outside the outgroup clade: the clean branch separates the outgroup
    from all ingroup genes (acceptance case 2 as revised by the user on 2026-12-12)."""
    from phylotracer.Phylo_Rooter import _clean_outgroup_candidate
    t = Tree("(((O_1,O_2),A_2),(A_1,(B_1,C_1)));")
    assert _clean_outgroup_candidate(t, {"O"}).leaf_names == ("O_1", "O_2")


@pytest.mark.skipif(not HAS_ETE3, reason="ete3 not installed")
def test_step4_ingroup_gene_inside_the_outgroup_clade_is_read_as_a_duplication():
    """An ingroup gene nested inside the outgroup clade: the rule takes it as a duplication older than the
    outgroup split (2D+L 3) rather than a misplaced gene (2D+L 7); decided by the user on 2026-12-12
    (SimPhy, 20 such trees: correct root 0.50 with this rule, 0.05 for S_IO/S_AD over all branches)."""
    sides, res = _rule_root("((O_1,(O_2,A_2)),(A_1,(B_1,C_1)));", "(O,(A,(B,C)));", {"O"})
    assert ["A_2", "O_2"] in sides


@pytest.mark.skipif(not HAS_ETE3, reason="ete3 not installed")
def test_step4_ties_go_to_the_lower_duplication_loss_cost_then_to_leaf_names(monkeypatch):
    import phylotracer.Phylo_Rooter as PR
    from phylotracer.Phylo_Rooter import _duplication_loss_cost
    nwk, sp = "((O_1,(O_2,(O_3,A_2))),(A_1,(B_1,C_1)));", "(O,(A,(B,C)));"
    sides, res = _rule_root(nwk, sp, {"O"})
    assert res["n_tied"] == 2 and res["gap"] == 0
    # both tied roots cost 6 (2D+L), so the sorted leaf names decide
    assert _duplication_loss_cost(Tree("((O_2,(O_3,A_2)),(O_1,(A_1,(B_1,C_1))));"), Tree(sp)) == 6
    assert _duplication_loss_cost(Tree("((O_3,A_2),(O_1,(O_2,(A_1,(B_1,C_1)))));"), Tree(sp)) == 6
    assert ["A_2", "O_2", "O_3"] in sides
    # a lower cost wins over the leaf names
    monkeypatch.setattr(PR, "_duplication_loss_cost",
                        lambda rooted, spt: 1 if ["A_2", "O_3"] in [sorted(c.get_leaf_names()) for c in rooted.children] else 9)
    sides, res = _rule_root(nwk, sp, {"O"})
    assert ["A_2", "O_3"] in sides


@pytest.mark.skipif(not HAS_ETE3, reason="ete3 not installed")
def test_step4_score_is_max_of_s_ad_and_s_io():
    from phylotracer.Phylo_Rooter import _sio_sad_score
    # perfect outgroup/ingroup split, 1 outgroup and 3 ingroup species
    assert _sio_sad_score(1, 0, 0, 3, 1, 3) == pytest.approx(1.0)
    # duplication with every species on both sides
    assert _sio_sad_score(1, 3, 1, 3, 1, 3) == pytest.approx(1.0)
    assert _sio_sad_score(1, 1, 0, 3, 1, 3) == pytest.approx(2 / 3)


# ---- step 5: stat_matrix.csv, one row per input tree ----

def _stat_rows(out):
    import csv
    with open(out / "stat_matrix.csv") as fh:
        return {r["Tree"].rsplit("_", 1)[0]: r for r in csv.DictReader(fh)}


@pytest.mark.skipif(not HAS_ETE3, reason="ete3 not installed")
def test_step5_one_row_per_input_tree_with_root_columns(tmp_path):
    from phylotracer.Phylo_Rooter import STAT_MATRIX_ROOT_COLUMNS
    sp = "(O,(A,(B,C)));"
    fams = {
        "SINGLE": "((O_1:1,A_1:1):1,(B_1:1,C_1:1):1);",
        "MONO": "((O_1:1,O_2:1):1,(A_1:1,(B_1:1,C_1:1):1):1);",
        "DUPTIE": "((O_1:1,(O_2:1,(O_3:1,A_2:1):1):1):1,(A_1:1,(B_1:1,C_1:1):1):1);",
        "TINY": "(A_1:1,B_1:1);",
        "BROKEN": "((A_1:1,B_1:1):1,C_1:1);",
    }
    _write_inputs(tmp_path, fams, species_tree=sp)
    (tmp_path / "BROKEN.nwk").write_text("((A_1:1,B_1:1" + chr(10))      # unreadable: skipped, still one row
    p = _cli(tmp_path, "Phylo_Rooter", "--input_GF_list", "gf.txt", "--input_imap", "imap",
             "--input_sps_tree", "sp.nwk", "--output_dir", "og")
    assert p.returncode == 0, p.stderr[-1500:]
    out = tmp_path / "og"
    rows = _stat_rows(out)
    assert sorted(rows) == sorted(fams)
    header = (out / "stat_matrix.csv").read_text().splitlines()[0].split(",")
    assert header[-len(STAT_MATRIX_ROOT_COLUMNS):] == STAT_MATRIX_ROOT_COLUMNS
    got = {k: (r["root_method"], r["outgroup_type"], r["ambiguous"]) for k, r in rows.items()}
    assert got == {
        "SINGLE": ("outgroup", "single_copy", "0"),
        "MONO": ("outgroup", "monophyletic_multi", "0"),
        "DUPTIE": ("outgroup_rule", "non_monophyletic", "1"),
        "TINY": ("midpoint_skipped", "NA", "NA"),
        "BROKEN": ("not_rooted", "NA", "NA"),
    }
    assert float(rows["DUPTIE"]["score_gap"]) == 0.0
    assert rows["SINGLE"]["score_gap"] == "NA"
    assert rows["MONO"]["outgroup_species"] == "O" and rows["MONO"]["outgroup_layer"] == "1"
    assert _basis_rows(out)["BROKEN"]["root_basis"] == "skipped"


@pytest.mark.skipif(not HAS_ETE3, reason="ete3 not installed")
def test_step5_score_gap_of_untied_rule_roots(tmp_path):
    # one candidate branch: no second score, gap NA; SimPhy tree with several candidates: gap > 0
    one = "((O_1:1,(A_1:1,B_1:1):1):1,(O_2:1,(A_2:1,B_2:1):1):1);"
    rows = _stat_rows(_rooter(tmp_path, {"DUP": one}, "((A,B),O);", "outgroup_first", "one"))
    assert (rows["DUP"]["root_method"], rows["DUP"]["ambiguous"], rows["DUP"]["score_gap"]) == ("outgroup_rule", "0", "NA")
    several = "(B_1:1,(C_1:1,H_1:1):1,(G_1:1,(D_1:1,A_1:1):1):1);"
    rows = _stat_rows(_rooter(tmp_path, {"S": several}, "(O1,(O2,(((A,B),(C,D)),((E,F),(G,H)))));", "outgroup_first", "sev"))
    assert rows["S"]["root_method"] == "outgroup_rule" and rows["S"]["ambiguous"] == "0"
    assert float(rows["S"]["score_gap"]) == pytest.approx(0.05859375)


@pytest.mark.skipif(not HAS_ETE3, reason="ete3 not installed")
def test_step5_outgroup_type_absent_and_species_names():
    from phylotracer.Phylo_Rooter import _outgroup_type
    assert _outgroup_type(Tree("((A_1,B_1),(C_1,D_1));"), {"O"}) == ("absent", "NA")
    assert _outgroup_type(Tree("((O_1,B_1),(C_1,D_1));"), {"O"}, {"O": "Outgroupia"}) == ("single_copy", "Outgroupia")


# ---- step 7: Hybrid_Tracer uses the Phylo_Rooter outgroup layers ----

@pytest.mark.skipif(not HAS_ETE3, reason="ete3 not installed")
def test_step7_hybrid_tracer_basal_set_is_the_first_outgroup_layer_and_unchanged():
    import itertools
    from phylotracer.Hybrid_Tracer import get_dynamic_basal_set_for_gd
    for nwk in ("(((A,B),O2),O1);", "(O1,(O2,(((A,B),(C,D)),((E,F),(G,H)))));", "((A,B,C),(D,(E,F)));",
                "((((A,B),C),D),((E,F),(G,(H,I))));"):
        sp = Tree(nwk)
        names = sp.get_leaf_names()
        for k in range(0, len(names) + 1):
            for sub in itertools.combinations(names, k):
                sub = set(sub)
                assert get_dynamic_basal_set_for_gd(sub, sp) == _old_dynamic_basal_set(sub, sp)
