"""Duet round 4, minor items R4-01 and R4-02 (5_revision/86_duet_r4_minor).

The tests of each fix failed on release/v1.1.0-prep 27db00a5 before it (see 86_duet_r4_minor/OUTCOME.md).
"""
import logging
import math

import pytest

from _release_helpers import cli, write_inputs
from phylotracer import infer_support_scale, read_phylo_tree, read_tree, support_passes


def _gd_rows(path):
    return [line.split("\t") for line in open(path).read().splitlines()[1:] if line.strip()]


# ---------------------------------------------------------------- R4-01: support of a removed unary node

# Duet's tree: the unary node above (A_1,B_1) carries 90, (A_1,B_1) itself has no label
R4_01_TREE = "(((((A_1,B_1))90,(A_2,B_2)90)95,C_1)90,O_1);"
R4_01_SPECIES = "(((A,B),C),O);"


@pytest.mark.parametrize("reader", [read_tree, read_phylo_tree])
@pytest.mark.parametrize("newick, expected", [
    (R4_01_TREE, 90.0),                                        # child unknown, removed node 90 -> 90
    ("((((((A_1,B_1)))90,(A_2,B_2)90)95,C_1)90,O_1);", 90.0),   # two unary nodes in a row, value on the outer one
    ("(((((A_1,B_1)40)90,(A_2,B_2)90)95,C_1)90,O_1);", 40.0),  # both have a value: the child keeps its own
    ("(((((A_1,B_1)),(A_2,B_2)90)95,C_1)90,O_1);", None),      # both unknown: stays unknown (NaN)
])
def test_r4_01_unary_node_support_goes_to_child_with_unknown_support(reader, newick, expected):
    tree = reader(newick)
    assert all(len(node.children) != 1 for node in tree.traverse())
    clade = tree.get_common_ancestor("A_1", "B_1")
    assert sorted(clade.get_leaf_names()) == ["A_1", "B_1"]
    if expected is None:
        assert math.isnan(clade.support)
    else:
        assert clade.support == expected


def test_r4_01_branch_lengths_still_summed():
    tree = read_tree("(((((A_1:1,B_1:1):0.5):0.25)90:2,(A_2:1,B_2:1)90:1)95:1,O_1:1);")
    clade = tree.get_common_ancestor("A_1", "B_1")
    assert clade.support == 90 and clade.dist == pytest.approx(2.75)


def test_r4_01_no_unknown_support_warning_for_a_filled_child(caplog):
    with caplog.at_level(logging.WARNING):
        read_tree(R4_01_TREE)
    assert "have no support value" not in caplog.text          # was "1 internal node(s) have no support value"
    caplog.clear()
    with caplog.at_level(logging.WARNING):
        read_tree("(((((A_1,B_1)),(A_2,B_2)90)95,C_1)90,O_1);")
    assert "1 internal node(s) have no support value" in caplog.text


def test_r4_01_gd_detector_finds_the_gd_again(tmp_path):
    # fdcc7bfc: 1 GD; 27db00a5: 0 GDs (the 90 of the removed unary node was lost)
    write_inputs(tmp_path, {"F": R4_01_TREE}, species_tree=R4_01_SPECIES)
    p = cli(tmp_path, "GD_Detector", "--input_GF_list", "gf.txt", "--input_imap", "imap",
            "--input_sps_tree", "sp.nwk", "--gd_support", "50", "--subclade_support", "50",
            "--output_dir", "out")
    assert p.returncode == 0, p.stderr[-1500:]
    rows = _gd_rows(tmp_path / "out" / "gd_result_relaxed.txt")
    assert len({r[1] for r in rows}) == 1


# ---------------------------------------------------------------- R4-02: CollapseExpand --support_value 0

R4_02_TREE = "((((A_1:1,B_1:1):1,(A_2:1,B_2:1)90:1)95:1,C_1:1)90:1,O_1:1);"   # (A_1,B_1) unknown


def test_r4_02_cutoff_zero_collapses_nothing():
    from phylotracer.PhyloTree_CollapseExpand import collapse_nodes

    tree = read_tree(R4_02_TREE)
    for cutoff in (0, 0.0):
        out = collapse_nodes(tree, cutoff)
        assert out.robinson_foulds(tree)[0] == 0                 # was: (A_1,B_1) collapsed
        assert len(out.get_common_ancestor("A_1", "B_1").get_leaf_names()) == 2


def test_r4_02_positive_cutoff_unchanged():
    from phylotracer.PhyloTree_CollapseExpand import collapse_nodes

    tree = read_tree(R4_02_TREE)
    scale = infer_support_scale(tree)
    assert not support_passes(tree.get_common_ancestor("A_1", "B_1"), 1, scale)
    for cutoff in (1, 50, 0.5):
        out = collapse_nodes(tree, cutoff)
        # the unknown (A_1,B_1) is still collapsed; the 90 / 95 clades are kept
        assert sorted(out.get_common_ancestor("A_1", "B_1").get_leaf_names()) == ["A_1", "A_2", "B_1", "B_2"]
        assert sorted(out.get_common_ancestor("A_2", "B_2").get_leaf_names()) == ["A_2", "B_2"]
        assert (out & "A_1").dist == pytest.approx(2)            # collapsed length moved to the children
    low = read_tree("((((A_1:1,B_1:1)40:1,(A_2:1,B_2:1)90:1)95:1,C_1:1)90:1,O_1:1);")
    out = collapse_nodes(low, 50)
    assert len(out.get_common_ancestor("A_1", "B_1").get_leaf_names()) == 4   # 40 < 50 collapsed
    assert collapse_nodes(low, 40).robinson_foulds(low)[0] == 0              # equal to the cutoff is kept


def test_r4_02_cli_support_value_zero(tmp_path):
    (tmp_path / "F.nwk").write_text(R4_02_TREE + "\n")
    (tmp_path / "gf.txt").write_text(f"F\t{tmp_path / 'F.nwk'}\n")
    p = cli(tmp_path, "PhyloTree_CollapseExpand", "--input_GF_list", "gf.txt", "--support_value", "0",
            "--output_dir", "out")
    assert p.returncode == 0, p.stderr[-1500:]
    assert (tmp_path / "out" / "F.nwk").read_text().strip() == R4_02_TREE   # was ((A_2,B_2)90,A_1:2,B_1:2)...
