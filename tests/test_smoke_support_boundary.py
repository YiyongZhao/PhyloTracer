"""Support equal to a cutoff must pass it (smoke test 2026-12-12, 5_revision/24_untested_modules_smoke).

A 0-1 support is converted to percent by a binary floating-point
multiplication: 0.29 * 100 = 28.999999999999996. Before the fix a node with
support 0.29 was read as below the cutoff 29, so ``PhyloTree_CollapseExpand
--support_value 29`` collapsed it (5/200 random trees at 29, 6/200 at 57) and a
GD node with support 0.29 failed ``--gd_support 29``. Percent values and
cutoffs are now rounded to 9 decimals in ``get_node_support_percent`` and
``normalize_support_threshold``.
"""

import pytest
from ete3 import PhyloTree, Tree

from phylotracer import (
    annotate_gene_tree,
    find_dup_node,
    get_node_support_percent,
    infer_support_scale,
    normalize_support_threshold,
    num_tre_node,
    support_passes,
)
from phylotracer.PhyloTree_CollapseExpand import collapse_nodes

from _release_helpers import cli, write_inputs

REPRO = "(((a:1,b:1)0.29:1,c:1)0.9:1,(d:1,e:1)0.9:1);"


def test_reproducer_is_not_collapsed_at_its_own_support():
    tree = Tree(REPRO)
    for cutoff in (29, 0.29):
        out = collapse_nodes(tree, cutoff).write(format=0)
        assert out == "(((a:1,b:1)0.29:1,c:1)0.9:1,(d:1,e:1)0.9:1);", (cutoff, out)
    # a cutoff above the support still collapses the node
    assert collapse_nodes(tree, 30).write(format=0) == "((c:1,a:2,b:2)0.9:1,(d:1,e:1)0.9:1);"


def test_percent_value_and_cutoff_are_rounded():
    node = Tree(REPRO).search_nodes(name="a")[0].up
    assert get_node_support_percent(node, 1.0) == 29.0
    assert normalize_support_threshold(0.29) == 29.0
    assert normalize_support_threshold(29) == 29.0
    assert normalize_support_threshold(1) == 1.0


@pytest.mark.parametrize("k", range(1, 100))
def test_every_integer_percent_cutoff_equal_to_the_support_passes(k):
    tree = Tree(f"(((a:1,b:1){k / 100!r}:1,c:1)0.9:1,(d:1,e:1)0.9:1);")
    node = tree.get_common_ancestor("a", "b")
    scale = infer_support_scale(tree)
    assert scale == 1.0
    assert support_passes(node, k, scale)
    assert support_passes(node, k / 100, scale)
    assert not support_passes(node, k + 1, scale)


# GD node (A..D duplicated) with support 0.29 that is not a child of the root,
# so its own value is used (a root child next to a leaf counts as 100 %).
GENE_TREE_029 = (
    "(((((A_1:1,B_1:1)0.9:1,(C_1:1,D_1:1)0.9:1)0.95:1,"
    "((A_2:1,B_2:1)0.9:1,(C_2:1,D_2:1)0.9:1)0.95:1)0.29:1,E_1:3)0.95:1,F_1:4);"
)
SPECIES_TREE_6 = "((((A,B),(C,D)),E),F);"


def _gd_nodes(gd_support):
    gene_tree = PhyloTree(GENE_TREE_029, format=0)
    sp_tree = PhyloTree(SPECIES_TREE_6)
    num_tre_node(gene_tree)
    num_tre_node(sp_tree)
    annotate_gene_tree(gene_tree, sp_tree)
    return find_dup_node(gene_tree, sp_tree, gd_support=gd_support)


def test_find_dup_node_at_boundary_support():
    assert len(_gd_nodes(29)) == 1
    assert len(_gd_nodes(0.29)) == 1
    assert len(_gd_nodes(30)) == 0


def _gd_ids(tmp_path, gd_support):
    out = f"out_{gd_support}"
    p = cli(tmp_path, "GD_Detector", "--input_GF_list", "gf.txt", "--input_imap", "imap",
            "--input_sps_tree", "sp.nwk", "--gd_support", gd_support, "--output_dir", out)
    assert p.returncode == 0, p.stderr[-1500:]
    lines = (tmp_path / out / "gd_result_relaxed.txt").read_text().splitlines()
    # one row per gene pair; column 2 is the GD id
    return {line.split("\t")[1] for line in lines if line and not line.startswith("#")}


def test_gd_detector_cli_gd_support_29_keeps_a_029_node(tmp_path):
    write_inputs(tmp_path, {"GF1": GENE_TREE_029}, species_tree=SPECIES_TREE_6)
    assert len(_gd_ids(tmp_path, 29)) == 1
    assert len(_gd_ids(tmp_path, 30)) == 0
