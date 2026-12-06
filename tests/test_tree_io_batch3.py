"""Tree reading/writing must not lose branch-length precision or invent supports.

Background (review 2026-12-05):
- A3: written branch lengths copied the input's notation; one token such as
  1e-06 switched the whole tree to "%.0e" (0.345678 -> 3e-01), and
  root_tre_with_midpoint_outgroup rounded through copy("newick") (6 digits);
- A5: internal labels such as IQ-TREE's "88.5/95" made the reader fall back
  to node names and every support became ete3's default 1.0;
- B-R1: Ortho_Retriever pruned subtrees without preserving branch length;
- A4: collapsing a node added its length to the parent's branch, changing the
  root-to-tip distance of sister lineages;
- A6: collapsing compared raw supports with the cutoff, so 0-1 supports
  collapsed every node at the default 50.
"""

import itertools
import logging

import pytest
from ete3 import Tree

from phylotracer import (
    read_phylo_tree,
    read_tree,
    root_tre_with_midpoint_outgroup,
    serialize_tree_by_input_branch_length_style,
)


def _dists(t):
    return {(a, b): t.get_distance(a, b) for a, b in itertools.combinations(sorted(t.get_leaf_names()), 2)}


def _root_to_tip(t):
    return {l.name: t.get_distance(l) for l in t.iter_leaves()}


# ---------------------------------------------------------------- A3


def test_serialisation_keeps_full_precision_with_scientific_tokens(tmp_path):
    src = tmp_path / "in.nwk"
    src.write_text("((A_1:1e-06,B_1:0.345678)90:0.456789,(C_1:0.123456789,D_1:2.5)80:0.1);\n")
    t = read_tree(str(src))
    out = serialize_tree_by_input_branch_length_style(t, source_tree_path=str(src))
    back = Tree(out)
    for k, v in _dists(t).items():
        assert _dists(back)[k] == pytest.approx(v, rel=0, abs=1e-15)
    assert "3e-01" not in out


def test_serialisation_keeps_computed_digits_for_decimal_input(tmp_path):
    src = tmp_path / "in.nwk"
    src.write_text("((A_1:0.1,B_1:0.2):0.3,(C_1:0.4,D_1:0.5):0.6);\n")
    t = read_tree(str(src))
    t.set_outgroup(t & "A_1")  # halves A_1's edge -> 0.05
    out = serialize_tree_by_input_branch_length_style(t, source_tree_path=str(src))
    assert sum(_root_to_tip(Tree(out)).values()) == pytest.approx(sum(_root_to_tip(t).values()), abs=1e-12)


def test_midpoint_rooting_does_not_round_lengths():
    t = Tree("(A_1:0.123456789,B_1:0.987654321,(C_1:0.111111111,D_1:0.222222222):0.333333333);")
    r = root_tre_with_midpoint_outgroup(t)
    total_in = sum(n.dist for n in t.traverse())
    total_out = sum(n.dist for n in r.traverse())
    assert total_out == pytest.approx(total_in, abs=1e-12)


# ---------------------------------------------------------------- A5


def test_multi_value_support_labels_use_the_first_value(tmp_path, caplog):
    p = tmp_path / "iq.nwk"
    p.write_text("((A_1:0.1,B_1:0.2)88.5/95:0.3,(C_1:0.4,D_1:0.5)40.2/61:0.6);\n")
    with caplog.at_level(logging.WARNING):
        for reader in (read_tree, read_phylo_tree):
            t = reader(str(p))
            sup = sorted(n.support for n in t.traverse() if not n.is_leaf() and not n.is_root())
            assert sup == [40.2, 88.5]
    assert any("support" in r.getMessage().lower() for r in caplog.records)


def test_named_internal_nodes_warn_that_supports_are_missing(tmp_path, caplog):
    p = tmp_path / "named.nwk"
    p.write_text("((A_1:0.1,B_1:0.2)cladeX:0.3,(C_1:0.4,D_1:0.5)cladeY:0.6);\n")
    with caplog.at_level(logging.WARNING):
        t = read_tree(str(p))
    assert {n.name for n in t.traverse() if not n.is_leaf() and n.name} == {"cladeX", "cladeY"}
    assert any("support" in r.getMessage().lower() for r in caplog.records)


# ---------------------------------------------------------------- B-R1


def test_ortho_retriever_subtrees_keep_path_lengths():
    from phylotracer.Ortho_Retriever import extract_tree
    from ete3 import PhyloTree
    t = PhyloTree("(((A_1:1,B_1:1):2,(A_2:1,B_2:1):3):1,(C_1:5,D_1:5):1);")
    full = _dists(t)
    sub = extract_tree(["A_1", "B_1", "C_1", "D_1"], t)
    for k, v in _dists(sub).items():
        assert v == pytest.approx(full[k], abs=1e-12)


# ---------------------------------------------------------------- A4 / A6


def test_collapse_keeps_root_to_tip_distances():
    from phylotracer.PhyloTree_CollapseExpand import collapse_nodes
    t = Tree("((A_1:0.4,B_1:0.2)90:0.3,((C_1:0.1,D_1:0.2)30:0.1,E_1:0.4)80:0.2);")
    before = _root_to_tip(t)
    c = collapse_nodes(t, 50)
    assert not [n for n in c.traverse() if not n.is_leaf() and not n.is_root() and n.support < 50]
    assert _root_to_tip(c) == pytest.approx(before, abs=1e-12)
    t2 = Tree("((A_1:0.4,B_1:0.2)30:0.3,(C_1:0.1,D_1:0.2)90:0.5);")
    assert _root_to_tip(collapse_nodes(t2, 50)) == pytest.approx(_root_to_tip(t2), abs=1e-12)


def test_collapse_reads_fractional_supports_on_their_own_scale():
    from phylotracer.PhyloTree_CollapseExpand import collapse_nodes
    t = Tree("((A_1:0.1,B_1:0.2)0.95:0.3,((C_1:0.1,D_1:0.2)0.3:0.1,E_1:0.4)0.8:0.2);")
    c = collapse_nodes(t, 50)
    kept = sorted(round(n.support, 2) for n in c.traverse() if not n.is_leaf() and not n.is_root())
    assert kept == [0.8, 0.95]
    # a fractional cutoff means the same thing
    c2 = collapse_nodes(t, 0.5)
    assert sorted(round(n.support, 2) for n in c2.traverse() if not n.is_leaf() and not n.is_root()) == [0.8, 0.95]


def test_collapse_cli_accepts_a_fractional_cutoff(tmp_path):
    import os, subprocess, sys
    repo = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    (tmp_path / "t.nwk").write_text("((A_1:0.1,B_1:0.2)0.95:0.3,((C_1:0.1,D_1:0.2)0.3:0.1,E_1:0.4)0.8:0.2);\n")
    (tmp_path / "gf.txt").write_text(f"t\t{tmp_path / 't.nwk'}\n")
    p = subprocess.run([sys.executable, "-m", "phylotracer.Phylo_Tracer", "PhyloTree_CollapseExpand",
                        "--input_GF_list", "gf.txt", "--support_value", "0.5", "--output_dir", "out"],
                       cwd=tmp_path, env=dict(os.environ, PYTHONPATH=repo), capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-1500:]
