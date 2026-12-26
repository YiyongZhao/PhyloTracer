"""Input consistency and event counting."""

import logging
import os

import pytest
from ete3 import Tree

from _cli_comparison_helpers import EXAMPLES, run_cli
from phylotracer import GD_Loss_Visualizer as V
from phylotracer.BranchLength_NumericConverter import trans_branch_length
from phylotracer.GD_Visualizer import process_gd_result
from phylotracer.Hybrid_Visualizer import parse_hyde_out, warn_rows_not_in_tree
from phylotracer.input_checks import InputError
from phylotracer.PhyloTree_CollapseExpand import collapse_nodes
from phylotracer.Tree_Visualizer import mapping_sptree



ROOTED = "((((A_1:1,B_1:1)90:1,C_1:1)90:1,D_1:1)80:1,(((A_2:1,B_2:1)90:1,C_2:1)90:1,D_2:1)80:1);"


def test_collapse_keeps_the_root_split_and_collapses_the_rest():
    out = collapse_nodes(Tree(ROOTED), 95)
    assert len(out.children) == 2
    # every other node below the cutoff is collapsed: each root child is a comb of its 4 genes
    assert sorted(len(c.children) for c in out.children) == [4, 4]


def test_unrooted_tree_root_children_are_still_collapsed():
    # a root with three children is unrooted; each child is its own split
    out = collapse_nodes(Tree("((A_1:1,B_1:1)30:1,(C_1:1,D_1:1)90:1,(E_1:1,F_1:1)20:1);"), 50)
    assert sorted(len(c.children) for c in out.children) == [0, 0, 0, 0, 2]


def test_lb_does_not_skip_a_collapsed_rooted_tree(tmp_path):
    open(tmp_path / "GF1.nwk", "w").write(ROOTED + "\n")
    open(tmp_path / "gf.txt", "w").write("GF1\tGF1.nwk\n")
    open(tmp_path / "imap", "w").write("".join(f"{s}_{i}\t{s}\n" for s in "ABCD" for i in (1, 2)))
    proc = run_cli(tmp_path, ["PhyloTree_CollapseExpand", "--input_GF_list", "gf.txt", "--support_value", "85",
                              "--output_dir", "ce"])
    assert proc.returncode == 0, proc.stderr[-800:]
    open(tmp_path / "gf2.txt", "w").write(f"GF1\t{tmp_path / 'ce' / 'GF1.nwk'}\n")
    proc = run_cli(tmp_path, ["OrthoFilter_LB", "--input_GF_list", "gf2.txt", "--input_imap", "imap",
                              "--output_dir", "lb"])
    assert proc.returncode == 0, proc.stderr[-800:]
    assert "unrooted" not in proc.stderr
    skipped = tmp_path / "lb" / "skipped_trees.tsv"
    assert not skipped.exists() or len(skipped.read_text().splitlines()) <= 1, skipped.read_text()


# Tree_Visualizer draws a tree with nodes without support

def test_plain_tree_copy_keeps_unknown_supports():
    # (the run on such a tree: test_figure_and_annotation_inputs, Tree_Visualizer-support_missing_some)
    import math

    from ete3 import PhyloTree

    from phylotracer.Tree_Visualizer import plain_tree_copy
    src = PhyloTree("(((A_1:1,B_1:1)90:1,C_1:1):1,(D_1:1,E_1:1)80:1);")
    src.search_nodes(name="C_1")[0].up.support = float("nan")
    copy = plain_tree_copy(src)
    # a plain Tree: a PhyloTree copy would be drawn with ete3's PhyloTree layout
    assert type(copy) is Tree
    assert copy.write(format=9) == src.write(format=9)
    supports = [n.support for n in copy.traverse() if not n.is_leaf() and not n.is_root()]
    assert [s for s in supports if not math.isnan(s)] == [80.0, 90.0] and sum(map(math.isnan, supports)) == 1


# GD_Visualizer reads a table with a byte-order mark

def test_gd_visualizer_reads_a_table_with_a_bom(tmp_path):
    src = os.path.join(EXAMPLES, "11_GD_Visualizer", "gd_result_strict.txt")
    bom = tmp_path / "gd_result_bom.txt"
    bom.write_bytes(b"\xef\xbb\xbf" + open(src, "rb").read())
    assert process_gd_result(str(bom)) == process_gd_result(src)


# Hybrid_Visualizer and GD_Loss_Visualizer

HYDE_HEADER = "Outgroup\tP1\tHybrid\tP2\tZscore\tPvalue\tGamma\n"


def test_hyde_rows_with_non_numeric_values_are_counted(tmp_path, caplog):
    table = tmp_path / "hyde.txt"
    table.write_text(HYDE_HEADER + "O\tA\tH\tB\t3.1\t0.001\t0.3\nO\tA\tH\tC\t3.1\tabc\t0.3\nO\tB\tH\tC\t2\t0.01\tx\n")
    caplog.set_level(logging.WARNING)
    rows = parse_hyde_out(str(table))
    assert rows == [["A", "H", "B", "0.001", repr(0.3)]]
    assert [r.getMessage() for r in caplog.records if "not a number" in r.getMessage()] == [
        f"Hybrid_Visualizer: 2 row(s) of {table} with a Gamma or Pvalue that is not a number were not drawn "
        "(line(s) 3, 4)."]


def test_hyde_table_without_any_numeric_row_is_an_input_error(tmp_path):
    table = tmp_path / "hyde.txt"
    table.write_text(HYDE_HEADER + "O\tA\tH\tB\t3.1\t0.001\tabc\nO\tA\tH\tC\t3.1\t0.01\tabc\n")
    with pytest.raises(InputError, match="not a number in any of the 2 data row"):
        parse_hyde_out(str(table))


def test_hyde_rows_of_species_not_in_the_tree_give_one_warning(caplog):
    rows = [["A", "H", "B", "0.01", "0.3"], ["A", "X", "B", "0.01", "0.3"], ["Y", "H", "B", "0.01", "0.3"]]
    caplog.set_level(logging.WARNING)
    warn_rows_not_in_tree(rows, Tree("((A,H),B);"), "hyde.txt")
    msgs = [r.getMessage() for r in caplog.records]
    assert len(msgs) == 1 and msgs[0].startswith("Hybrid_Visualizer: 2 HyDe row(s) of hyde.txt") and "(e.g. X, Y)" in msgs[0]
    caplog.clear()
    warn_rows_not_in_tree(rows[:1], Tree("((A,H),B);"), "hyde.txt")
    assert not caplog.records


def test_gd_loss_rows_of_species_not_in_the_tree_give_one_warning(tmp_path, caplog):
    table = tmp_path / "gd_loss.csv"
    table.write_text("Tree ID,GD ID,Species\nT,1,A\nT,1,B\nT,1,Z\nT,2,Z\nT,2,Y\n")
    caplog.set_level(logging.WARNING)
    V.warn_species_not_in_tree(str(table), Tree("(A,B);"))
    msgs = [r.getMessage() for r in caplog.records]
    assert len(msgs) == 1 and msgs[0].startswith(f"GD_Loss_Visualizer: 3 row(s) of {table}") and "(e.g. Y, Z)" in msgs[0]


# GD_Loss_Visualizer without the Tracker side files

def test_node_summary_without_a_total_column_sums_the_three_types(tmp_path, caplog):  # M073
    # New P2_2/P2_1/P2_0 format without a total column computes loss total and state_total.
    new_f = tmp_path / "new_node_summary.tsv"
    new_f.write_text("Node\tMode\tP2_2\tP2_1\tP2_0\nS1\tparsimony\t5\t2\t1\n")
    new_counts, new_mode, new_used = V.load_node_summary_counts(str(new_f), "parsimony")
    assert new_used and new_mode == "parsimony"
    assert new_counts == {"S1": {"2_2": 5, "2_1": 2, "2_0": 1, "total": 3, "state_total": 8}}

    # Legacy P2_0/P2_1/P1_0 format ignores P1_0 with a warning and sets P2_2 to 0.
    f = tmp_path / "gd_loss_node_summary.tsv"
    f.write_text("Node\tMode\tP2_0\tP2_1\tP1_0\nS1\tparsimony\t1\t2\t4\n")
    caplog.set_level(logging.WARNING)
    caplog.clear()
    counts, mode, used = V.load_node_summary_counts(str(f), "parsimony")
    assert used and mode == "parsimony"
    assert counts == {"S1": {"2_2": 0, "2_1": 2, "2_0": 1, "total": 3, "state_total": 3}}
    assert any("P1_0 is ignored" in r.getMessage() for r in caplog.records)


def test_cumulative_path_counts_start_at_zero(tmp_path, caplog):  # M076
    f = tmp_path / "gd_loss.csv"
    f.write_text('Tree ID,GD ID,GD loss path\nT,1,"S2(2)->S1(1)->A(0)"\nT,2,"S2(2)->B(0)"\n')
    caplog.set_level(logging.WARNING)
    caplog.clear()
    counts = V.get_cumulative_counts_from_paths(str(f))
    assert counts == {
        "S1": {"2_2": 0, "2_1": 1, "2_0": 0, "total": 1, "state_total": 1},
        "B": {"2_2": 0, "2_1": 0, "2_0": 1, "total": 1, "state_total": 1},
    }
    assert "A" not in counts
    assert any("legacy 1_0 path transitions" in r.getMessage() for r in caplog.records)


def test_node_events_skip_a_row_shorter_than_the_header(tmp_path):  # M077
    f = tmp_path / "gd_loss.csv"
    f.write_text("Tree ID,GD ID,Node loss events\nT,1,S1:2_1\nT,2\n")
    counts, used = V.get_node_event_counts(str(f), "parsimony")
    assert used and counts == {"S1": {"2_2": 0, "2_1": 1, "2_0": 0, "total": 1, "state_total": 1}}


def test_node_events_are_deduplicated_in_both_modes(tmp_path):  # M078
    f = tmp_path / "gd_loss.csv"
    f.write_text("Tree ID,GD ID,Species,Node loss events\nT,1,A,S1:2_1\nT,1,B,S1:2_1\n")
    expected = {"S1": {"2_2": 0, "2_1": 1, "2_0": 0, "total": 1, "state_total": 1}}
    # Formal visualizer always applies parsimony deduplication per (Tree ID, GD ID, node, type).
    assert V.get_node_event_counts(str(f), "accumulate") == (expected, True)
    assert V.get_node_event_counts(str(f), "parsimony") == (expected, True)


def test_species_fallback_needs_its_columns(tmp_path):  # M081
    sptree = Tree("((A,B)S1,C)S2;", format=1)
    no_type = tmp_path / "no_type.csv"
    no_type.write_text("Tree ID,GD ID,GD burst node,Species\nT,1,S2,A\n")
    assert V.get_fallback_parsimony_counts(str(no_type), sptree) == {}
    short = tmp_path / "short.csv"
    short.write_text("Tree ID,GD ID,GD burst node,Species,Species final loss type\nT,1,S2,A,2_0\nT,1,S2,B,2_0\n"
                     "T,1,S2\n")
    assert V.get_fallback_parsimony_counts(str(short), sptree) == {
        "S1": {"2_2": 0, "2_1": 0, "2_0": 1, "total": 1, "state_total": 1}
    }


# Tree_Visualizer family map midpoint-roots an unrooted gene tree

def test_family_map_midpoint_roots_an_unrooted_gene_tree():  # M044
    # midpoint root on the long Ee_1 branch: ((Aa_1,Bb_1),(Aa_2,Bb_2)) is one GD at S(Aa,Bb)
    gene_tree = Tree("((Aa_1:1,Bb_1:1)90:1,(Aa_2:1,Bb_2:1)90:1,Ee_1:6);")
    sptree = Tree("((Aa,Bb),Ee);")
    for i, node in enumerate(n for n in sptree.traverse("postorder") if not n.is_leaf()):
        node.name = f"N{i}"
    genes = ["Aa_1", "Bb_1", "Aa_2", "Bb_2", "Ee_1"]
    sp_node_dic = {}
    mapping_sptree(gene_tree, sptree, sp_node_dic, {g: "F1" for g in genes}, {g: g for g in genes})
    assert sp_node_dic == {"N0": {"F1"}}


# Hybrid_Visualizer tables without the Outgroup column

@pytest.mark.parametrize("header", ["P1\tHybrid\tP2\tZscore\tPvalue\tGamma\n", ""], ids=["legacy_header", "no_header"])
def test_hyde_table_without_outgroup_column_is_read_by_position(tmp_path, header):  # M083
    table = tmp_path / "hyde.txt"
    table.write_text(header + "B\tH\tA\t3.1\t0.001\t0.3\n")
    # parents stored in sorted order, gamma as the share of the first parent
    assert parse_hyde_out(str(table)) == [["A", "H", "B", "0.001", repr(1.0 - 0.3)]]


# BranchLength_NumericConverter rejects negative decimal places

@pytest.mark.parametrize("bad", [-1, 2.0])
def test_decimal_places_must_be_a_non_negative_integer(bad):  # M007
    with pytest.raises(ValueError, match="non-negative integer"):
        trans_branch_length(Tree("((A:0.123,B:1):1,C:1);"), bad)


def test_multifurcating_root_child_keeps_its_own_support():
    """The leaf-sibling rule applies to a bifurcating root only."""
    from ete3 import PhyloTree as _PT
    from phylotracer import get_node_support
    t = _PT("(a_1:1,b_1:1,(c_1:1,d_1:1)40:1);")
    clade = [n for n in t.get_children() if not n.is_leaf()][0]
    assert get_node_support(clade, 100) == 40
    t2 = _PT("(a_1:1,(c_1:1,d_1:1)40:1);")
    clade2 = [n for n in t2.get_children() if not n.is_leaf()][0]
    assert get_node_support(clade2, 100) == 100
