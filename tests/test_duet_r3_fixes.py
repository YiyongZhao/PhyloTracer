"""Duet round-3 review fixes (folder 74_duet_r3_fixes, branch fix/duet-r3-20261213).

Each section names the review item; every test failed on 729f3370 before its fix.
"""

import logging
import math
import re

from phylotracer import read_tree
from phylotracer.Phylo_Rooter import _unroot_keep_lengths


# --- R3-01: merged root-edge support of _unroot_keep_lengths ignores an unknown (NaN) side ----------

def _inner_support(newick):
    """Support of the one internal non-root node left after unrooting a four-leaf tree."""
    tree = _unroot_keep_lengths(read_tree(newick))
    inner = [n for n in tree.traverse() if not n.is_leaf() and not n.is_root()]
    assert len(inner) == 1
    return inner[0].support


def test_unroot_merged_support_ignores_unknown_side_either_order():
    # (C,D) has no label in a tree with supports, so its support is unknown (NaN)
    assert _inner_support("((A:1,B:1)95:1,(C:1,D:1):1);") == 95
    assert _inner_support("((C:1,D:1):1,(A:1,B:1)95:1);") == 95


def test_unroot_merged_support_both_numeric_takes_the_larger():
    assert _inner_support("((A:1,B:1)95:1,(C:1,D:1)80:1);") == 95
    assert _inner_support("((C:1,D:1)80:1,(A:1,B:1)95:1);") == 95


def test_unroot_merged_support_both_unknown_stays_unknown():
    tree = _unroot_keep_lengths(read_tree("(((A:1,B:1)90:1,E:1):1,(C:1,D:1):1);"))
    merged = [n for n in tree.children if not n.is_leaf() and set(n.get_leaf_names()) != {"A", "B"}]
    # whichever root child was kept, the merged edge carries the two unknown supports
    assert len(merged) == 1 and math.isnan(merged[0].support)


# --- R3-03: synteny rows "gene1 gene2 score" with numeric gene IDs are not WGDI rows ---------------

from phylotracer.Ortho_Retriever import SyntenySource, _iter_synteny_pairs  # noqa: E402


def _pairs(tmp_path, text):
    path = tmp_path / "syn.txt"
    path.write_text(text)
    return list(_iter_synteny_pairs(str(path)))


def test_three_column_pairs_with_numeric_gene_ids(tmp_path):
    assert _pairs(tmp_path, "101 205 0.9\n102\t206\t3\n") == [("101", "205", 0.9), ("102", "206", 3.0)]


def test_wgdi_rows_still_read_gene_from_column_three(tmp_path):
    assert _pairs(tmp_path, "Ath_1 12 Vvi_3 15 1\nAth_2 -3 Vvi_4 16 -1\n") == [
        ("Ath_1", "Vvi_3", 1.0), ("Ath_2", "Vvi_4", 1.0)]


def test_wgdi_rows_with_numeric_gene_ids(tmp_path):
    # watchdog folder 81 m3: columns 2 and 4 are the gene orders of a WGDI row
    assert _pairs(tmp_path, "837463 1 841205 3 1\n837464 2 841206 4 -1\n") == [
        ("837463", "841205", 1.0), ("837464", "841206", 1.0)]


def test_mcscanx_and_two_column_rows_unchanged(tmp_path):
    text = "## Alignment 0: score=100 e_value=0 N=2 A1&B1 plus\n  0-  0:\tAth_1\tVvi_3\t1e-50\n0-  1:\tAth_2\tVvi_4\t2\nAth_5 Vvi_6\n"
    assert _pairs(tmp_path, text) == [("Ath_1", "Vvi_3", 1e-50), ("Ath_2", "Vvi_4", 2.0), ("Ath_5", "Vvi_6", 1.0)]


def test_synteny_file_without_any_tree_gene_warns(tmp_path, caplog):
    path = tmp_path / "syn.txt"
    path.write_text("X_1 Y_1 0.9\nX_2 Y_2 0.8\n")
    caplog.set_level(logging.WARNING)
    SyntenySource(str(path), {"A_1": "A", "B_1": "B"})
    msgs = [r.getMessage() for r in caplog.records if "none of its" in r.getMessage()]
    assert len(msgs) == 1 and "2 gene pairs" in msgs[0]


def test_synteny_file_with_tree_genes_does_not_warn(tmp_path, caplog):
    path = tmp_path / "syn.txt"
    path.write_text("A_1 B_1 0.9\nX_2 Y_2 0.8\n")
    caplog.set_level(logging.WARNING)
    SyntenySource(str(path), {"A_1": "A", "B_1": "B"})
    assert not [r for r in caplog.records if "none of its" in r.getMessage()]


def test_anchors_directory_file_without_any_tree_gene_warns(tmp_path, caplog, monkeypatch):
    monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path / "cache"))
    d = tmp_path / "anchors"
    d.mkdir()
    (d / "A.B.anchors").write_text("X_1\tY_1\t0.9\n")
    caplog.set_level(logging.WARNING)
    source = SyntenySource(str(d), {"A_1": "A", "B_1": "B"})
    assert source.pair_score("A_1", "B_1", "A", "B") == (True, None)
    source.close()
    msgs = [r.getMessage() for r in caplog.records if "none of its" in r.getMessage()]
    assert len(msgs) == 1 and "A.B.anchors" in msgs[0]


# --- R3-05: double quotes in two-column files are kept, as by the input checks ---------------------

import pytest  # noqa: E402

from phylotracer import read_and_return_dict  # noqa: E402
from phylotracer.input_checks import read_two_columns  # noqa: E402


@pytest.mark.parametrize("text", [
    '"OG4"\t/data/OG4.nwk\nOG5\t/data/OG5.nwk\n',          # quoted ID
    '"OG4\t/data/OG4.nwk\nOG5\t/data/OG5.nwk\n',            # unbalanced leading quote
    'OG4\t"a b".nwk\nOG5\t/data/OG5.nwk\n',                  # quote inside a value
    'OG4\t/data/OG4.nwk\nOG5\t/data/OG5.nwk\n',              # ordinary file
    'OG4 /data/OG4.nwk\n"OG5" /data/OG5.nwk\n',              # white-space fallback
])
def test_mapping_reader_keeps_quotes_like_the_input_checks(tmp_path, text):
    path = tmp_path / "gf.txt"
    path.write_text(text)
    expected = {key: value for _, key, value in read_two_columns(str(path), "--input_GF_list", "test")}
    assert read_and_return_dict(str(path)) == expected


# --- R3-06: named internal nodes in a tree with supports have an unknown support -------------------

from phylotracer import infer_support_scale, read_phylo_tree, support_passes  # noqa: E402


def _named_warning(caplog):
    return [r.getMessage() for r in caplog.records if "non-numeric names" in r.getMessage()]


@pytest.mark.parametrize("reader", [read_tree, read_phylo_tree])
def test_named_node_in_a_tree_with_supports_never_passes_a_positive_cutoff(tmp_path, caplog, reader):
    # 0-100 scale: ete3's default 1.0 was 1 %, so the node failed every cutoff above 1 while the
    # warning said it counted as fully supported
    path = tmp_path / "t.nwk"
    path.write_text("(((A:1,B:1)cladeX:1,C:1)95:1,(D:1,E:1)90:1);\n")
    caplog.set_level(logging.WARNING)
    tree = reader(str(path))
    node = tree.search_nodes(name="cladeX")[0]
    assert math.isnan(node.support)
    # a positive cutoff rejects the unknown support; a cutoff of 0 checks nothing (watchdog 81 M1)
    assert not support_passes(node, 1, infer_support_scale(tree))
    assert support_passes(node, 0, infer_support_scale(tree))
    msgs = _named_warning(caplog)
    assert len(msgs) == 1 and "unknown" in msgs[0] and "fully supported" not in msgs[0]


def test_named_node_in_a_tree_on_the_0_1_scale_is_unknown_too(tmp_path):
    path = tmp_path / "t.nwk"
    path.write_text("(((A:1,B:1)cladeX:1,C:1)0.95:1,(D:1,E:1)0.9:1);\n")
    tree = read_tree(str(path))
    node = tree.search_nodes(name="cladeX")[0]
    assert math.isnan(node.support) and not support_passes(node, 0.5, infer_support_scale(tree))


def test_tree_whose_internal_nodes_are_all_named_keeps_the_no_support_rule(tmp_path, caplog):
    # no support value anywhere: like a tree without labels, every node keeps ete3's 1.0 and passes
    path = tmp_path / "t.nwk"
    path.write_text("(((A:1,B:1)x:1,C:1)y:1,(D:1,E:1)z:1);\n")
    caplog.set_level(logging.WARNING)
    tree = read_tree(str(path))
    scale = infer_support_scale(tree)
    for name in "xyz":
        node = tree.search_nodes(name=name)[0]
        assert node.support == 1.0 and support_passes(node, 95, scale)
    msgs = _named_warning(caplog)
    assert len(msgs) == 1 and "no support values" in msgs[0]


def test_named_root_label_is_not_counted(tmp_path, caplog):
    path = tmp_path / "t.nwk"
    path.write_text("(((A:1,B:1)90:1,C:1)95:1,(D:1,E:1)90:1)rootname;\n")
    caplog.set_level(logging.WARNING)
    tree = read_tree(str(path))
    assert not _named_warning(caplog)
    assert [n.support for n in tree.traverse("postorder") if not n.is_leaf() and not n.is_root()] == [90, 95, 90]


# --- R3-10: HaploFinder skips unrooted gene trees instead of resolving the root arbitrarily ---------

from phylotracer.HaploFinder import process_gd_result  # noqa: E402
from phylotracer.input_checks import reset_skipped_trees, skipped_trees  # noqa: E402

HF_ROOTED = ("((((ARD_1:1,ARH_1:1)100:1,(ARI_1:1,ARH_2:1)100:1)100:1,MED_1:1)100:1,"
             "((((ARD_2:1,ARH_3:1)100:1,MED_2:1)100:1,((ARI_2:1,ARH_4:1)100:1,MED_3:1)100:1)100:1,GLY_1:1)100:1);")
# root with three children: an unrooted tree of the same kind of family (genes _5.._8)
HF_UNROOTED = "(((ARD_5:1,ARH_5:1)100:1,(ARI_5:1,ARH_6:1)100:1)100:1,(ARD_6:1,ARH_7:1)100:1,GLY_5:1);"


def test_haplofinder_skips_an_unrooted_gene_tree(tmp_path):
    (tmp_path / "r.nwk").write_text(HF_ROOTED + "\n")
    (tmp_path / "u.nwk").write_text(HF_UNROOTED + "\n")
    (tmp_path / "gf.txt").write_text(f"r\t{tmp_path / 'r.nwk'}\nu\t{tmp_path / 'u.nwk'}\n")
    genes = sorted(set(re.findall(r"[A-Z]{3}_\d+", HF_ROOTED + HF_UNROOTED)))
    (tmp_path / "imap").write_text("".join(f"{g}\t{g[:3]}\n" for g in genes))
    (tmp_path / "sp.nwk").write_text("((((ARH,ARI),ARD),MED),GLY);\n")
    reset_skipped_trees()
    try:
        pairs, _, _ = process_gd_result(str(tmp_path / "gf.txt"), str(tmp_path / "imap"),
                                        str(tmp_path / "sp.nwk"), "ARD", "ARH", 50, 50)
        rows = skipped_trees()
    finally:
        reset_skipped_trees()
    assert [(r[0], r[2], r[3]) for r in rows] == [("u", "HaploFinder", "unrooted_gene_tree")]
    joined = "".join(pairs)
    assert "ARD_1\tARH_2" in joined                       # the rooted tree is used as before
    assert not re.search(r"_[5-8]\b", joined)             # nothing from the unrooted tree
