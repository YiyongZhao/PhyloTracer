"""Minor review fix 4 (Phylo_Rooter): trees of at most three genes took the midpoint shortcut even
with an outgroup gene, and an already-rooted input that was kept as it was was labelled
``midpoint_skipped``. A small tree with a clean outgroup branch is now rooted on it (``outgroup``);
a tree that is not scored is labelled by what happened: ``kept_input_root`` or ``midpoint_skipped``."""

import csv

from ete3 import Tree

from _release_helpers import cli, write_inputs

SPECIES = "(((A,B),(C,D)),E);"


def _rows(tmp_path, trees):
    write_inputs(tmp_path, trees, species_tree=SPECIES)
    p = cli(tmp_path, "Phylo_Rooter", "--input_GF_list", "gf.txt", "--input_imap", "imap",
            "--input_sps_tree", "sp.nwk", "--output_dir", "out")
    assert p.returncode == 0, p.stderr[-1500:]
    with open(tmp_path / "out" / "stat_matrix.csv") as fh:
        return {r["Tree"].rsplit("_", 1)[0]: r["root_method"] for r in csv.DictReader(fh)}


def test_three_gene_tree_is_rooted_on_its_outgroup(tmp_path):
    # midpoint would root inside the long A_1 branch, not on E
    rows = _rows(tmp_path, {"TINY": "(A_1:9,B_1:1,E_1:1);"})
    assert rows == {"TINY": "outgroup"}
    sides = sorted(sorted(c.get_leaf_names()) for c in Tree(str(tmp_path / "out" / "TINY.nwk")).children)
    assert sides == [["A_1", "B_1"], ["E_1"]]


def test_unscored_trees_are_labelled_by_what_happened(tmp_path):
    rows = _rows(tmp_path, {"ROOTED": "((A_1:1,A_2:1):1,A_3:2);", "UNROOTED": "(A_1:1,A_2:1,A_3:2);"})
    assert rows == {"ROOTED": "kept_input_root", "UNROOTED": "midpoint_skipped"}
