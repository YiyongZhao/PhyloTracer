"""Duet round 3, minor items (5_revision/80_duet_r3_minor).

Each test names its item (R3-nn). Before the fixes on integrate/v1.1.0-20261213 (a6ed4c87)
every test of an item failed; see 80_duet_r3_minor/OUTCOME.md for the mutation check.
"""
import os

import pytest
from ete3 import PhyloTree

from _release_helpers import cli, skipped_rows, write_inputs
from phylotracer import read_phylo_tree, read_tree


def _gd_rows(path):
    return [line.split("\t") for line in open(path).read().splitlines()[1:] if line.strip()]


# ---------------------------------------------------------------- R3-18 / R3-25: unary nodes

UNARY = "((((A_1:1,B_1:1)90:1):0.2,(A_2:1,B_2:1)90:1)90:1,O_1:1);"   # reviewer's tree, with lengths
PLAIN = "(((A_1:1,B_1:1)90:1.2,(A_2:1,B_2:1)90:1)90:1,O_1:1);"      # the same tree without the extra pair


@pytest.mark.parametrize("reader", [read_tree, read_phylo_tree])
def test_r3_18_readers_remove_unary_nodes(reader):
    tree = reader(UNARY)
    assert all(len(node.children) != 1 for node in tree.traverse())
    clade = tree.get_common_ancestor("A_1", "B_1")
    assert clade.support == 90 and clade.dist == pytest.approx(1.2)   # lower node's support, lengths summed
    assert tree.robinson_foulds(PhyloTree(PLAIN))[0] == 0
    root_unary = reader("(((A_1:1,B_1:1)80:1,C_1:1)70:2);")
    assert len(root_unary.children) == 2 and root_unary.up is None


def test_r3_18_unary_node_no_longer_blocks_the_gd(tmp_path):
    write_inputs(tmp_path, {"U": UNARY, "P": PLAIN}, species_tree="((A,B),O);")
    p = cli(tmp_path, "GD_Detector", "--input_GF_list", "gf.txt", "--input_imap", "imap",
            "--input_sps_tree", "sp.nwk", "--output_dir", "out")
    assert p.returncode == 0, p.stderr[-1500:]
    rows = _gd_rows(tmp_path / "out" / "gd_result_relaxed.txt")
    n_gds = {tree: len({r[1] for r in rows if r[0] == tree}) for tree in ("U", "P")}
    assert n_gds == {"U": 1, "P": 1}          # was U: 0 GDs (unknown support of the unary node)


def test_r3_25_haplofinder_reads_a_tree_with_a_unary_node(tmp_path, monkeypatch):
    from phylotracer.HaploFinder import process_gd_result

    write_inputs(tmp_path, {"U": UNARY, "P": PLAIN}, species_tree="((A,B),O);")
    monkeypatch.chdir(tmp_path)
    (tmp_path / "gf.txt").write_text(f"F\t{tmp_path / 'U.nwk'}\n")
    # was IndexError in ete3's get_evol_events_from_root (the whole run stopped)
    unary, _, _ = process_gd_result("gf.txt", "imap", "sp.nwk", "A", "B", 50, 50)
    (tmp_path / "gf.txt").write_text(f"F\t{tmp_path / 'P.nwk'}\n")
    plain, _, _ = process_gd_result("gf.txt", "imap", "sp.nwk", "A", "B", 50, 50)
    assert unary == plain and plain
