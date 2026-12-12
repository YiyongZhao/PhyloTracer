"""C6: one validated behaviour for a polytomous species tree.

Before: GD_Detector crashed with ``ValueError: too many values to unpack``;
Phylo_Rooter and GD_Loss_Tracker accepted the tree silently and exited 0.
Now every module that reconciles gene trees with the species tree refuses a
species tree that is not rooted and strictly bifurcating (exit code 2, message
naming the file); the distance module, which only compares species clusters,
accepts it.
"""

import pytest
from ete3 import PhyloTree

from phylotracer.input_checks import InputError, check_species_tree

from _release_helpers import (
    SPECIES_TREE,
    SPECIES_TREE_POLYTOMY,
    SPECIES_TREE_UNROOTED,
    TREE_GD,
    cli,
    no_traceback,
    write_inputs,
)

RECONCILING_COMMANDS = {
    "GD_Detector": [],
    "GD_Loss_Tracker": [],
    "Phylo_Rooter": [],
}


def _run(tmp_path, command, species_tree_file):
    return cli(tmp_path, command, "--input_GF_list", "gf.txt", "--input_imap", "imap",
               "--input_sps_tree", species_tree_file, "--output_dir", "out")


@pytest.mark.parametrize("command", sorted(RECONCILING_COMMANDS))
def test_polytomous_species_tree_is_refused_with_a_clear_message(tmp_path, command):
    write_inputs(tmp_path, {"GF1": TREE_GD}, species_tree=SPECIES_TREE_POLYTOMY)
    p = _run(tmp_path, command, "sp.nwk")
    assert p.returncode == 2, (p.returncode, p.stderr[-1500:])
    assert no_traceback(p), p.stderr[-1500:]
    assert "sp.nwk" in p.stderr and "bifurcating" in p.stderr and "4 children" in p.stderr
    assert not (tmp_path / "out").exists()          # nothing is written for a refused input


@pytest.mark.parametrize("command", sorted(RECONCILING_COMMANDS))
def test_unrooted_species_tree_is_refused(tmp_path, command):
    write_inputs(tmp_path, {"GF1": TREE_GD}, species_tree=SPECIES_TREE_UNROOTED)
    p = _run(tmp_path, command, "sp.nwk")
    assert p.returncode == 2, (p.returncode, p.stderr[-1500:])
    assert no_traceback(p) and "root the species tree" in p.stderr


@pytest.mark.parametrize("command", sorted(RECONCILING_COMMANDS))
def test_bifurcating_species_tree_still_runs(tmp_path, command):
    write_inputs(tmp_path, {"GF1": TREE_GD}, species_tree=SPECIES_TREE)
    p = _run(tmp_path, command, "sp.nwk")
    assert p.returncode == 0, p.stderr[-1500:]


def test_orthofilter_mono_refuses_a_polytomous_species_tree(tmp_path):
    genes = write_inputs(tmp_path, {"GF1": TREE_GD}, species_tree=SPECIES_TREE_POLYTOMY)
    (tmp_path / "taxa").write_text("".join(f"{g}\t{'X' if g[0] in 'AB' else 'Y'}\n" for g in sorted(genes)))
    p = cli(tmp_path, "OrthoFilter_Mono", "--input_GF_list", "gf.txt", "--input_imap", "imap",
            "--input_taxa", "taxa", "--input_sps_tree", "sp.nwk", "--output_dir", "out")
    assert p.returncode == 2 and no_traceback(p) and "bifurcating" in p.stderr, p.stderr[-1500:]


def test_distance_mode2_accepts_a_polytomous_species_tree(tmp_path):
    write_inputs(tmp_path, {"GF1": TREE_GD}, species_tree=SPECIES_TREE_POLYTOMY)
    p = cli(tmp_path, "Tree_Comparator", "--mode", "2", "--input_GF_list", "gf.txt", "--input_imap", "imap",
            "--input_sps_tree", "sp.nwk", "--output_dir", tmp_path / "d")
    assert p.returncode == 0, p.stderr[-1500:]
    assert len((tmp_path / "d" / "tree_comparator_mode2.tsv").read_text().splitlines()) == 2


def test_check_species_tree_unit_cases():
    check_species_tree(PhyloTree(SPECIES_TREE), "sp.nwk", "GD_Detector")
    check_species_tree(PhyloTree(SPECIES_TREE_POLYTOMY), "sp.nwk", "Tree_Comparator", require_bifurcating=False)
    with pytest.raises(InputError, match="more than once"):
        check_species_tree(PhyloTree("((A,B),(A,C));"), "sp.nwk", "GD_Detector")
    with pytest.raises(InputError, match="single child"):
        check_species_tree(PhyloTree("(((A,B)),C);"), "sp.nwk", "GD_Detector")
    with pytest.raises(InputError, match="at least 2"):
        check_species_tree(PhyloTree("A;"), "sp.nwk", "GD_Detector")
