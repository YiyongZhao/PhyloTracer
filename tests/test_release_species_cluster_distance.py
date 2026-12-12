"""A7/A15: the "MulRF" distance is a rooted species-cluster distance and is named so.

The command ``Tree_Comparator`` and the columns ``species_cluster_distance``,
``maximum_possible_species_cluster_distance`` and ``normalized_species_cluster_distance``
replace ``MulRF_Distance`` / ``mulrf_distance`` .... The old command and module were
removed in 1.1.0 (deprecated aliases before). The numbers did not change.
"""

import os

import pytest
from ete3 import Tree

from _release_helpers import REPO, SPECIES_TREE, TREE_GD, TREE_NO_GD, cli, write_inputs

NEW_COLUMNS = [
    "species_cluster_distance",
    "maximum_possible_species_cluster_distance",
    "normalized_species_cluster_distance",
]
TREE_CONFLICT = "(((A_1:1,C_1:1)90:1,(B_1:1,D_1:1)90:1)95:1,E_1:3);"


def _inputs(tmp_path):
    write_inputs(tmp_path, {"GF1": TREE_GD, "GF2": TREE_NO_GD, "GF3": TREE_CONFLICT})


def _run(tmp_path, command, mode, output):
    args = [command, "--mode", mode, "--input_GF_list", "gf.txt", "--input_imap", "imap", "--output", output]
    if mode == "2":
        args += ["--input_sps_tree", "sp.nwk"]
    p = cli(tmp_path, *args)
    assert p.returncode == 0, p.stderr[-1500:]
    return p, (tmp_path / output).read_bytes().splitlines(keepends=True)


@pytest.mark.parametrize("mode", ["1", "2"])
def test_output_uses_the_species_cluster_column_names(tmp_path, mode):
    _inputs(tmp_path)
    _, new = _run(tmp_path, "Tree_Comparator", mode, "new.tsv")
    header = new[0].decode().rstrip("\r\n").split("\t")
    assert [c for c in header if "distance" in c] == NEW_COLUMNS and len(new) > 1
    assert not any("mulrf" in c.lower() for c in header)


@pytest.mark.parametrize("old_name", ["MulRF_Distance", "SpeciesCluster_Distance"])
def test_removed_command_names_are_rejected(tmp_path, old_name):
    _inputs(tmp_path)
    p = cli(tmp_path, old_name, "--mode", "1", "--input_GF_list", "gf.txt", "--input_imap", "imap")
    assert p.returncode == 2 and "invalid choice" in p.stderr
    with pytest.raises(ImportError):
        __import__(f"phylotracer.{old_name}")


def test_known_values_in_mode_2(tmp_path):
    _inputs(tmp_path)
    _, lines = _run(tmp_path, "Tree_Comparator", "2", "d.tsv")
    header = lines[0].decode().rstrip("\r\n").split("\t")
    rows = {l.decode().split("\t")[0]: dict(zip(header, l.decode().rstrip("\r\n").split("\t"))) for l in lines[1:]}
    # species tree (((A,B),(C,D)),E): clusters {A,B}, {C,D}, {A,B,C,D}
    assert rows["GF2"]["species_cluster_distance"] == "0"
    assert rows["GF1"]["species_cluster_distance"] == "0"       # both copies agree with the species tree
    assert rows["GF3"]["species_cluster_distance"] == "4"       # {A,C},{B,D} versus {A,B},{C,D}
    assert rows["GF3"]["maximum_possible_species_cluster_distance"] == "6"
    assert float(rows["GF3"]["normalized_species_cluster_distance"]) == pytest.approx(4 / 6, abs=1e-6)


def test_default_output_file_name(tmp_path):
    _inputs(tmp_path)
    p = cli(tmp_path, "Tree_Comparator", "--mode", "1", "--input_GF_list", "gf.txt", "--input_imap", "imap")
    assert p.returncode == 0 and (tmp_path / "species_cluster_distance.tsv").exists(), p.stderr[-800:]


def test_help_lists_the_new_command_and_not_the_alias(tmp_path):
    p = cli(tmp_path, "Tree_Comparator", "--help")
    assert p.returncode == 0 and "not the MulRF distance" in p.stdout
    p = cli(tmp_path)
    usage = p.stdout.split("Usage:")[1]
    assert "Tree_Comparator" in usage and "MulRF_Distance" not in usage and "SpeciesCluster_Distance" not in usage


def test_rooter_keeps_the_old_function_name_as_alias():
    from phylotracer import Phylo_Rooter

    assert Phylo_Rooter.calculate_mulrf_rf_distance is Phylo_Rooter.calculate_species_cluster_rf
