"""A7/A15: the "MulRF" distance is a rooted species-cluster distance and is named so.

The command ``SpeciesCluster_Distance`` and the columns ``species_cluster_distance``,
``maximum_possible_species_cluster_distance`` and ``normalized_species_cluster_distance``
replace ``MulRF_Distance`` / ``mulrf_distance`` .... The old command, module and
function names stay as deprecated aliases with a warning. The numbers do not change.
"""

import os
import warnings

import pytest
from ete3 import Tree

from _release_helpers import REPO, SPECIES_TREE, TREE_GD, TREE_NO_GD, cli, write_inputs

from phylotracer.SpeciesCluster_Distance import LEGACY_COLUMN_NAMES

NEW_COLUMNS = [
    "species_cluster_distance",
    "maximum_possible_species_cluster_distance",
    "normalized_species_cluster_distance",
]
OLD_COLUMNS = ["mulrf_distance", "maximum_possible_mulrf_distance", "normalized_mulrf_distance"]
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
def test_new_command_and_deprecated_alias_give_the_same_numbers(tmp_path, mode):
    _inputs(tmp_path)
    p_new, new = _run(tmp_path, "SpeciesCluster_Distance", mode, "new.tsv")
    p_old, old = _run(tmp_path, "MulRF_Distance", mode, "old.tsv")

    new_header = new[0].decode().rstrip("\r\n").split("\t")
    old_header = old[0].decode().rstrip("\r\n").split("\t")
    assert [c for c in new_header if "distance" in c] == NEW_COLUMNS
    assert [c for c in old_header if "distance" in c] == OLD_COLUMNS
    assert [LEGACY_COLUMN_NAMES.get(c, c) for c in new_header] == old_header
    assert new[1:] == old[1:] and len(new) > 1, "only the header line may differ"

    assert "deprecated name" in p_old.stderr and "SpeciesCluster_Distance" in p_old.stderr
    assert "deprecated" not in p_new.stderr
    assert not any("mulrf" in c.lower() for c in new_header)


def test_known_values_in_mode_2(tmp_path):
    _inputs(tmp_path)
    _, lines = _run(tmp_path, "SpeciesCluster_Distance", "2", "d.tsv")
    header = lines[0].decode().rstrip("\r\n").split("\t")
    rows = {l.decode().split("\t")[0]: dict(zip(header, l.decode().rstrip("\r\n").split("\t"))) for l in lines[1:]}
    # species tree (((A,B),(C,D)),E): clusters {A,B}, {C,D}, {A,B,C,D}
    assert rows["GF2"]["species_cluster_distance"] == "0"
    assert rows["GF1"]["species_cluster_distance"] == "0"       # both copies agree with the species tree
    assert rows["GF3"]["species_cluster_distance"] == "4"       # {A,C},{B,D} versus {A,B},{C,D}
    assert rows["GF3"]["maximum_possible_species_cluster_distance"] == "6"
    assert float(rows["GF3"]["normalized_species_cluster_distance"]) == pytest.approx(4 / 6, abs=1e-6)


def test_default_output_file_names(tmp_path):
    _inputs(tmp_path)
    for command, name in (("SpeciesCluster_Distance", "species_cluster_distance.tsv"),
                          ("MulRF_Distance", "mulrf_distance.tsv")):
        p = cli(tmp_path, command, "--mode", "1", "--input_GF_list", "gf.txt", "--input_imap", "imap")
        assert p.returncode == 0 and (tmp_path / name).exists(), (command, p.stderr[-800:])


def test_help_lists_the_new_command_and_not_the_alias(tmp_path):
    p = cli(tmp_path, "SpeciesCluster_Distance", "--help")
    assert p.returncode == 0 and "not the MulRF distance" in p.stdout
    p = cli(tmp_path)
    assert "SpeciesCluster_Distance" in p.stdout and "MulRF_Distance" not in p.stdout.split("Usage:")[1]


def test_old_function_names_warn_and_return_the_old_keys():
    from phylotracer import MulRF_Distance as old
    from phylotracer import SpeciesCluster_Distance as new

    gene, species = Tree(TREE_CONFLICT), Tree(SPECIES_TREE)
    imap = {name: name.split("_")[0] for name in gene.get_leaf_names()}
    fresh = new.compute_species_cluster_distance(gene, species, imap)
    assert (fresh["distance"], fresh["max_distance"]) == (4, 6)
    with pytest.warns(DeprecationWarning, match="deprecated name"):
        legacy = old.compute_mulrf(gene, species, imap)
    assert (legacy["mulrf"], legacy["max_rf"], legacy["normalized_mulrf"]) == (
        fresh["distance"], fresh["max_distance"], fresh["normalized_distance"])
    assert "distance" not in legacy and "mulrf" not in fresh

    pair_new = new.compute_species_cluster_distance_between_gene_trees(gene, Tree(TREE_NO_GD), imap, imap)
    with pytest.warns(DeprecationWarning):
        pair_old = old.compute_mulrf_between_gene_trees(gene, Tree(TREE_NO_GD), imap, imap)
    assert [pair_old[c] for c in OLD_COLUMNS] == [pair_new[c] for c in NEW_COLUMNS]

    with warnings.catch_warnings():
        warnings.simplefilter("error")  # the new names must not warn
        new.compute_species_cluster_distance(gene, species, imap)


def test_rooter_keeps_the_old_function_name_as_alias():
    from phylotracer import Phylo_Rooter

    assert Phylo_Rooter.calculate_mulrf_rf_distance is Phylo_Rooter.calculate_species_cluster_rf


@pytest.mark.parametrize("mode", ["1", "2"])
def test_bundled_example_outputs_differ_from_the_old_ones_only_in_the_header(mode):
    folder = os.path.join(REPO, "example_data", "02_SpeciesCluster_Distance")
    with open(os.path.join(folder, f"species_cluster_distance_mode{mode}.tsv"), "rb") as handle:
        new = handle.read().splitlines(keepends=True)
    with open(os.path.join(folder, f"mulrf_mode{mode}.tsv"), "rb") as handle:
        old = handle.read().splitlines(keepends=True)
    assert new[1:] == old[1:] and len(new) > 1
    new_header = new[0].decode().rstrip("\r\n").split("\t")
    old_header = old[0].decode().rstrip("\r\n").split("\t")
    assert [LEGACY_COLUMN_NAMES.get(c, c) for c in new_header] == old_header and new_header != old_header
