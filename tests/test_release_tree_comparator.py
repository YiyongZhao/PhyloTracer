"""Tree_Comparator command line: name, output files, columns, NA rule, threads.

The command was called ``SpeciesCluster_Distance`` (and ``MulRF_Distance`` before that); both old
names are removed. ``--metric species_rf`` (default) gives the numbers of SpeciesCluster_Distance.
"""

import os

import pytest

from _release_helpers import REPO, TREE_GD, TREE_NO_GD, cli, write_inputs

from phylotracer.Tree_Comparator import output_columns

TREE_CONFLICT = "(((A_1:1,C_1:1)90:1,(B_1:1,D_1:1)90:1)95:1,E_1:3);"
TREE_OTHER_SPECIES = "((F_1:1,G_1:1):1,H_1:1);"          # shares no species with the others
TREE_ONE_SHARED = "((A_1:1,F_1:1):1,(G_1:1,H_1:1):1);"    # shares only A with the others


def _inputs(tmp_path, extra=None):
    trees = {"GF1": TREE_GD, "GF2": TREE_NO_GD, "GF3": TREE_CONFLICT}
    trees.update(extra or {})
    write_inputs(tmp_path, trees)


def _run(tmp_path, mode, *extra, out="out"):
    args = ["Tree_Comparator", "--mode", mode, "--input_GF_list", "gf.txt", "--input_imap", "imap",
            "--output_dir", out, *extra]
    if mode == "2":
        args += ["--input_sps_tree", "sp.nwk"]
    p = cli(tmp_path, *args)
    assert p.returncode == 0, p.stderr[-1500:]
    path = tmp_path / out / f"tree_comparator_mode{mode}.tsv"
    return path.read_bytes()


def _table(data):
    lines = data.decode().splitlines()
    header = lines[0].split("\t")
    return header, [dict(zip(header, line.split("\t"))) for line in lines[1:]]


@pytest.mark.parametrize("mode", ["1", "2"])
def test_output_file_and_columns(tmp_path, mode):
    _inputs(tmp_path)
    header, rows = _table(_run(tmp_path, mode))
    assert header == output_columns(mode, "species_rf")
    assert header[header.index("distance"):header.index("distance") + 3] == [
        "distance", "maximum_distance", "normalized_distance"]
    assert rows and all(r["metric"] == "species_rf" and r["rooted"] == "true" for r in rows)


@pytest.mark.parametrize("old_name", ["MulRF_Distance", "SpeciesCluster_Distance"])
def test_removed_command_names_are_rejected(tmp_path, old_name):
    _inputs(tmp_path)
    p = cli(tmp_path, old_name, "--mode", "1", "--input_GF_list", "gf.txt", "--input_imap", "imap")
    assert p.returncode == 2 and "invalid choice" in p.stderr
    # (an editable install of an older checkout may still provide the module, so check the files)
    assert not os.path.exists(os.path.join(REPO, "phylotracer", f"{old_name}.py"))


def test_output_option_is_gone(tmp_path):
    _inputs(tmp_path)
    p = cli(tmp_path, "Tree_Comparator", "--mode", "1", "--input_GF_list", "gf.txt", "--input_imap", "imap",
            "--output", "d.tsv")
    assert p.returncode == 2 and "unrecognized arguments: --output" in p.stderr


def test_known_values_in_mode_2(tmp_path):
    _inputs(tmp_path)
    _, rows = _table(_run(tmp_path, "2"))
    rows = {r["tre_id"]: r for r in rows}
    # species tree (((A,B),(C,D)),E): clusters {A,B}, {C,D}, {A,B,C,D}
    assert rows["GF2"]["distance"] == "0"
    assert rows["GF1"]["distance"] == "0"       # both copies agree with the species tree
    assert rows["GF3"]["distance"] == "4"       # {A,C},{B,D} versus {A,B},{C,D}
    assert rows["GF3"]["maximum_distance"] == "6"
    assert float(rows["GF3"]["normalized_distance"]) == pytest.approx(4 / 6, abs=1e-6)
    assert rows["GF3"]["shared_species_count"] == "5"


def test_default_output_directory(tmp_path):
    _inputs(tmp_path)
    p = cli(tmp_path, "Tree_Comparator", "--mode", "1", "--input_GF_list", "gf.txt", "--input_imap", "imap")
    assert p.returncode == 0, p.stderr[-800:]
    assert (tmp_path / "tree_comparator" / "tree_comparator_mode1.tsv").exists()


def test_help_lists_the_command_and_not_the_old_names(tmp_path):
    p = cli(tmp_path, "Tree_Comparator", "--help")
    assert p.returncode == 0 and "not the MulRF" in p.stdout and "--metric" in p.stdout
    usage = cli(tmp_path).stdout.split("Usage:")[1]
    assert "Tree_Comparator" in usage and "MulRF_Distance" not in usage and "SpeciesCluster_Distance" not in usage


# ----------------------------------------------------------------- NA rule (user decision 2026-12-12)

def test_every_pair_gets_a_row_and_the_na_rule(tmp_path):
    _inputs(tmp_path, {"GF4": TREE_OTHER_SPECIES, "GF5": TREE_ONE_SHARED})
    _, rows = _table(_run(tmp_path, "1"))
    assert len(rows) == 10                      # 5 trees, all pairs, no shared-species filter
    pairs = {(r["tre_id_1"], r["tre_id_2"]): r for r in rows}
    none = pairs[("GF1", "GF4")]                # no shared species: NA
    assert none["shared_species_count"] == "0"
    assert (none["distance"], none["maximum_distance"], none["normalized_distance"]) == ("NA", "NA", "NA")
    one = pairs[("GF1", "GF5")]                 # one shared species: no cluster possible
    assert one["shared_species_count"] == "1"
    assert (one["distance"], one["maximum_distance"], one["normalized_distance"]) == ("0", "0", "NA")
    conflict = pairs[("GF2", "GF3")]            # {A,B},{C,D} vs {A,C},{B,D}; {A,B,C,D} shared
    assert conflict["shared_species_cluster_count"] == "1"   # {A,B,C,D}
    _, mode2 = _table(_run(tmp_path, "2", out="out2"))
    mode2 = {r["tre_id"]: r for r in mode2}
    assert mode2["GF4"]["shared_species_count"] == "0" and mode2["GF4"]["distance"] == "NA"
    assert (mode2["GF5"]["distance"], mode2["GF5"]["normalized_distance"]) == ("0", "NA")


def test_no_common_cluster_gives_normalized_one(tmp_path):
    write_inputs(tmp_path, {"GF1": "(((A_1,B_1),C_1),(D_1,E_1));", "GF2": "(((A_1,C_1),D_1),(B_1,E_1));"})
    _, rows = _table(_run(tmp_path, "1"))
    assert rows[0]["distance"] == rows[0]["maximum_distance"] == "6"
    assert rows[0]["normalized_distance"] == "1.0"


@pytest.mark.parametrize("mode", ["1", "2"])
def test_output_is_byte_identical_for_any_number_of_threads(tmp_path, mode):
    _inputs(tmp_path, {"GF4": TREE_OTHER_SPECIES, "GF5": TREE_ONE_SHARED})
    one = _run(tmp_path, mode, "--threads", "1", out="t1")
    three = _run(tmp_path, mode, "--threads", "3", out="t3")
    assert one == three


def test_partial_support_mode2(tmp_path):
    _inputs(tmp_path)
    (tmp_path / "sp.nwk").write_text("(((A,B)97:1,(C,D):1)0:1,E);")
    one = _run(tmp_path, "2", "--threads", "1")
    assert one == _run(tmp_path, "2", "--threads", "2", out="parallel")
    assert {r["tre_id"]: r["distance"] for r in _table(one)[1]} == {"GF1": "0", "GF2": "0", "GF3": "4"}


@pytest.mark.parametrize("label", ["", "Named"])
def test_species_tree_preserved_across_pruning(tmp_path, label):
    from phylotracer import read_phylo_tree
    from phylotracer.Tree_Comparator import compute_species_cluster_distance

    def snapshot(tree):
        return [(n.name, n.dist, str(n.support), tuple(n.get_leaf_names())) for n in tree.traverse()]

    path = tmp_path / "sp.nwk"
    path.write_text(f"(((A,B)97:1,C){label}:1,(D,E)0:1);")
    sp = read_phylo_tree(str(path))
    before = snapshot(sp)
    assert {"nan", "0.0", "97.0"} <= {r[2] for r in before}
    for genes, expected in [("((A,B),(C,D));", 2), ("(((A,B),C),(D,E));", 0)]:
        path.write_text(genes)
        result = compute_species_cluster_distance(read_phylo_tree(str(path)), sp, {x: x for x in "ABCDE"})
        assert result["distance"] == expected
        assert snapshot(sp) == before


def test_deep_species_tree_projection():
    from ete3 import Tree

    from phylotracer.Tree_Comparator import compute_species_cluster_distance

    nwk = "g0:1"
    for i in range(1, 240):
        nwk = f"({nwk},g{i}:1)95:1"
    sp = Tree(nwk + ";")
    gene = Tree("((g0,g1),g239);")
    result = compute_species_cluster_distance(gene, sp, {g: g for g in gene.get_leaf_names()})
    assert result["distance"] == 0
    assert result["shared_bipartitions"] == 1
    assert len(sp) == 240


@pytest.mark.parametrize("nwk", [
    "(((A,B),C),((D,E),F));", "((A,B,C),D,(E,F));", "(A,B,C,D,E,F);", "(((((A,B),C),D),E),F);",
])
def test_shared_clusters_match_explicit_pruning(nwk):
    from itertools import combinations

    from ete3 import Tree

    from phylotracer.Tree_Comparator import get_bipartitions_species_tree

    tree = Tree(nwk)
    for k in range(2, 7):
        for keep in combinations("ABCDEF", k):
            pruned = Tree(nwk)
            pruned.prune(keep)
            expected = {frozenset(n.get_leaf_names()) for n in pruned.traverse()
                        if not n.is_leaf() and not n.is_root()}
            assert get_bipartitions_species_tree(tree, set(keep)) == expected
