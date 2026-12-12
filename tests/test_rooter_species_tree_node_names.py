"""Phylo_Rooter counts duplications below the species-tree root (2026-12-12).

``annotate_gene_tree`` stores the mapped species-tree node by name and
``find_dup_node`` looks it up again by name. Phylo_Rooter passed the species
tree as read, with unnamed internal nodes, so every internal map was "" and the
lookup returned the root: a duplication mapped two or more levels below the
root failed the depth test and was not counted (GD, SO, GD_consistency and the
GD candidates of the score). GD_Detector names the internal nodes first
(``num_sptree``); Phylo_Rooter now does the same on a copy.
"""

import csv

import pytest
from ete3 import PhyloTree

import phylotracer.Phylo_Rooter as PR
from phylotracer import annotate_gene_tree, find_dup_node, num_sptree

SP_UNNAMED = "(O,((A,B),(C,D)));"
SP_USER_NAMES = "(O,((A,B)Ab,(C,D)Cd)Ingroup)Top;"
# one duplication at the (A,B) node, two levels below the species-tree root
GENE = "(O_1:1,(((A_1:1,B_1:1)100:1,(A_2:1,B_2:1)100:1)100:1,(C_1:1,D_1:1)100:1)100:1);"
LEAVES = ["O_1", "A_1", "B_1", "A_2", "B_2", "C_1", "D_1"]
IDENTITY = {name: name for name in LEAVES}


def _gd_count(species_tree):
    tree = PhyloTree(GENE)
    annotate_gene_tree(tree, species_tree)
    return len(find_dup_node(tree, species_tree, support_scale_mode="auto"))


def test_lookup_by_name_needs_named_internal_nodes():
    # the mechanism: with unnamed internal nodes the GD is lost, with numbered ones it is found
    assert _gd_count(PhyloTree(SP_UNNAMED)) == 0
    assert _gd_count(num_sptree(PhyloTree(SP_UNNAMED))) == 1


def test_numbered_species_tree_copies_and_keeps_user_names():
    unnamed = PhyloTree(SP_UNNAMED)
    numbered = PR.numbered_species_tree(unnamed)
    assert numbered is not unnamed
    assert [n.name for n in unnamed.traverse() if not n.is_leaf()] == ["", "", "", ""]
    assert sorted(n.name for n in numbered.traverse() if not n.is_leaf()) == ["S0", "S1", "S2", "S3"]
    named = PhyloTree(SP_USER_NAMES, format=1)
    assert PR.numbered_species_tree(named) is named
    # repeated internal names (e.g. support values read as names) are numbered too
    repeated = PhyloTree("(O,((A,B)x,(C,D)x)y)z;", format=1)
    assert PR.numbered_species_tree(repeated) is not repeated


@pytest.mark.parametrize("root_mode", ["outgroup_first", "composite"])
def test_root_one_tree_counts_the_duplication(tmp_path, root_mode):
    (tmp_path / "t.nwk").write_text(GENE + "\n")
    rows = {}
    for label, newick, fmt in (("unnamed", SP_UNNAMED, 0), ("numbered", SP_UNNAMED, 0),
                               ("user", SP_USER_NAMES, 1)):
        species_tree = PhyloTree(newick, format=fmt)
        if label == "numbered":
            num_sptree(species_tree)
        before = species_tree.write(format=1, format_root_node=True)
        out = tmp_path / label / root_mode
        out.mkdir(parents=True)
        rows[label] = PR.root_one_tree("t", str(tmp_path / "t.nwk"), IDENTITY, IDENTITY, species_tree,
                                       {"deep": .3, "var": .1, "GD": .3, "species_overlap": .1,
                                        "gd_consistency": .1, "RF": .1}, str(out), root_mode=root_mode)
        # the caller's species tree (and its user-given names) is not changed
        assert species_tree.write(format=1, format_root_node=True) == before
    assert rows["unnamed"]["GD"] == 1
    for key in ("GD", "species_overlap", "gd_consistency", "deep", "RF", "root_method"):
        assert rows["unnamed"][key] == rows["numbered"][key] == rows["user"][key], key
    assert ((tmp_path / "unnamed" / root_mode / "t.nwk").read_text()
            == (tmp_path / "numbered" / root_mode / "t.nwk").read_text()
            == (tmp_path / "user" / root_mode / "t.nwk").read_text())


def test_root_main_stat_matrix_has_the_duplication(tmp_path, monkeypatch):
    (tmp_path / "t.nwk").write_text(GENE + "\n")
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("PHYLTR_OUTPUT_DIR_EXPLICIT", "1")
    species_tree = PhyloTree(SP_UNNAMED)
    PR.root_main({"t": str(tmp_path / "t.nwk")}, IDENTITY, IDENTITY, species_tree)
    with open(tmp_path / "stat_matrix.csv") as handle:
        row = next(csv.DictReader(handle))
    assert row["GD"] == "1"
    assert [n.name for n in species_tree.traverse() if not n.is_leaf()] == ["", "", "", ""]
