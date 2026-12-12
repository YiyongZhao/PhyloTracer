"""Duplications below the species-tree root need named species-tree nodes (2026-12-12).

``annotate_gene_tree`` stores the mapped species-tree node by name and
``find_dup_node`` looks it up again by name. Phylo_Rooter passed the species
tree as read, with unnamed internal nodes, so every internal map was "" and the
lookup returned the root: a duplication mapped two or more levels below the
root failed the depth test and was not counted (GD, SO, GD_consistency and the
GD candidates of the score). GD_Detector names the internal nodes first
(``num_sptree``). Phylo_Rooter no longer counts duplications (composite score removed in 1.1.0);
the mechanism test is kept for the other callers.
"""

from ete3 import PhyloTree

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
