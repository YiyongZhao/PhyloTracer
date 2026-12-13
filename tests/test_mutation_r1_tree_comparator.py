"""Mutation round 1 (5_revision/59_mutation_tests): hand cases for surviving mutants of watchdog round 1 in
Tree_Comparator (WD1-M7: species_level_rf shared-species mask, compute_species_cluster_distance with two
shared species). Inputs are binary rooted trees. Expected values are derived by hand (comments).
"""

import pytest
from ete3 import Tree

from phylotracer.Tree_Comparator import (
    compute_species_cluster_distance,
    species_keys,
    species_level_rf,
    tree_arrays,
)


def _arrays(gene, species):
    names = sorted({x.split("_")[0] for nwk in (gene, species) for x in Tree(nwk).get_leaf_names()})
    index = {n: i for i, n in enumerate(names)}
    out = []
    for nwk in (gene, species):
        t = Tree(nwk)
        out.append(tree_arrays(t, {x: x.split("_")[0] for x in t.get_leaf_names()}, index))
    return out[0], out[1], species_keys(names)


@pytest.mark.parametrize("rooted", [False, True])
@pytest.mark.parametrize("gene,species", [
    # species tree has E, the gene tree does not: X = {A,B,C,D}; S|X = ((A,B),(C,D)) = G^X -> 0
    ("((A_1,B_1),(C_1,D_1));", "((A,B),(C,(D,E)));"),
    # gene tree has Z, the species tree does not: X = {A,B,C,D}; G^X = ((A,B),(C,D)) = S|X -> 0
    ("((A_1,B_1),(C_1,(D_1,Z_1)));", "((A,B),(C,D));"),
])
def test_species_level_rf_is_computed_on_the_shared_species_only(gene, species, rooted):
    g, s, keys = _arrays(gene, species)
    assert species_level_rf(g, s, keys, rooted) == 0


@pytest.mark.parametrize("rooted,expected", [(False, 2), (True, 4)])
def test_species_level_rf_counts_conflicting_clusters_on_shared_species(rooted, expected):
    # X = {A,B,C,D} (E only in the species tree). Unrooted: G^X split AC|BD vs S|X split AB|CD -> 2.
    # Rooted: G^X clusters {A,C}, {B,D} vs S|X clusters {A,B}, {C,D} -> symmetric difference 4.
    g, s, keys = _arrays("((A_1,C_1),(B_1,D_1));", "((A,B),(C,(D,E)));")
    assert species_level_rf(g, s, keys, rooted) == expected


def test_species_cluster_distance_with_two_shared_species_is_zero():
    # gene tree species {A,B}, species tree ((A,B),C): 2 shared species -> no cluster with
    # 1 < size < 2 can exist, so distance 0 of maximum 0, no error (M142 "< 2" -> "<= 2" reports NA)
    res = compute_species_cluster_distance(Tree("(A_1,(B_1,B_2));"), Tree("((A,B),C);"),
                                           {"A_1": "A", "B_1": "B", "B_2": "B"})
    assert res["n_shared_species"] == 2
    assert (res["distance"], res["max_distance"], res["error"]) == (0, 0, "")
