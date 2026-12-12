"""Species-cluster distance (SpeciesCluster_Distance) must not count gene copies of one
species as topological conflict.

Background (review 2026-12-05, A7/A15): a node grouping copies of a single
species, e.g. (A_1,A_2), has the species cluster {A}; the species tree has no
such internal cluster, so the node always counted as a mismatch. A multi-copy
tree in full agreement with the species tree therefore had a non-zero distance,
and removing redundant copies lowered the distance whatever the topology.
Single-species clusters are now ignored; single-copy results are unchanged.
"""

import random

import pytest
from ete3 import Tree

from phylotracer.SpeciesCluster_Distance import compute_species_cluster_distance, compute_species_cluster_distance_between_gene_trees

SP = Tree("((A,B),(C,D));")


def _d(newick):
    t = Tree(newick)
    return compute_species_cluster_distance(t, SP, {l: l.split("_")[0] for l in t.get_leaf_names()})["normalized_distance"]


def test_concordant_multicopy_tree_has_zero_distance():
    assert _d("(((A_1,A_2),B_1),(C_1,D_1));") == 0
    assert _d("(((A_1,A_2),(B_1,(B_2,B_3))),((C_1,C_2),D_1));") == 0


def test_misplaced_copy_is_still_conflict():
    assert _d("(((A_1,C_2),B_1),(C_1,D_1));") > 0


def test_single_copy_results_unchanged():
    assert _d("((A_1,B_1),(C_1,D_1));") == 0
    assert _d("((A_1,C_1),(B_1,D_1));") == 1.0


def test_duplication_only_trees_are_concordant():
    rng = random.Random(1)
    sp = Tree("(((A,B),(C,D)),((E,F),(G,H)));")
    for _ in range(50):
        g = sp.copy()
        for leaf in g.get_leaves():  # in-paralogs: replace a leaf by a clade of copies
            k = rng.choice([1, 1, 2, 3])
            name = leaf.name
            if k == 1:
                leaf.name = f"{name}_1"
            else:
                leaf.name = ""
                for i in range(k):
                    leaf.add_child(name=f"{name}_{i+1}")
        imap = {l: l.split("_")[0] for l in g.get_leaf_names()}
        assert compute_species_cluster_distance(g, sp, imap)["normalized_distance"] == 0


def test_mode1_gene_vs_gene_ignores_single_species_clusters():
    t1 = Tree("(((A_1,A_2),B_1),(C_1,D_1));")
    t2 = Tree("((A_1,B_1),(C_1,(D_1,D_2)));")
    m = {l: l.split("_")[0] for t in (t1, t2) for l in t.get_leaf_names()}
    r = compute_species_cluster_distance_between_gene_trees(t1, t2, m, m)
    assert r["normalized_species_cluster_distance"] == 0
