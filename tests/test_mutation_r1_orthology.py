"""Mutation round 1 (5_revision/59_mutation_tests): hand cases for surviving mutants of watchdog round 1 in
Ortho_Retriever (WD1-M5: offcut_tre, iterator) and OrthoFilter_Mono (WD1-M6: find_nested_candidates).

Ortho_Retriever reads the species from the first three characters of a gene name (``count_sps_num`` and
ete3 PhyloTree), so genes are named AAA1, BBB2, ... Expected values are derived by hand (comments).
"""

from ete3 import PhyloTree, Tree

from phylotracer.Ortho_Retriever import _PruneSource, iterator, offcut_tre
from phylotracer.OrthoFilter_Mono import find_nested_candidates


def _sets(list_of_sets):
    return sorted(sorted(s) for s in list_of_sets)


# ----------------------------------------------------------------------------- Ortho_Retriever

def test_offcut_tre_keeps_a_two_species_offcut():
    # root: (AAA1,BBB1) species {AAA,BBB} vs ((AAA2,BBB2),CCC1) {AAA,BBB,CCC}: overlap -> duplication.
    # The side with fewer species is the offcut: {AAA1,BBB1}; no other node has a species overlap.
    # Offcuts with >= 2 species are returned (M106 "> 2" drops this one).
    principal, offcuts = offcut_tre(PhyloTree("((AAA1,BBB1),((AAA2,BBB2),CCC1));"), {})
    assert principal == {"AAA2", "BBB2", "CCC1"}
    assert _sets(offcuts) == [["AAA1", "BBB1"]]


def test_offcut_tre_drops_a_single_species_offcut():
    # root: AAA1 {AAA} vs ((AAA2,BBB1),CCC1): duplication, offcut {AAA1} has one species -> not returned
    principal, offcuts = offcut_tre(PhyloTree("(AAA1,((AAA2,BBB1),CCC1));"), {})
    assert principal == {"AAA2", "BBB1", "CCC1"}
    assert offcuts == []


def test_iterator_recurses_into_paralog_offcuts():
    # One offcut {AAA1,BBB1,AAA2,BBB2}: 2 species, 4 genes -> paralog set, cut from the tree and split again.
    # Pruned tree ((AAA1,BBB1),(AAA2,BBB2)): root duplication, equal species and gene counts; mean length
    # 100 vs 50 -> the longer side (AAA1,BBB1) is the principal group, (AAA2,BBB2) the offcut, which has
    # 2 species and 2 genes -> ortholog set. Result: [{AAA1,BBB1}, {AAA2,BBB2}] (M109 "== []": no recursion).
    source = _PruneSource(PhyloTree("(((AAA1,BBB1),(AAA2,BBB2)),CCC1);"))
    lengths = {"AAA1": 100, "BBB1": 100, "AAA2": 50, "BBB2": 50, "CCC1": 70}
    out = iterator([{"AAA1", "BBB1", "AAA2", "BBB2"}], None, {}, [], None, lengths, source)
    assert _sets(out) == [["AAA1", "BBB1"], ["AAA2", "BBB2"]]


def test_iterator_keeps_ortholog_offcuts_without_reading_the_tree():
    # {AAA3,BBB3}: 2 species, 2 genes -> ortholog set, returned as is; no paralog set, so the tree
    # (tre_path None, no source) is never needed
    assert _sets(iterator([{"AAA3", "BBB3"}], None, {}, [], None, {})) == [["AAA3", "BBB3"]]


# ----------------------------------------------------------------------------- OrthoFilter_Mono

def _labels(tree):
    return {name: name[0] for name in tree.get_leaf_names()}


def test_nested_clade_as_large_as_the_host_lineage_is_not_a_candidate():
    # X = (b1,b2) sits between host genes a1 (sister) and a2 (aunt). Lineage a has 2 genes in the tree;
    # a clade qualifies only when it is smaller than its host lineage: size 2 >= 2 -> no candidate
    # (M119 "size > total" makes X a candidate). No other node qualifies (checked by hand: a1's aunt is a,
    # not b; P and GP contain the host lineage; (b3,b4) and GP hang from the root).
    t = Tree("((((b1,b2)100,a1)100,a2)100,(b3,b4)100);")
    assert find_nested_candidates(t, _labels(t), 50, 100.0, set(), True) == []


def test_nested_clade_smaller_than_the_host_lineage_is_a_candidate():
    # same, with a third host gene a3 outside: lineage a has 3 genes, X has 2 < 3, and lineage b still has
    # genes (b3,b4) outside the nesting region -> X is a candidate (cluster, host a)
    t = Tree("(((((b1,b2)100,a1)100,a2)100,a3)100,(b3,b4)100);")
    found = find_nested_candidates(t, _labels(t), 50, 100.0, set(), True)
    assert [(c["leaf_names"], c["host"], c["clades"], c["type"]) for c in found] == [
        (["b1", "b2"], "a", ["b"], "cluster")]
