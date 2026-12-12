"""annotate_gene_tree / find_dup_node: species sets by one post-order pass and memoized
species-tree lookups (Phylo_Rooter speed-up A1, 2026-12-12) give exactly the results of the
earlier code, which is kept here as the reference (``_annotate_reference``,
``_find_dup_node_reference``: PhyloTracer ce73124e, unchanged).

Random gene trees (multi-copy, polytomies, species missing from the species tree, leaves
without ``_``) against named, numbered and unnamed species trees; every threshold and both
support modes; with and without one ``SpeciesTreeLookup`` shared by many gene trees.
"""

import random

import pytest
from ete3 import PhyloTree

from phylotracer import (
    SpeciesTreeLookup,
    annotate_gene_tree,
    find_dup_node,
    get_node_support_percent,
    get_species_set,
    infer_support_scale,
    judge_support,
    map_species_set_to_node,
    normalize_support_threshold,
    num_sptree,
    species_sets_by_node,
)


def _annotate_reference(gene_tree, species_tree):
    for s_node in species_tree.traverse("preorder"):
        s_node.add_feature("depth", 0 if s_node.up is None else s_node.up.depth + 1)
    for node in gene_tree.traverse("postorder"):
        curr_sps = get_species_set(node)
        if not curr_sps:
            continue
        try:
            if len(curr_sps) == 1:
                mapped_node = species_tree & list(curr_sps)[0]
            else:
                mapped_node = species_tree.get_common_ancestor(list(curr_sps))
            node.add_feature("map", mapped_node.name)
            node.add_feature("depth", mapped_node.depth)
        except Exception:
            node.add_feature("map", "unknown")
            node.add_feature("depth", None)
        if not node.is_leaf() and len(node.get_children()) == 2:
            children = node.get_children()
            overlap_num = len(get_species_set(children[0]) & get_species_set(children[1]))
            node.add_feature("overlap", overlap_num)
            node.add_feature("is_gd", overlap_num >= 1)
        else:
            node.add_feature("overlap", 0)
            node.add_feature("is_gd", False)
    return gene_tree


def _find_dup_node_reference(gene_tree, species_tree, gd_support=50, clade_support=0, dup_species_num=2,
                             dup_species_percent=0, max_topology_distance=1, support_scale_mode="auto"):
    dup_nodes = []
    if support_scale_mode == "auto":
        scale = infer_support_scale(gene_tree)
        gd_cutoff = normalize_support_threshold(gd_support)
        clade_cutoff = normalize_support_threshold(clade_support)

        def passes(n, cutoff):
            return get_node_support_percent(n, scale) >= cutoff
    else:
        def passes(n, cutoff):
            return judge_support(n.support, cutoff)
        gd_cutoff, clade_cutoff = gd_support, clade_support
    for node in gene_tree.traverse("postorder"):
        if node.is_leaf() or not getattr(node, "is_gd", False):
            continue
        if not passes(node, gd_cutoff):
            continue
        children = node.get_children()
        if len(children) != 2:
            continue
        if any(not passes(c, clade_cutoff) for c in children):
            continue
        if not hasattr(node, "map") or node.map == "unknown":
            continue
        try:
            species_set = get_species_set(species_tree & node.map)
        except Exception:
            continue
        if not species_set:
            continue
        overlap_sps = get_species_set(children[0]) & get_species_set(children[1])
        overlap_num = len(overlap_sps)
        if overlap_num < dup_species_num:
            continue
        if overlap_num / len(species_set) < dup_species_percent:
            continue
        dup_map = map_species_set_to_node(species_tree, overlap_sps)
        if dup_map is None:
            continue
        clade_map = species_tree & node.map
        if abs(clade_map.depth - dup_map.depth) > max_topology_distance:
            continue
        dup_nodes.append(node)
    return dup_nodes


SPECIES = [f"sp{i}" for i in range(12)]


def _species_tree(rng, style):
    tree = PhyloTree()
    tree.populate(len(SPECIES), names_library=list(SPECIES), random_branches=True)
    if style == "numbered":
        num_sptree(tree)
    elif style == "user":
        for k, node in enumerate(tree.traverse()):
            if not node.is_leaf():
                node.name = f"clade{k}"
    elif style == "repeated":            # e.g. support values read as names
        for node in tree.traverse():
            if not node.is_leaf():
                node.name = rng.choice(["90", "100"])
    return tree


def _gene_tree(rng, n_leaves):
    names = []
    for k in range(n_leaves):
        sp = rng.choice(SPECIES + ["spX"])     # spX is not in the species tree
        names.append(sp if rng.random() < 0.03 else f"{sp}_g{k}")
    tree = PhyloTree()
    tree.populate(n_leaves, names_library=names, random_branches=True)
    for node in tree.traverse():
        if not node.is_leaf():
            node.support = rng.choice([0.2, 0.6, 0.95, 1.0, 40, 75, 100])
    for node in list(tree.traverse()):        # a few polytomies
        if not node.is_leaf() and not node.is_root() and rng.random() < 0.05:
            node.delete()
    return tree


def _features(tree):
    return [(n.name, getattr(n, "map", "-"), getattr(n, "depth", "-"), getattr(n, "overlap", "-"),
             getattr(n, "is_gd", "-")) for n in tree.traverse("postorder")]


@pytest.mark.parametrize("style", ["unnamed", "numbered", "user", "repeated"])
def test_annotation_and_gd_detection_equal_the_reference(style):
    rng = random.Random(f"a1-{style}")
    species_tree = _species_tree(rng, style)
    shared = SpeciesTreeLookup(species_tree)
    settings = [dict(), dict(gd_support=0, clade_support=0, dup_species_num=1),
                dict(gd_support=80, clade_support=50, dup_species_num=3, dup_species_percent=0.3,
                     max_topology_distance=0),
                dict(support_scale_mode="legacy"), dict(max_topology_distance=2)]
    n_gd = 0
    for k in range(60):
        gene = _gene_tree(rng, rng.choice([4, 10, 30, 80]))
        a = _annotate_reference(gene.copy(), species_tree)
        for lookup in (None, shared):
            b = annotate_gene_tree(gene.copy(), species_tree, lookup)
            assert _features(a) == _features(b)
            for kwargs in settings:
                ref = [n.name + str(n.support) for n in _find_dup_node_reference(a, species_tree, **kwargs)]
                got = [n.name + str(n.support) for n in find_dup_node(b, species_tree, lookup=lookup, **kwargs)]
                # node identity: compare postorder positions
                pos_a = {n: i for i, n in enumerate(a.traverse("postorder"))}
                pos_b = {n: i for i, n in enumerate(b.traverse("postorder"))}
                assert [pos_a[n] for n in _find_dup_node_reference(a, species_tree, **kwargs)] == \
                       [pos_b[n] for n in find_dup_node(b, species_tree, lookup=lookup, **kwargs)]
                assert ref == got
                n_gd += len(got)
    assert n_gd > 0


def test_species_sets_by_node_equal_get_species_set():
    rng = random.Random("sets")
    for _ in range(20):
        gene = _gene_tree(rng, 40)
        sets = species_sets_by_node(gene)
        assert all(sets[n] == get_species_set(n) for n in gene.traverse())


def test_lookup_of_another_species_tree_is_not_used():
    rng = random.Random("other")
    sp1, sp2 = _species_tree(rng, "numbered"), _species_tree(rng, "numbered")
    gene = _gene_tree(rng, 30)
    a = annotate_gene_tree(gene.copy(), sp2)
    b = annotate_gene_tree(gene.copy(), sp2, SpeciesTreeLookup(sp1))
    assert _features(a) == _features(b)
