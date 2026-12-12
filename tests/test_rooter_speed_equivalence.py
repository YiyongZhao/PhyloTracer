"""Phylo_Rooter speed-ups (2026-12-12, 5_revision/30): each faster function returns exactly what
the earlier code returns. The earlier code is kept here (or in Phylo_Rooter as the fallback) as the
reference, and both are run on random trees.
"""

import random
from itertools import combinations

from ete3 import PhyloTree

import phylotracer.Phylo_Rooter as PR


def _random_tree(rng, n_leaves, n_species=8, polytomies=False):
    names = [f"S{rng.randrange(n_species)}x_g{k}" for k in range(n_leaves)]
    tree = PhyloTree()
    tree.populate(n_leaves, names_library=names, random_branches=True)
    for node in tree.traverse():
        node.dist = rng.choice([0.0, 0.1, 0.25, 0.5, 1.0, rng.random(), rng.random() * 1e-3])
        if not node.is_leaf():
            node.support = rng.choice([10, 50, 90, 100])
    if polytomies:
        for node in list(tree.traverse()):
            if not node.is_leaf() and not node.is_root() and rng.random() < 0.1:
                node.delete()
    return tree


# --- A2: pairwise outgroup MRCAs -------------------------------------------------------------------

def _pairwise_reference(tree, leaves):
    seen, out = set(), []
    for a, b in combinations(leaves, 2):
        names = tree.get_common_ancestor([a, b]).get_leaf_names()
        if frozenset(names) not in seen:
            seen.add(frozenset(names))
            out.append(sorted(names))
    return out


def test_pairwise_mrcas_by_bisection_equal_all_pairs():
    rng = random.Random("a2")
    checked = 0
    for k in range(150):
        tree = _random_tree(rng, rng.choice([3, 6, 20, 60]), polytomies=k % 3 == 0)
        leaves = [leaf for leaf in tree.get_leaves() if rng.random() < 0.4]
        if len(leaves) < 2:
            continue
        got, seen = [], set()
        for names in PR._pairwise_mrca_leaf_sets(tree, leaves):
            if frozenset(names) not in seen:
                seen.add(frozenset(names))
                got.append(sorted(names))
        assert got == _pairwise_reference(tree, leaves)
        checked += 1
    assert checked > 100


# --- A3: TipDev / MinVar candidates without tree copies ---------------------------------------------

def _scores(scored):
    return [(repr(a), repr(b), order, c) for a, b, order, c in scored]


def test_statistical_scores_without_copies_equal_materialized_rerootings():
    rng = random.Random("a3")
    checked = 0
    for k in range(120):
        tree = _random_tree(rng, rng.choice([4, 9, 30, 90]), polytomies=k % 4 == 0)
        if k % 2:
            tree = PR._canonical_start_tree(tree)
        internal = [n for n in tree.traverse() if not n.is_leaf() and not n.is_root()]
        fast = PR._statistical_scores_without_copies(tree, internal)
        if fast is None:
            continue
        assert _scores(fast) == _scores(PR._statistical_scores_by_copies(tree, internal))
        checked += 1
    assert checked > 100


def test_statistical_scores_fall_back_for_a_three_child_root():
    tree = PhyloTree("(A_1:1,B_1:2,(C_1:1,D_1:3):1);")
    internal = [n for n in tree.traverse() if not n.is_leaf() and not n.is_root()]
    assert PR._statistical_scores_without_copies(tree, internal) is None
    tipdev, minvar = PR._select_statistical_root_candidate_descriptors(tree, 3)
    assert [c.leaf_names for c in tipdev] == [("C_1", "D_1")] == [c.leaf_names for c in minvar]


# --- A4: candidate de-duplication, BLV and RF without copies ----------------------------------------

def _by_node_set_reference(base_tree, node_list, method):
    candidates, seen = [], set()
    for node in node_list:
        try:
            leaf_names = node.get_leaf_names()
            tree = PR._materialize_root_candidate(base_tree, PR._candidate_from_leaf_names(method, leaf_names))
            if tree == tree.get_tree_root() and len(leaf_names) == len(base_tree):
                continue
            sig = PR._root_signature(tree)
            if sig in seen:
                continue
            seen.add(sig)
            candidates.append(PR._candidate_from_leaf_names(method, leaf_names))
        except Exception:
            continue
    return candidates


def _merge_reference(base_tree, *groups):
    merged, seen = [], set()
    for group in groups:
        for candidate in group:
            try:
                sig = PR._root_signature(PR._materialize_root_candidate(base_tree, candidate))
            except Exception:
                continue
            if sig in seen:
                continue
            seen.add(sig)
            merged.append(candidate)
    return merged


def test_candidate_deduplication_without_copies():
    rng = random.Random("a4-sig")
    for k in range(120):
        tree = PR._canonical_start_tree(_random_tree(rng, rng.choice([4, 12, 40]), polytomies=k % 3 == 0))
        nodes = list(tree.traverse())
        picked = [rng.choice(nodes) for _ in range(rng.randrange(1, 15))]
        assert PR._candidate_descriptors_by_node_set(tree, picked, "GD") == _by_node_set_reference(tree, picked, "GD")
        leaves = tree.get_leaf_names()
        groups = []
        for method in ("outgroup", "GD", "TipDev"):
            group = [PR._candidate_from_leaf_names(method, n.get_leaf_names()) for n in rng.sample(nodes, min(6, len(nodes)))]
            group.append(PR._candidate_from_leaf_names(method, rng.sample(leaves, 2)))   # not always a clade
            group.append(PR._candidate_from_leaf_names(method, leaves))                  # all leaves
            if k % 5 == 0:
                group.append(PR._candidate_from_leaf_names(method, ["not_in_tree"]))
            groups.append(group)
        assert PR._merge_unique_root_candidate_descriptors(tree, *groups) == _merge_reference(tree, *groups)


def test_clade_tip_variance_equals_get_distance():
    from phylotracer import compute_tip_to_root_branch_length_variance
    rng = random.Random("a4-var")
    for _ in range(60):
        tree = _random_tree(rng, rng.choice([2, 5, 30]))
        for clade in tree.traverse():
            got = PR._variance_of_distances(PR._root_to_tip_distances(clade, clade=True))
            assert repr(got) == repr(compute_tip_to_root_branch_length_variance(clade))


def test_species_cluster_rf_with_cached_species_side():
    from phylotracer import SpeciesTreeLookup, num_sptree
    rng = random.Random("a4-rf")
    species_tree = PhyloTree()
    species_tree.populate(8, names_library=[f"S{i}x" for i in range(7)] + ["Other"], random_branches=True)
    num_sptree(species_tree)
    lookup = SpeciesTreeLookup(species_tree)
    values = set()
    for k in range(150):
        tree = _random_tree(rng, rng.choice([2, 3, 8, 40]), n_species=rng.choice([1, 3, 9]), polytomies=k % 4 == 0)
        expected = PR.calculate_species_cluster_rf(tree, species_tree)
        assert repr(PR._species_cluster_rf(tree, species_tree, lookup)) == repr(expected)
        assert repr(PR._species_cluster_rf(tree, species_tree)) == repr(expected)
        values.add(expected)
    assert len(values) > 5


# --- A5: light tree copy ---------------------------------------------------------------------------

def _node_state(tree):
    out = []
    for node in tree.traverse("preorder"):
        attrs = {k: v for k, v in node.__dict__.items() if k not in ("_up", "_children")}
        values = [repr(sorted(attrs[k])) if isinstance(attrs[k], set) else repr(attrs[k]) for k in sorted(attrs)]
        out.append((sorted(attrs), values, len(node.children),
                    node.up.name if node.up is not None else None))
    return out


def test_light_copy_equals_pickle_copy():
    from phylotracer import annotate_gene_tree, num_sptree
    rng = random.Random("a5")
    species_tree = num_sptree(PhyloTree("((S0x,S1x),((S2x,S3x),(S4x,(S5x,(S6x,S7x)))));"))
    for k in range(40):
        tree = annotate_gene_tree(PR._canonical_start_tree(_random_tree(rng, rng.choice([3, 10, 50]))), species_tree)
        light, deep = PR._light_copy(tree), tree.copy()
        assert _node_state(light) == _node_state(deep)
        assert light.write(format=1, features=[]) == deep.write(format=1, features=[]) == tree.write(format=1, features=[])
        assert all(a is not b for a, b in zip(light.traverse(), tree.traverse()))
        # re-rooting the copy leaves the original unchanged
        before = tree.write(format=1, features=[])
        target = rng.choice([n for n in light.traverse() if not n.is_root()])
        light.set_outgroup(target)
        assert tree.write(format=1, features=[]) == before
