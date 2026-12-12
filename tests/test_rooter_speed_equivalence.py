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
