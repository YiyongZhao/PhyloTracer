"""B10: the faster root-to-tip distances of Phylo_Rooter are bit-for-bit those of ete3."""

import random

import pytest
from ete3 import PhyloTree

from phylotracer import compute_tip_to_root_branch_length_variance
from phylotracer import Phylo_Rooter as rooter


def _random_tree(n_leaves, seed):
    rng = random.Random(seed)
    tree = PhyloTree()
    tree.populate(n_leaves, names_library=[f"S{i % 7}_{i}" for i in range(n_leaves)])
    for node in tree.traverse():
        # lengths with many digits, some tiny, some large, some zero
        node.dist = rng.choice([0.0, rng.random() * 1e-9, rng.random(), rng.random() * 1e3, 1 / 3, 0.1])
    return tree


def _old_distances(tree):
    return [tree.get_distance(leaf) for leaf in tree.iter_leaves()]


def _old_mad(tree):
    import numpy as np

    distances = _old_distances(tree)
    if len(distances) < 2:
        return 0.0
    median_val = float(np.median(distances))
    return float(np.mean([abs(x - median_val) for x in distances]))


@pytest.mark.parametrize("n_leaves,seed", [(2, 1), (3, 2), (17, 3), (64, 4), (200, 5)])
def test_distances_and_statistics_are_exactly_the_old_values(n_leaves, seed):
    tree = _random_tree(n_leaves, seed)
    new = rooter._root_to_tip_distances(tree)
    assert new == _old_distances(tree)                      # exact float equality, same order
    assert [d.hex() for d in new] == [d.hex() for d in _old_distances(tree)]
    assert rooter._tip_distance_meandev(tree) == _old_mad(tree)
    assert rooter._variance_of_distances(new) == compute_tip_to_root_branch_length_variance(tree)


def test_same_values_after_rerooting():
    tree = _random_tree(60, 11)
    internal = [n for n in tree.traverse() if not n.is_leaf() and not n.is_root()]
    for node in internal[:15]:
        copy = tree.copy("newick")
        target = copy.get_common_ancestor(node.get_leaf_names()) if len(node) > 1 else copy & node.name
        if target.is_root():
            continue
        copy.set_outgroup(target)
        assert rooter._root_to_tip_distances(copy) == _old_distances(copy)


def test_subtree_that_is_not_a_root_uses_the_library_call():
    tree = _random_tree(30, 21)
    child = tree.children[0]
    assert rooter._root_to_tip_distances(child) == _old_distances(child)
