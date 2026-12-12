"""Phylo_Rooter speed-up (2026-12-12, 5_revision/30): the light tree copy equals ete3's copy.
(The other equivalence tests covered composite-score code removed in 1.1.0.)
"""

import random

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
