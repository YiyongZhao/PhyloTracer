"""Duet round-3 review fixes (folder 74_duet_r3_fixes, branch fix/duet-r3-20261213).

Each section names the review item; every test failed on 729f3370 before its fix.
"""

import logging
import math
import re

from phylotracer import read_tree
from phylotracer.Phylo_Rooter import _unroot_keep_lengths


# --- R3-01: merged root-edge support of _unroot_keep_lengths ignores an unknown (NaN) side ----------

def _inner_support(newick):
    """Support of the one internal non-root node left after unrooting a four-leaf tree."""
    tree = _unroot_keep_lengths(read_tree(newick))
    inner = [n for n in tree.traverse() if not n.is_leaf() and not n.is_root()]
    assert len(inner) == 1
    return inner[0].support


def test_unroot_merged_support_ignores_unknown_side_either_order():
    # (C,D) has no label in a tree with supports, so its support is unknown (NaN)
    assert _inner_support("((A:1,B:1)95:1,(C:1,D:1):1);") == 95
    assert _inner_support("((C:1,D:1):1,(A:1,B:1)95:1);") == 95


def test_unroot_merged_support_both_numeric_takes_the_larger():
    assert _inner_support("((A:1,B:1)95:1,(C:1,D:1)80:1);") == 95
    assert _inner_support("((C:1,D:1)80:1,(A:1,B:1)95:1);") == 95


def test_unroot_merged_support_both_unknown_stays_unknown():
    tree = _unroot_keep_lengths(read_tree("(((A:1,B:1)90:1,E:1):1,(C:1,D:1):1);"))
    merged = [n for n in tree.children if not n.is_leaf() and set(n.get_leaf_names()) != {"A", "B"}]
    # whichever root child was kept, the merged edge carries the two unknown supports
    assert len(merged) == 1 and math.isnan(merged[0].support)
