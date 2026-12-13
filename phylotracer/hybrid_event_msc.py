"""Exact rooted gene-tree topology probabilities under the multispecies coalescent.

Used by Hybrid_Event. The species tree is a tree of gene SLOTS (one lineage each):
an allopolyploid or duplication history in which every slot carries one lineage is
a MUL-tree, and with one lineage per leaf it is an ordinary MSC species tree whose
leaves are slots. Only internal branch lengths (coalescent units) matter.

Tree format::

    "name"                         leaf slot
    (length_above, left, right)    internal node; the root has length INF

The probabilities come from the Kingman jump chain over forests of labelled
clades combined with the pure-death distribution of the number of lineages on
each branch (matrix exponential). Validation (2026-12-12): three-leaf trees agree
with the closed form to machine precision; six-leaf trees agree with 200,000
msprime replicates within sampling noise.
"""
from __future__ import annotations

from collections import defaultdict
from functools import lru_cache

import numpy as np
from scipy.linalg import expm

INF = float("inf")


def _key(clade) -> str:
    return repr(clade)


def pair(a, b):
    """Canonical (order-free) representation of the clade joining a and b."""
    return (a, b) if _key(a) <= _key(b) else (b, a)


def _state(clades) -> tuple:
    return tuple(sorted(clades, key=_key))


@lru_cache(maxsize=None)
def _chain(state):
    """Distributions over forests after m = 0..k-1 uniformly random merges."""
    out = [{state: 1.0}]
    cur = {state: 1.0}
    for _ in range(1, len(state)):
        nxt = defaultdict(float)
        for s, p in cur.items():
            n = len(s)
            w = p / (n * (n - 1) / 2)
            for i in range(n):
                for j in range(i + 1, n):
                    rest = [s[x] for x in range(n) if x != i and x != j]
                    nxt[_state(rest + [pair(s[i], s[j])])] += w
        out.append(dict(nxt))
        cur = nxt
    return out


@lru_cache(maxsize=None)
def _remaining(k: int, t: float) -> tuple:
    """P(j lineages remain | k lineages at the start of a branch of length t), j = 1..k."""
    if t == INF:
        v = np.zeros(k)
        v[0] = 1.0
        return tuple(v)
    q = np.zeros((k, k))
    for j in range(2, k + 1):
        r = j * (j - 1) / 2
        q[j - 1, j - 1] = -r
        q[j - 1, j - 2] = r
    return tuple(expm(q * t)[k - 1])


def _evolve(dist, t):
    if t == 0:
        return dist
    out = defaultdict(float)
    for s, p in dist.items():
        k = len(s)
        if k == 1:
            out[s] += p
            continue
        gj = _remaining(k, t)
        chain = _chain(s)
        for j in range(1, k + 1):
            if gj[j - 1] < 1e-300:
                continue
            for s2, q in chain[k - j].items():
                out[s2] += p * gj[j - 1] * q
    return out


def _recurse(node):
    if isinstance(node, str):
        return {(node,): 1.0}
    length, a, b = node
    da, db = _recurse(a), _recurse(b)
    comb = defaultdict(float)
    for sa, pa in da.items():
        for sb, pb in db.items():
            comb[_state(list(sa) + list(sb))] += pa * pb
    return _evolve(comb, length)


def gene_tree_dist(tree) -> dict:
    """{rooted gene-tree topology (nested canonical pairs of slot names): probability}."""
    out = {}
    for s, p in _recurse(tree).items():
        assert len(s) == 1
        out[s[0]] = out.get(s[0], 0.0) + p
    return out


def relabel_prune(clade, label, lost):
    """Rename leaves with ``label`` and drop leaves in ``lost``; returns a canonical topology."""
    if isinstance(clade, str):
        return None if clade in lost else label.get(clade, clade)
    a = relabel_prune(clade[0], label, lost)
    b = relabel_prune(clade[1], label, lost)
    if a is None:
        return b
    if b is None:
        return a
    return pair(a, b)


def observed(dist, label) -> dict:
    """Topology distribution after renaming slots to observed labels."""
    out = defaultdict(float)
    for c, p in dist.items():
        out[relabel_prune(c, label, ())] += p
    return dict(out)
