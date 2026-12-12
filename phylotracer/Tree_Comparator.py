"""
Tree_Comparator: topological distances between gene trees, or between gene trees and a species tree.

The algorithm is chosen with ``--metric``.

species_rf (default)
--------------------
Both trees are read as rooted trees; a gene tree whose root has more than two
children is skipped before the run (``unrooted_gene_tree``; the same holds for
``mulrf --rooted``). For every internal node except the root,
the set of species below the node is taken; in a gene tree all copies of a
species count once, and only species present in both trees are kept. A set is
used as a "species cluster" if it holds more than one and fewer than all of the
shared species. The distance is the number of species clusters found in one
tree but not in the other (the size of the symmetric difference of the two
cluster sets); the maximum is the number of clusters in both trees.

This is a rooted, cluster-based Robinson-Foulds type distance on species sets.
It is not the MulRF distance. The command was called ``SpeciesCluster_Distance``
(and before that ``MulRF_Distance``); the numbers are the same.

mulrf
-----
Every gene copy is a leaf. Both trees are restricted to the shared species; a
species with one copy in one tree and k > 1 copies in the other is replaced in
the first tree by a star of k copies (the MulRF extension). The distance is
then counted on species-count vectors of edge sides (unrooted, default) or of
clusters (``--rooted``):

- single-copy / single-copy: Robinson-Foulds distance (RF);
- multi-copy / single-copy (mode 2 always compares with the species tree):
  MulRF of Chaudhary, Burleigh and Fernandez-Baca (2013);
- multi-copy / multi-copy: edge-side multiset distance (half the multiset
  symmetric difference of the side vectors); a polynomial lower bound of the
  NP-hard RF distance between multi-labelled trees.

Mode 2 also reports MulRF = species_level_rf + copy_structure_term (Molloy and
Warnow 2020, Lemma 13): the RF distance between the species tree and the gene
tree reduced to one leaf per species, and a term that depends on the gene tree
only. A duplication without any conflict therefore gives MulRF > 0.

Rows and NA values (both metrics)
---------------------------------
Every pair (mode 1) and every gene tree (mode 2) gets a row; there is no filter
on the number of shared species. No shared species: distance, maximum and
normalized distance are NA (``shared_species_count`` 0). Shared species but no
common cluster: distance = maximum, normalized distance 1. Maximum 0 (too few
shared species for any cluster or split): normalized distance NA.
"""

from __future__ import annotations

import csv
import hashlib
import logging
import os
from typing import Any, Dict, List, Optional, Set

import numpy as np
from ete3 import Tree
from phylotracer import read_tree

from phylotracer.input_checks import describe_exception, read_gene_to_species, record_skipped_tree
from phylotracer.parallel import map_ordered

logger = logging.getLogger(__name__)


def load_gene2sp_map(filepath: str) -> Dict[str, str]:
    """Load gene-to-species mapping from a two-column text file (the parser of the input checks)."""
    return read_gene_to_species(filepath, warn_repeats=False)


def infer_species_from_name(gene_name: str, separator: str = "_", position: str = "last") -> str:
    """Infer species from gene name using the selected separator rule."""
    if position == "last":
        parts = gene_name.rsplit(separator, 1)
        return parts[0] if len(parts) > 1 else gene_name
    parts = gene_name.split(separator, 1)
    return parts[0] if len(parts) > 1 else gene_name  # position=first should return prefix, not suffix


def build_species_map(
    tree: Tree,
    gene2sp_map: Optional[Dict[str, str]] = None,
    separator: str = "_",
    position: str = "last",
) -> Dict[str, str]:
    """Build {gene_leaf: species} mapping for a gene tree.

    With a gene-to-species map every leaf must be in it: a species is never
    guessed from the gene name of a leaf that the map does not list (ValueError).
    Only without a map (``gene2sp_map`` empty or None) is the species taken from
    the gene name with ``separator`` and ``position``.
    """
    mapping = {}
    for leaf in tree.get_leaves():
        name = leaf.name
        if gene2sp_map:
            if name not in gene2sp_map:
                raise ValueError(f"gene '{name}' is not in the gene-to-species map")
            mapping[name] = gene2sp_map[name]
        else:
            mapping[name] = infer_species_from_name(name, separator, position)
    return mapping


def _precompute_gene_tree_features(
    gene_tree: Tree,
    gene2sp_map: Optional[Dict[str, str]] = None,
    separator: str = "_",
    position: str = "last",
) -> Dict[str, Any]:
    """Precompute reusable species-level structures for one gene tree.

    Returns a lightweight dict suitable for large-scale pairwise reuse.
    """
    sp_map = build_species_map(gene_tree, gene2sp_map, separator, position)
    species_set: Set[str] = set(sp_map.values())
    n_species = len(species_set)

    species_clades: Set[frozenset] = set()
    # Postorder dynamic aggregation avoids repeated node.get_leaves() calls.
    for node in gene_tree.traverse("postorder"):
        if node.is_leaf():
            node.add_feature("_sp_set_cache", {sp_map.get(node.name)})
            continue

        sp_union: Set[str] = set()
        for child in node.children:
            sp_union.update(getattr(child, "_sp_set_cache", set()))
        node.add_feature("_sp_set_cache", sp_union)

        if not node.is_root():
            clade = frozenset(sp for sp in sp_union if sp is not None)
            # clusters of one species (copies of a single species) carry no
            # species-level topology and are not counted as conflict
            if 1 < len(clade) < n_species:
                species_clades.add(clade)

    return {
        "leaf_count": len(gene_tree.get_leaves()),
        "species_set": species_set,
        "species_count": n_species,
        "species_clades": species_clades,
    }


def _restrict_bipartitions_to_shared(
    species_clades: Set[frozenset],
    shared_species: Set[str],
) -> Set[frozenset]:
    """Restrict precomputed species clades to the current shared-species universe."""
    restricted: Set[frozenset] = set()
    n_shared = len(shared_species)
    for clade in species_clades:
        sub = clade & shared_species
        if 1 < len(sub) < n_shared:
            restricted.add(frozenset(sub))
    return restricted


def _empty_mode1_result(
    gt1_leaf_count: Optional[int] = None,
    gt2_leaf_count: Optional[int] = None,
    gt1_species_count: Optional[int] = None,
    gt2_species_count: Optional[int] = None,
    shared_species_count: Optional[int] = None,
) -> Dict[str, object]:
    """Build a mode=1-compatible empty result row."""
    return {
        "gene_tree_1_leaf_count": gt1_leaf_count,
        "gene_tree_2_leaf_count": gt2_leaf_count,
        "gene_tree_1_species_count": gt1_species_count,
        "gene_tree_2_species_count": gt2_species_count,
        "shared_species_count": shared_species_count,
        "species_cluster_distance": None,
        "maximum_possible_species_cluster_distance": None,
        "normalized_species_cluster_distance": None,
        "shared_species_cluster_count": None,
        "gene_tree_1_only_species_cluster_count": None,
        "gene_tree_2_only_species_cluster_count": None,
    }


def get_bipartitions_species_level(gene_tree: Tree, sp_map: Dict[str, str], shared_species: set) -> set:
    """Extract species-level bipartitions from a multi-copy gene tree."""
    bipartitions = set()
    all_sp = frozenset(shared_species)
    for node in gene_tree.traverse("postorder"):
        if node.is_leaf() or node.is_root():
            continue
        clade_species = frozenset(
            sp_map[l.name]
            for l in node.get_leaves()
            if sp_map.get(l.name) in shared_species
        )
        # a cluster of copies of one species is not species-level conflict
        if 1 < len(clade_species) < len(all_sp):
            bipartitions.add(clade_species)
    return bipartitions


def get_bipartitions_species_tree(sp_tree: Tree, shared_species: set) -> set:
    """Extract bipartitions from a species tree."""
    bipartitions = set()
    all_sp = frozenset(shared_species)
    for node in sp_tree.traverse("postorder"):
        if node.is_leaf() or node.is_root():
            continue
        clade_species = frozenset(
            l.name for l in node.get_leaves() if l.name in shared_species
        )
        if 1 < len(clade_species) < len(all_sp):
            bipartitions.add(clade_species)
    return bipartitions


def compute_species_cluster_distance(
    gene_tree: Tree,
    sp_tree: Tree,
    gene2sp_map: Optional[Dict[str, str]] = None,
    separator: str = "_",
    position: str = "last",
) -> Dict[str, object]:
    """Species-cluster distance between one gene tree and the species tree."""
    sp_map = build_species_map(gene_tree, gene2sp_map, separator, position)

    gene_species = set(sp_map.values())
    sp_tree_species = set(sp_tree.get_leaf_names())
    shared_species = gene_species & sp_tree_species

    n_leaves = len(gene_tree.get_leaves())
    n_species = len(gene_species)
    n_shared = len(shared_species)

    if n_shared < 2:
        return {
            "n_leaves": n_leaves,
            "n_species": n_species,
            "n_shared_species": n_shared,
            "distance": None,
            "max_distance": None,
            "normalized_distance": None,
            "shared_bipartitions": None,
            "only_in_gene": None,
            "only_in_sp": None,
            "error": f"Only {n_shared} shared species (need >=2)",
        }

    pruned_sp = sp_tree.copy("newick")
    keep = sorted(shared_species & set(pruned_sp.get_leaf_names()))
    if len(keep) < 2:
        return {
            "n_leaves": n_leaves,
            "n_species": n_species,
            "n_shared_species": n_shared,
            "distance": None,
            "max_distance": None,
            "normalized_distance": None,
            "shared_bipartitions": None,
            "only_in_gene": None,
            "only_in_sp": None,
            "error": "Too few shared species after pruning",
        }
    if len(keep) != len(pruned_sp.get_leaf_names()):
        pruned_sp.prune(keep, preserve_branch_length=True)

    gene_bip = get_bipartitions_species_level(gene_tree, sp_map, shared_species)
    sp_bip = get_bipartitions_species_tree(pruned_sp, shared_species)

    shared = gene_bip & sp_bip
    only_gene = gene_bip - sp_bip
    only_sp = sp_bip - gene_bip

    distance = len(only_gene) + len(only_sp)
    max_rf = len(gene_bip) + len(sp_bip)
    normalized = distance / max_rf if max_rf > 0 else 0.0

    return {
        "n_leaves": n_leaves,
        "n_species": n_species,
        "n_shared_species": n_shared,
        "distance": distance,
        "max_distance": max_rf,
        "normalized_distance": round(normalized, 6),
        "shared_bipartitions": len(shared),
        "only_in_gene": len(only_gene),
        "only_in_sp": len(only_sp),
        "error": "",
    }


def compute_species_cluster_distance_between_gene_trees(
    gene_tree_1: Optional[Tree],
    gene_tree_2: Optional[Tree],
    gene2sp_map_1: Optional[Dict[str, str]] = None,
    gene2sp_map_2: Optional[Dict[str, str]] = None,
    separator: str = "_",
    position: str = "last",
    precomputed_1: Optional[Dict[str, Any]] = None,
    precomputed_2: Optional[Dict[str, Any]] = None,
) -> Dict[str, object]:
    """Species-cluster distance between two gene trees.

    If precomputed_* dicts are provided, no tree parsing/traversal is repeated.
    """
    if precomputed_1 is None:
        if gene_tree_1 is None:
            raise ValueError("gene_tree_1 is required when precomputed_1 is not provided")
        precomputed_1 = _precompute_gene_tree_features(gene_tree_1, gene2sp_map_1, separator, position)

    if precomputed_2 is None:
        if gene_tree_2 is None:
            raise ValueError("gene_tree_2 is required when precomputed_2 is not provided")
        precomputed_2 = _precompute_gene_tree_features(gene_tree_2, gene2sp_map_2, separator, position)

    species_1 = precomputed_1["species_set"]
    species_2 = precomputed_2["species_set"]
    shared_species = species_1 & species_2

    if len(shared_species) < 2:
        return _empty_mode1_result(
            gt1_leaf_count=precomputed_1["leaf_count"],
            gt2_leaf_count=precomputed_2["leaf_count"],
            gt1_species_count=precomputed_1["species_count"],
            gt2_species_count=precomputed_2["species_count"],
            shared_species_count=len(shared_species),
        )

    bip_1 = _restrict_bipartitions_to_shared(precomputed_1["species_clades"], shared_species)
    bip_2 = _restrict_bipartitions_to_shared(precomputed_2["species_clades"], shared_species)

    shared = bip_1 & bip_2
    only_1 = bip_1 - bip_2
    only_2 = bip_2 - bip_1
    distance = len(only_1) + len(only_2)
    max_rf = len(bip_1) + len(bip_2)
    normalized = distance / max_rf if max_rf > 0 else 0.0

    return {
        "gene_tree_1_leaf_count": precomputed_1["leaf_count"],
        "gene_tree_2_leaf_count": precomputed_2["leaf_count"],
        "gene_tree_1_species_count": precomputed_1["species_count"],
        "gene_tree_2_species_count": precomputed_2["species_count"],
        "shared_species_count": len(shared_species),
        "species_cluster_distance": distance,
        "maximum_possible_species_cluster_distance": max_rf,
        "normalized_species_cluster_distance": round(normalized, 6),
        "shared_species_cluster_count": len(shared),
        "gene_tree_1_only_species_cluster_count": len(only_1),
        "gene_tree_2_only_species_cluster_count": len(only_2),
    }


# ---------------------------------------------------------------------------
# mulrf: RF / MulRF / edge-side multiset distance on gene copies
# ---------------------------------------------------------------------------
#
# Every tree is stored once as arrays (leaves in depth-first order; every
# internal node covers a contiguous interval of leaves). For one comparison the
# trees are restricted to the shared species (P1) and a species with one copy
# in one tree and k > 1 copies in the other becomes a star of k copies in the
# first tree (P2, the MulRF extension). A cluster (rooted) or an edge side
# (unrooted) is represented by its species-count vector, hashed additively:
# hash(C) = sum over the genes in C of a 64-bit key of the gene's species
# (mod 2^64), so prefix sums over the leaf order give the hash of every node
# and the complement side is hash(all) - hash(C). Sides / clusters of the two
# trees are compared as multisets.
#   unrooted: d = |Sigma1| + |Sigma2| - |Side1 cap Side2|   (Sigma = nontrivial splits)
#   rooted:   d = |Clu1| + |Clu2| - 2 |Clu1 cap Clu2|        (Clu = non-root clusters)
# This is RF for two single-copy trees, MulRF (Chaudhary et al. 2013) for a
# multi-copy tree against a single-copy tree, and the edge-side multiset
# distance d_side, a lower bound of the (NP-hard) MUL-tree RF, for two
# multi-copy trees. Design and checks: 5_revision/19_mulrf_design/DESIGN.md.

PAIR_SINGLE = "single/single"
DEFINITIONS = {  # (pair type, rooted) -> distance_definition
    ("single/single", False): "RF",
    ("single/single", True): "RF",
    ("MUL/single", False): "MulRF",
    ("MUL/single", True): "MulRF",
    ("single/MUL", False): "MulRF",
    ("single/MUL", True): "MulRF",
    ("MUL/MUL", False): "edge_side_multiset",
    ("MUL/MUL", True): "cluster_multiset",
}


def _species_key(name: str) -> int:
    digest = hashlib.blake2b(name.encode("utf-8"), digest_size=8, person=b"PT-TreeCompar").digest()
    return int.from_bytes(digest, "little")


def species_keys(species_names: List[str]) -> np.ndarray:
    """64-bit key of every species (independent of the species order and of the process)."""
    return np.array([_species_key(name) for name in species_names], dtype=np.uint64)


def tree_arrays(tree: Tree, sp_map: Dict[str, str], species_index: Dict[str, int]) -> Dict[str, Any]:
    """Array form of ``tree`` used by the mulrf metric.

    ``leaf_sp`` species index of every leaf (depth-first order), ``leaf_parent`` index of its parent node,
    ``lo``/``hi`` leaf interval of every internal node, ``parent`` index of the parent node (-1 at the root),
    ``counts`` number of genes of every species (indexed like ``species_index``).
    """
    leaf_sp: List[int] = []
    leaf_parent: List[int] = []
    lo: List[int] = []
    parent: List[int] = []
    stack = [(tree, -1)]
    while stack:
        node, par = stack.pop()
        if node.is_leaf():
            leaf_sp.append(species_index[sp_map[node.name]])
            leaf_parent.append(par)
            continue
        idx = len(parent)
        parent.append(par)
        lo.append(len(leaf_sp))
        for child in reversed(node.children):
            stack.append((child, idx))
    n_int = len(parent)
    hi = list(lo)
    for pos, par in enumerate(leaf_parent):
        if par >= 0 and pos + 1 > hi[par]:
            hi[par] = pos + 1
    for idx in range(n_int - 1, 0, -1):          # children were created after their parents
        par = parent[idx]
        if hi[idx] > hi[par]:
            hi[par] = hi[idx]
    leaf_sp_arr = np.array(leaf_sp, dtype=np.int64)
    return {
        "leaf_sp": leaf_sp_arr,
        "leaf_parent": np.array(leaf_parent, dtype=np.int64),
        "lo": np.array(lo, dtype=np.int64),
        "hi": np.array(hi, dtype=np.int64),
        "parent": np.array(parent, dtype=np.int64),
        "counts": np.bincount(leaf_sp_arr, minlength=len(species_index)).astype(np.int64),
        "leaf_count": len(leaf_sp),
    }


def _restrict(t: Dict[str, Any], shared: np.ndarray, weight: np.ndarray, keys: np.ndarray) -> Dict[str, Any]:
    """Restriction of tree ``t`` to the ``shared`` species, a leaf of species x counting ``weight[x]`` copies."""
    sp = t["leaf_sp"]
    m = sp.shape[0]
    lmask = shared[sp]
    w = np.where(lmask, weight[sp], 0)
    lkey = keys[sp] * w.astype(np.uint64)                    # wraps mod 2^64
    cnt_c = np.zeros(m + 1, dtype=np.int64)
    np.cumsum(lmask, out=cnt_c[1:])
    w_c = np.zeros(m + 1, dtype=np.int64)
    np.cumsum(w, out=w_c[1:])
    h_c = np.zeros(m + 1, dtype=np.uint64)
    np.cumsum(lkey, out=h_c[1:])
    lo, hi, parent = t["lo"], t["hi"], t["parent"]
    n_int = parent.shape[0]
    icnt = cnt_c[hi] - cnt_c[lo]
    nonempty_child = (parent >= 0) & (icnt > 0)
    n_children = (np.bincount(t["leaf_parent"][lmask], minlength=n_int)[:n_int]
                  + np.bincount(parent[nonempty_child], minlength=n_int)[:n_int]) if n_int else np.zeros(0, np.int64)
    kept = n_children >= 2                                   # nodes of the restricted tree (degree-2 nodes suppressed)
    total = int(cnt_c[-1])
    root = kept & (icnt == total)
    return {
        "lmask": lmask, "w": w, "lkey": lkey, "cnt_c": cnt_c,
        "icnt": icnt, "iw": w_c[hi] - w_c[lo], "ih": h_c[hi] - h_c[lo],
        "n_children": n_children, "kept": kept, "root": root,
        "total": total, "W": int(w_c[-1]), "H": h_c[-1],
    }


def _clusters_or_sides(t: Dict[str, Any], r: Dict[str, Any], rooted: bool):
    """Hashes of the non-root clusters (rooted) or of both sides of every nontrivial split (unrooted).

    Returns (hashes, number of clusters or splits). Extended leaves (weight k >= 2) are the stars of the
    MulRF extension.
    """
    empty = np.zeros(0, dtype=np.uint64)
    if r["total"] < 2:
        return empty, 0
    kept, root = r["kept"], r["root"]
    ext = r["lmask"] & (r["w"] >= 2)
    ext_w, ext_h = r["w"][ext], r["lkey"][ext]
    if rooted:
        clusters = np.concatenate([r["ih"][kept & ~root], ext_h])
        return clusters, int(clusters.shape[0])
    W = r["W"]
    iw = r["iw"]
    sel = kept & ~root & (iw >= 2) & (W - iw >= 2)
    esel = (ext_w >= 2) & (W - ext_w >= 2)
    cand = np.concatenate([r["ih"][sel], ext_h[esel]])
    root_idx = np.flatnonzero(root)
    if root_idx.size and r["n_children"][root_idx[0]] == 2:
        # the two edges at a root of degree two are one edge of the unrooted tree
        rt = root_idx[0]
        inner = np.flatnonzero((t["parent"] == rt) & (r["icnt"] > 0))
        if inner.size:
            cw, chash = int(iw[inner[0]]), r["ih"][inner[0]]
        else:
            leaf = np.flatnonzero((t["leaf_parent"] == rt) & r["lmask"])[0]
            cw, chash = int(r["w"][leaf]), r["lkey"][leaf]
        if cw >= 2 and W - cw >= 2:
            cand = np.delete(cand, np.flatnonzero(cand == chash)[0])
    return np.concatenate([cand, r["H"] - cand]), int(cand.shape[0])


def _multiset_common(a: np.ndarray, b: np.ndarray) -> int:
    if a.shape[0] == 0 or b.shape[0] == 0:
        return 0
    ua, ca = np.unique(a, return_counts=True)
    ub, cb = np.unique(b, return_counts=True)
    _, ia, ib = np.intersect1d(ua, ub, assume_unique=True, return_indices=True)
    return int(np.minimum(ca[ia], cb[ib]).sum())


def _pair_type(multi_1: int, multi_2: int) -> str:
    return f"{'MUL' if multi_1 else 'single'}/{'MUL' if multi_2 else 'single'}"


def side_distance(t1: Dict[str, Any], t2: Dict[str, Any], keys: np.ndarray, rooted: bool = False) -> Dict[str, object]:
    """mulrf distance of two trees in array form (``tree_arrays``); see the section comment.

    Returns the counts used in the output (shared species, pair type, distance, maximum, split counts,
    shared splits / sides). With no shared species only ``shared_species_count`` (0) is set.
    """
    c1, c2 = t1["counts"], t2["counts"]
    shared = (c1 > 0) & (c2 > 0)
    n_shared = int(shared.sum())
    out: Dict[str, object] = {"shared_species_count": n_shared}
    if n_shared == 0:
        return out
    multi_1 = int((shared & (c1 > 1)).sum())
    multi_2 = int((shared & (c2 > 1)).sum())
    w1 = np.where(shared & (c1 == 1) & (c2 > 1), c2, 1)
    w2 = np.where(shared & (c2 == 1) & (c1 > 1), c1, 1)
    a, n1 = _clusters_or_sides(t1, _restrict(t1, shared, w1, keys), rooted)
    b, n2 = _clusters_or_sides(t2, _restrict(t2, shared, w2, keys), rooted)
    common = _multiset_common(a, b)
    pair_type = _pair_type(multi_1, multi_2)
    if rooted:
        distance = n1 + n2 - 2 * common
        shared_splits, shared_sides = common, None
    else:
        distance = n1 + n2 - common
        shared_sides = common
        shared_splits = None if pair_type == "MUL/MUL" else common // 2
    out.update({
        "multicopy_species_1": multi_1, "multicopy_species_2": multi_2,
        "pair_type": pair_type, "distance_definition": DEFINITIONS[(pair_type, bool(rooted))],
        "distance": distance, "maximum_distance": n1 + n2, "split_count_1": n1, "split_count_2": n2,
        "shared_split_count": shared_splits, "shared_side_count": shared_sides,
    })
    return out


def _range_reduce(func, values: np.ndarray, start: np.ndarray, stop: np.ndarray, fill) -> np.ndarray:
    """func.reduce of values[start:stop] for every pair (start < stop)."""
    if start.shape[0] == 0:
        return np.zeros(0, dtype=values.dtype)
    padded = np.append(values, fill)
    idx = np.empty(2 * start.shape[0], dtype=np.int64)
    idx[0::2] = start
    idx[1::2] = stop
    return func.reduceat(padded, idx)[0::2]


def species_level_rf(g: Dict[str, Any], s: Dict[str, Any], keys: np.ndarray, rooted: bool = False) -> int:
    """RF(S|X, G^X) of FastMulRFS Lemma 13 (Molloy & Warnow 2020).

    G^X: the gene tree with every edge that has a species on both sides contracted, one leaf per species;
    its splits (clusters) are the species sets of the species-pure splits (complete clusters) of G with at
    least two species on each side (at least two and fewer than all species). S|X: the species tree on the
    shared species X.
    """
    shared = (g["counts"] > 0) & (s["counts"] > 0)
    n_x = int(shared.sum())
    ones = np.ones(shared.shape[0], dtype=np.int64)
    rg = _restrict(g, shared, ones, keys)
    rs = _restrict(s, shared, ones, keys)
    if n_x < 2:
        return 0
    # gene tree: complete (species-pure) clusters via first/last occurrence of each species
    pos = np.flatnonzero(rg["lmask"])
    seq = g["leaf_sp"][pos]
    m = seq.shape[0]
    first = np.full(shared.shape[0], m, dtype=np.int64)
    last = np.full(shared.shape[0], -1, dtype=np.int64)
    np.minimum.at(first, seq, np.arange(m))
    np.maximum.at(last, seq, np.arange(m))
    f_of, l_of = first[seq], last[seq]
    is_first = f_of == np.arange(m)
    nsp_c = np.zeros(m + 1, dtype=np.int64)
    np.cumsum(is_first, out=nsp_c[1:])
    hs_c = np.zeros(m + 1, dtype=np.uint64)
    np.cumsum(np.where(is_first, keys[seq], np.uint64(0)), out=hs_c[1:])
    a = rg["cnt_c"][g["lo"]]
    b = rg["cnt_c"][g["hi"]]
    cand = np.flatnonzero(rg["kept"] & ~rg["root"])
    ca, cb = a[cand], b[cand]
    full = ((_range_reduce(np.minimum, f_of, ca, cb, m) >= ca)
            & (_range_reduce(np.maximum, l_of, ca, cb, -1) < cb))
    nsp = nsp_c[cb] - nsp_c[ca]
    hs = hs_c[cb] - hs_c[ca]
    hs_all = hs_c[-1]
    if rooted:
        gx = set(hs[full & (nsp >= 2) & (nsp < n_x)].tolist())
        sx = set(rs["ih"][rs["kept"] & ~rs["root"]].tolist())
    else:
        keep = full & (nsp >= 2) & (n_x - nsp >= 2)
        gx = set(np.minimum(hs[keep], hs_all - hs[keep]).tolist())
        sel = rs["kept"] & ~rs["root"] & (rs["icnt"] >= 2) & (n_x - rs["icnt"] >= 2)
        sx = set(np.minimum(rs["ih"][sel], hs_all - rs["ih"][sel]).tolist())
    return len(gx ^ sx)


def mulrf_to_species_tree(g: Dict[str, Any], s: Dict[str, Any], keys: np.ndarray,
                          rooted: bool = False) -> Dict[str, object]:
    """MulRF (RF for a single-copy gene tree) of gene tree ``g`` against species tree ``s`` (array forms).

    Genes of species that are not in the species tree are pruned (``pruned_gene_count``). Adds the
    decomposition MulRF = species_level_rf + copy_structure_term (FastMulRFS Lemma 13; the second term
    depends on the gene tree only).
    """
    res = side_distance(g, s, keys, rooted)
    res["pruned_gene_count"] = int(g["counts"][s["counts"] == 0].sum())
    if res["shared_species_count"]:
        level = species_level_rf(g, s, keys, rooted)
        res["species_level_rf"] = level
        res["copy_structure_term"] = res["distance"] - level
    return res


# ---------------------------------------------------------------------------
# Command: rows, NA rule, output files, worker processes
# ---------------------------------------------------------------------------

STAGE = "Tree_Comparator"
METRICS = ("species_rf", "mulrf")
MODE_FILES = {"1": "tree_comparator_mode1.tsv", "2": "tree_comparator_mode2.tsv"}

# one core schema for every metric; metric-specific columns follow
CORE_COLUMNS = {
    "1": [
        "tre_id_1",
        "tre_id_2",
        "metric",
        "rooted",
        "gene_tree_1_leaf_count",
        "gene_tree_2_leaf_count",
        "gene_tree_1_species_count",
        "gene_tree_2_species_count",
        "shared_species_count",
        "distance",
        "maximum_distance",
        "normalized_distance",
    ],
    "2": [
        "tre_id",
        "metric",
        "rooted",
        "gene_tree_leaf_count",
        "gene_tree_species_count",
        "shared_species_count",
        "distance",
        "maximum_distance",
        "normalized_distance",
    ],
}
METRIC_COLUMNS = {
    ("species_rf", "1"): [
        "shared_species_cluster_count",
        "gene_tree_1_only_species_cluster_count",
        "gene_tree_2_only_species_cluster_count",
    ],
    ("species_rf", "2"): [
        "shared_species_cluster_count",
        "gene_tree_only_species_cluster_count",
    ],
    ("mulrf", "1"): [
        "pair_type",
        "distance_definition",
        "gene_tree_1_multicopy_species_count",
        "gene_tree_2_multicopy_species_count",
        "gene_tree_1_split_count",
        "gene_tree_2_split_count",
        "shared_split_count",
        "shared_side_count",
    ],
    ("mulrf", "2"): [
        "pruned_gene_count",
        "multicopy_species_count",
        "pair_type",
        "distance_definition",
        "gene_tree_split_count",
        "extended_species_tree_split_count",
        "shared_split_count",
        "species_level_rf",
        "copy_structure_term",
    ],
}


def output_columns(mode: str, metric: str) -> List[str]:
    """Header of the output table of ``mode`` and ``metric``."""
    return CORE_COLUMNS[mode] + METRIC_COLUMNS[(metric, mode)]


def _normalized(distance, maximum):
    """distance / maximum (6 decimals); NA when either is NA or the maximum is 0."""
    if distance is None or maximum is None or maximum == 0:
        return None
    return round(distance / maximum, 6)


def _cell(value) -> str:
    if value is None:
        return "NA"
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, float):
        return str(value)
    return str(int(value)) if not isinstance(value, str) else value


def _is_rooted(metric: str, rooted: bool) -> bool:
    # species_rf compares rooted species clusters whatever --rooted says
    return True if metric == "species_rf" else bool(rooted)


# --------------------------------------------------------------- species_rf rows

def _species_rf_mode1_values(pre1: Dict[str, Any], pre2: Dict[str, Any]) -> Dict[str, object]:
    shared = pre1["species_set"] & pre2["species_set"]
    values: Dict[str, object] = {"shared_species_count": len(shared)}
    if not shared:
        return values
    if len(shared) == 1:
        # one shared species: no cluster can exist (distance 0, maximum 0)
        values.update({"distance": 0, "maximum_distance": 0, "shared_species_cluster_count": 0,
                       "gene_tree_1_only_species_cluster_count": 0, "gene_tree_2_only_species_cluster_count": 0})
        return values
    res = compute_species_cluster_distance_between_gene_trees(None, None, precomputed_1=pre1, precomputed_2=pre2)
    values.update({
        "distance": res["species_cluster_distance"],
        "maximum_distance": res["maximum_possible_species_cluster_distance"],
        "shared_species_cluster_count": res["shared_species_cluster_count"],
        "gene_tree_1_only_species_cluster_count": res["gene_tree_1_only_species_cluster_count"],
        "gene_tree_2_only_species_cluster_count": res["gene_tree_2_only_species_cluster_count"],
    })
    return values


def _species_rf_mode2_values(gene_tree: Tree, sp_tree: Tree, ctx: Dict[str, Any]) -> Dict[str, object]:
    res = compute_species_cluster_distance(gene_tree, sp_tree, ctx["gene2sp"], ctx["separator"], ctx["position"])
    n_shared = res["n_shared_species"]
    values: Dict[str, object] = {
        "gene_tree_leaf_count": res["n_leaves"],
        "gene_tree_species_count": res["n_species"],
        "shared_species_count": n_shared,
    }
    if n_shared == 1:
        values.update({"distance": 0, "maximum_distance": 0, "shared_species_cluster_count": 0,
                       "gene_tree_only_species_cluster_count": 0})
    elif n_shared >= 2:
        values.update({
            "distance": res["distance"],
            "maximum_distance": res["max_distance"],
            "shared_species_cluster_count": res["shared_bipartitions"],
            "gene_tree_only_species_cluster_count": res["only_in_gene"],
        })
    return values


# --------------------------------------------------------------- mulrf rows

def _precompute_mulrf_tree(gene_tree: Tree, ctx: Dict[str, Any]) -> Dict[str, Any]:
    sp_map = build_species_map(gene_tree, ctx["gene2sp"], ctx["separator"], ctx["position"])
    arrays = tree_arrays(gene_tree, sp_map, ctx["species_index"])
    arrays["species_count"] = int((arrays["counts"] > 0).sum())
    return arrays


def _mulrf_mode1_values(t1: Dict[str, Any], t2: Dict[str, Any], keys: np.ndarray, rooted: bool) -> Dict[str, object]:
    res = side_distance(t1, t2, keys, rooted)
    values: Dict[str, object] = {"shared_species_count": res["shared_species_count"]}
    if res["shared_species_count"]:
        values.update({
            "pair_type": res["pair_type"],
            "distance_definition": res["distance_definition"],
            "gene_tree_1_multicopy_species_count": res["multicopy_species_1"],
            "gene_tree_2_multicopy_species_count": res["multicopy_species_2"],
            "distance": res["distance"],
            "maximum_distance": res["maximum_distance"],
            "gene_tree_1_split_count": res["split_count_1"],
            "gene_tree_2_split_count": res["split_count_2"],
            "shared_split_count": res["shared_split_count"],
            "shared_side_count": res["shared_side_count"],
        })
    return values


def compute_mulrf_to_species_tree(gene_tree: Tree, ctx: Dict[str, Any]) -> Dict[str, object]:
    """Mode 2 row values of the mulrf metric for one gene tree."""
    g = _precompute_mulrf_tree(gene_tree, ctx)
    res = mulrf_to_species_tree(g, ctx["sp_arrays"], ctx["keys"], ctx["rooted"])
    values: Dict[str, object] = {
        "gene_tree_leaf_count": g["leaf_count"],
        "gene_tree_species_count": g["species_count"],
        "shared_species_count": res["shared_species_count"],
        "pruned_gene_count": res["pruned_gene_count"],
    }
    if res["shared_species_count"]:
        values.update({
            "multicopy_species_count": res["multicopy_species_1"],
            "pair_type": res["pair_type"],
            "distance_definition": res["distance_definition"],
            "distance": res["distance"],
            "maximum_distance": res["maximum_distance"],
            "gene_tree_split_count": res["split_count_1"],
            "extended_species_tree_split_count": res["split_count_2"],
            "shared_split_count": res["shared_split_count"],
            "species_level_rf": res["species_level_rf"],
            "copy_structure_term": res["copy_structure_term"],
        })
    return values


# --------------------------------------------------------------- per-process work

_WORKER: Dict[str, Any] = {}


def _init_worker(ctx: Dict[str, Any]) -> None:
    """Store what every task needs (once per worker process)."""
    _WORKER.clear()
    _WORKER.update(ctx)
    if ctx.get("species_tree_path"):
        _WORKER["sp_tree"] = read_tree(ctx["species_tree_path"])
    if ctx["metric"] == "mulrf":
        _WORKER["species_index"] = {name: i for i, name in enumerate(ctx["species"])}
        _WORKER["keys"] = species_keys(ctx["species"])
        if ctx.get("species_tree_path"):
            sp_tree = _WORKER["sp_tree"]
            _WORKER["sp_arrays"] = tree_arrays(
                sp_tree, {name: name for name in sp_tree.get_leaf_names()}, _WORKER["species_index"])


def _precompute_task(item):
    tre_id, tree_path = item
    ctx = _WORKER
    try:
        tree = read_tree(tree_path)
        if ctx["metric"] == "mulrf":
            features = _precompute_mulrf_tree(tree, ctx)
        else:
            features = _precompute_gene_tree_features(tree, ctx["gene2sp"], ctx["separator"], ctx["position"])
        return tre_id, tree_path, features, None
    except Exception as exc:
        return tre_id, tree_path, None, describe_exception(exc)


def _finish_row(values: Dict[str, object], ctx: Dict[str, Any]) -> List[str]:
    values["metric"] = ctx["metric"]
    values["rooted"] = _is_rooted(ctx["metric"], ctx["rooted"])
    if values.get("shared_species_count") == 0:
        # no shared species: nothing to compare (NA), whatever the metric
        for column in ("distance", "maximum_distance"):
            values[column] = None
    values["normalized_distance"] = _normalized(values.get("distance"), values.get("maximum_distance"))
    return [_cell(values.get(column)) for column in ctx["columns"]]


def _mode1_rows_task(i: int):
    """Rows of all pairs (i, j > i), in order, and the failed pairs."""
    ctx = _WORKER
    ids, features = ctx["ids"], ctx["features"]
    pre1 = features[i]
    rows, failures = [], []
    for j in range(i + 1, len(ids)):
        pre2 = features[j]
        values: Dict[str, object] = {
            "tre_id_1": ids[i],
            "tre_id_2": ids[j],
            "gene_tree_1_leaf_count": (pre1 or {}).get("leaf_count"),
            "gene_tree_2_leaf_count": (pre2 or {}).get("leaf_count"),
            "gene_tree_1_species_count": (pre1 or {}).get("species_count"),
            "gene_tree_2_species_count": (pre2 or {}).get("species_count"),
        }
        if pre1 is not None and pre2 is not None:
            try:
                if ctx["metric"] == "mulrf":
                    values.update(_mulrf_mode1_values(pre1, pre2, ctx["keys"], ctx["rooted"]))
                else:
                    values.update(_species_rf_mode1_values(pre1, pre2))
            except Exception as exc:
                failures.append((ids[i], ids[j], describe_exception(exc)))
                values["shared_species_count"] = None
        rows.append(_finish_row(values, ctx))
    return rows, failures


def _mode2_task(item):
    tre_id, tree_path = item
    ctx = _WORKER
    try:
        tree = read_tree(tree_path)
        if ctx["metric"] == "mulrf":
            values = compute_mulrf_to_species_tree(tree, ctx)
        else:
            values = _species_rf_mode2_values(tree, ctx["sp_tree"], ctx)
        error = None
    except Exception as exc:
        values, error = {}, describe_exception(exc)
    values["tre_id"] = tre_id
    return tre_id, tree_path, _finish_row(values, ctx), error


def _distance_summary(rows: List[List[str]], columns: List[str]):
    k = columns.index("distance")
    values = [float(r[k]) for r in rows if r[k] != "NA"]
    return len(values), (sum(values) / len(values) if values else 0.0)


def tree_comparator_main(
    tre_dic: Dict[str, str],
    species_tree_path: Optional[str] = None,
    gene2sp_map_path: Optional[str] = None,
    mode: str = "1",
    metric: str = "species_rf",
    rooted: bool = False,
    threads: int = 1,
    output_dir: str = ".",
    separator: str = "_",
    position: str = "last",
) -> str:
    """Write ``tree_comparator_mode<mode>.tsv`` into ``output_dir`` and return its path.

    mode "1": every pair of gene trees of the list (i < j, list order).
    mode "2": every gene tree against the species tree (rows sorted by distance, NA last).
    The output is byte-identical for any ``threads``.
    """
    mode = str(mode)
    if mode not in MODE_FILES:
        raise ValueError(f"Unsupported mode: {mode}")
    if metric not in METRICS:
        raise ValueError(f"Unsupported metric: {metric} (choose from {', '.join(METRICS)})")
    if mode == "2" and not species_tree_path:
        raise ValueError("species_tree_path is required when mode=2.")
    columns = output_columns(mode, metric)
    output_file = os.path.join(output_dir, MODE_FILES[mode])
    gene2sp = load_gene2sp_map(gene2sp_map_path) if gene2sp_map_path else None
    species: List[str] = []
    if metric == "mulrf":
        if not gene2sp:
            raise ValueError("--metric mulrf needs a gene-to-species map")
        names = set(gene2sp.values())
        if mode == "2":
            names |= set(read_tree(species_tree_path).get_leaf_names())
        species = sorted(names)
    ctx = {
        "metric": metric,
        "rooted": rooted,
        "columns": columns,
        "gene2sp": gene2sp,
        "species": species,
        "separator": separator,
        "position": position,
        "species_tree_path": species_tree_path if mode == "2" else None,
    }
    items = list(tre_dic.items())
    logger.info("Tree_Comparator mode=%s metric=%s rooted=%s: %d gene trees",
                mode, metric, _is_rooted(metric, rooted), len(items))

    if mode == "1":
        n_trees = len(items)
        total_pairs = n_trees * (n_trees - 1) // 2
        logger.info("Tree_Comparator mode=1: total_expected_pairs=%d", total_pairs)
        features: List[Optional[Dict[str, Any]]] = []
        for tre_id, tree_path, feat, error in map_ordered(_precompute_task, items, threads=threads,
                                                          initializer=_init_worker, initargs=(ctx,)):
            if error is not None:
                # unexpected (input problems are found before the run): the tree's
                # rows hold NA, and the tree is listed in the skipped-tree table
                record_skipped_tree(tre_id, tree_path, STAGE, error)
            features.append(feat)
        ctx_pairs = dict(ctx, ids=[tre_id for tre_id, _ in items], features=features, species_tree_path=None)
        failed_pairs = n_rows = n_valid = 0
        distance_sum = 0.0
        next_report = 100000
        with open(output_file, "w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(columns)
            for rows, failures in map_ordered(_mode1_rows_task, range(n_trees), threads=threads,
                                              initializer=_init_worker, initargs=(ctx_pairs,)):
                writer.writerows(rows)
                for id1, id2, error in failures:
                    failed_pairs += 1
                    logger.warning("Tree_Comparator: pair (%s, %s) failed: %s", id1, id2, error)
                valid, mean = _distance_summary(rows, columns)
                n_valid += valid
                distance_sum += mean * valid
                n_rows += len(rows)
                if n_rows >= next_report:
                    logger.info("Tree_Comparator mode=1 progress: %d/%d pairs", n_rows, total_pairs)
                    next_report += 100000
        if failed_pairs:
            logger.warning("Tree_Comparator mode=1: %d tree pair(s) failed; their rows hold NA "
                           "(see the warnings above)", failed_pairs)
        mean_distance = distance_sum / n_valid if n_valid else 0.0
    else:
        rows = []
        for tre_id, tree_path, row, error in map_ordered(_mode2_task, items, threads=threads,
                                                         initializer=_init_worker, initargs=(ctx,)):
            if error is not None:
                # unexpected (input problems are found before the run): NA row, tree listed
                record_skipped_tree(tre_id, tree_path, STAGE, error)
            rows.append(row)
        k = columns.index("distance")
        rows.sort(key=lambda r: float("inf") if r[k] == "NA" else float(r[k]))
        with open(output_file, "w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(columns)
            writer.writerows(rows)
        n_rows = len(rows)
        n_valid, mean_distance = _distance_summary(rows, columns)
    logger.info("Tree_Comparator summary: rows=%d, rows with a distance=%d, mean_distance=%.4f",
                n_rows, n_valid, mean_distance)
    logger.info("Tree_Comparator results written to %s", output_file)
    return output_file
