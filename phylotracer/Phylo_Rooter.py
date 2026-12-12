
"""
Rooting utilities and RF-guided selection for the PhyloTracer pipeline.

This module generates candidate rooted trees, evaluates them using depth and
duplication statistics, and selects optimal roots with RF-based refinement.
"""

from dataclasses import dataclass
from bisect import bisect_left
import logging
import os
import shutil

logger = logging.getLogger(__name__)

import numpy as np
import pandas as pd
from ete3 import PhyloTree, Tree
from tqdm import tqdm

from phylotracer import (
    SpeciesTreeLookup,
    annotate_gene_tree,
    compute_tip_to_root_branch_length_variance,
    find_dup_node,
    get_species_list,
    get_species_set,
    map_species_set_to_node,
    num_sptree,
    read_phylo_tree,
    rename_input_tre,
    root_tre_with_midpoint_outgroup,
    serialize_tree_by_input_branch_length_style,
    source_has_no_branch_lengths,
    species_sets_by_node,
)
from phylotracer.input_checks import (
    describe_exception,
    PREFLIGHT_STAGE,
    record_skipped_tree,
    remove_partial_outputs,
    skipped_trees,
)
from phylotracer.parallel import map_ordered
from phylotracer.Tree_Comparator import (
    compute_species_cluster_distance,
    get_bipartitions_species_tree,
    infer_species_from_name,
)
from phylotracer.BranchLength_NumericConverter import write_tree_to_newick

# --------------------------
# 1. Helper Functions
# --------------------------


def rename_output_tre(
    tree: object,
    name_mapping: dict,
    tree_id: str,
    output_dir: str,
    source_tree_path: str = None,
) -> None:
    """Rename tree nodes and save to Newick format.

    Args:
        tree (object): Phylogenetic tree object.
        name_mapping (dict): Mapping from old names to new names.
        tree_id (str): Identifier for the tree.
        output_dir (str): Directory to save the Newick file.

    Returns:
        None

    Assumptions:
        Tree nodes have names that can be mapped by ``name_mapping``.
    """
    # Restore names
    for node in tree.traverse():
        if node.name in name_mapping:
            node.name = name_mapping[node.name]
    tree_str = serialize_tree_by_input_branch_length_style(
        tree,
        source_tree_path=source_tree_path,
        fmt=0,
    )
    write_tree_to_newick(tree_str, tree_id, output_dir)
    

def numbered_species_tree(species_tree: object) -> object:
    """Species tree whose internal nodes have unique names, for GD detection.

    ``annotate_gene_tree`` stores the mapped species-tree node by name and
    ``find_dup_node`` looks it up again with ``species_tree & name``. With
    unnamed internal nodes (the usual Newick species tree) every internal map
    is ``""`` and the lookup returns the root, so a duplication that maps
    below the root fails the depth test and is not counted. GD_Detector,
    GD_Loss_Tracker and Hybrid_Tracer therefore name the internal nodes S0,
    S1, ... (``num_sptree``) first; this function does the same on a copy.
    The tree is returned as it is when every node name is already unique and
    non-empty, so names given by the user are never changed (they do not
    appear in any Phylo_Rooter output).
    """
    names = [node.name for node in species_tree.traverse()]
    if all(names) and len(set(names)) == len(names):
        return species_tree
    return num_sptree(species_tree.copy())


def get_species_tree_basal_set(species_tree_obj: object) -> set:
    """Select a basal species set from the species tree.

    Args:
        species_tree_obj (object): Rooted species tree.

    Returns:
        set: Species names in the smaller child clade of the root.

    Assumptions:
        The species tree root has at most two children.
    """
    if len(species_tree_obj.get_children()) < 2:
        return set(species_tree_obj.get_leaf_names())
    children = species_tree_obj.get_children()
    child_0_leaves = set(children[0].get_leaf_names())
    child_1_leaves = set(children[1].get_leaf_names())
    return child_0_leaves if len(child_0_leaves) < len(child_1_leaves) else child_1_leaves


def _walk_outgroup_layers(gene_tree_species_set: set, species_tree_root: object) -> tuple:
    """Walk down the species tree; return ``(layers, depths, end_node)``.

    Every split whose sides both hold species of the gene tree contributes its
    smaller side (the child clade with fewer species-tree leaves; ties keep the
    first child) as one outgroup layer, and the walk continues into the other
    side. ``depths`` gives, for each layer, the 1-based depth of that split in
    the species tree (1 = the root split). At a polytomy with more than two
    spanned children the smallest child is the last layer. ``end_node`` is
    where the walk stopped (a leaf, a polytomy, or ``None`` when no species of
    the gene tree is in the species tree).
    """
    layers, depths = [], []
    node, depth = species_tree_root, 0
    while not node.is_leaf():
        present = [
            child for child in node.get_children()
            if not gene_tree_species_set.isdisjoint(child.get_leaf_names())
        ]
        if not present:
            return layers, depths, None
        if len(present) == 1:
            node, depth = present[0], depth + 1
            continue
        present.sort(key=lambda child: len(child.get_leaf_names()))
        layers.append(set(present[0].get_leaf_names()))
        depths.append(depth + 1)
        if len(present) > 2:
            return layers, depths, node
        node, depth = present[1], depth + 1
    return layers, depths, node


def get_outgroup_layers(gene_tree_species_set: set, species_tree_root: object) -> list:
    """Outgroup layers of a gene tree, outermost first (L1, L2, ...).

    Going down the species tree, each split spanned by the gene tree's species
    gives its smaller side as one layer: L1 is the outgroup at the deepest
    spanned split, L2 the outgroup of the remaining species, and so on. For the
    species tree ``(((A,B),O2),O1)`` and a family with all four species the
    layers are ``[{O1}, {O2}, {A}]``; without O1 they start with ``{O2}``.
    Each layer holds all species of its species-tree clade.
    """
    return _walk_outgroup_layers(gene_tree_species_set, species_tree_root)[0]


def get_dynamic_basal_set(gene_tree_species_set: set, species_tree_root: object) -> set:
    """Outgroup species of a gene tree: the first outgroup layer (``get_outgroup_layers()[0]``).

    The smaller species clade at the deepest species-tree split that the gene
    tree's species span. A gene tree of one species returns that species; a
    gene tree with no species in the species tree returns an empty set.
    """
    layers, _, end_node = _walk_outgroup_layers(gene_tree_species_set, species_tree_root)
    if layers:
        return layers[0]
    if end_node is not None and end_node.is_leaf():
        return {end_node.name}
    return set()


def _leaf_species(name: str) -> str:
    return name.split('_')[0] if '_' in name else name


def resolve_outgroup(gene_tree_species_set: set, species_tree_root: object, manual_outgroup=None) -> dict:
    """Outgroup of one gene tree: species, layer, second layer and source.

    Without ``manual_outgroup`` (or when none of its species is in the gene
    tree, source ``manual_absent``) the dynamic layers are used: ``species`` is
    L1, ``layer`` its 1-based species-tree depth, ``second`` is L2 (``None`` if
    there is none). With manual outgroup species present in the gene tree,
    ``species`` is the manual set, ``layer`` is ``"manual"`` and ``second`` is
    the first dynamic layer of the remaining species.
    """
    if manual_outgroup:
        manual = set(manual_outgroup)
        if not gene_tree_species_set.isdisjoint(manual):
            rest_layers = get_outgroup_layers(gene_tree_species_set - manual, species_tree_root)
            return {"species": manual, "layer": "manual",
                    "second": rest_layers[0] if rest_layers else None, "source": "manual"}
    layers, depths, _ = _walk_outgroup_layers(gene_tree_species_set, species_tree_root)
    species = layers[0] if layers else get_dynamic_basal_set(gene_tree_species_set, species_tree_root)
    return {
        "species": species,
        "layer": depths[0] if depths else "NA",
        "second": layers[1] if len(layers) > 1 else None,
        "source": "manual_absent" if manual_outgroup else "dynamic",
    }


def outgroup_layer_conflict(rooted_tree: object, first_layer: set, second_layer) -> object:
    """1 if the rooted tree contradicts the second outgroup layer, 0 if not, ``"NA"`` without one.

    In every largest clade that holds no gene of the first layer and holds genes
    of the second layer and of other species, the second-layer genes must split
    off at the top (one child only second-layer genes, the other none), or the
    clade must be a duplication whose two children both hold second-layer and
    other genes and are consistent themselves. Anything else (for example a
    second-layer gene nested among ingroup genes, or one copy of a duplication
    that lost its second-layer gene) is reported as a conflict.
    """
    if not second_layer:
        return "NA"
    first, second = set(first_layer), set(second_layer)

    def labels(node):
        return {_leaf_species(name) in second for name in node.get_leaf_names()}

    def consistent(node):
        own = labels(node)
        if len(own) < 2 or node.is_leaf():
            return True
        kids = node.get_children()
        kid_labels = [labels(kid) for kid in kids]
        if len(kids) == 2 and {True} in kid_labels and {False} in kid_labels:
            return True
        if all(lab == {True, False} for lab in kid_labels):
            return all(consistent(kid) for kid in kids)
        return False

    has_second = False
    for node in rooted_tree.traverse("preorder"):
        names = node.get_leaf_names()
        if any(_leaf_species(n) in first for n in names):
            continue
        parent = node.up
        if parent is not None and not any(_leaf_species(n) in first for n in parent.get_leaf_names()):
            continue
        if True in labels(node):
            has_second = True
        if not consistent(node):
            return 1
    return 0 if has_second else "NA"


def get_species_map_and_depth(species_tree: object) -> dict:
    """Compute topological depth for every node in a species tree.

    Args:
        species_tree (object): ETE species tree.

    Returns:
        dict: Mapping from each tree node to its topological depth
        (root = 0, children of root = 1, …).
    """
    depths = {}
    for node in species_tree.traverse("levelorder"):
        if node.is_root():
            depths[node] = 0
        else:
            depths[node] = depths[node.up] + 1
    return depths


def annotate_mapped_depths(gene_tree, species_tree):
    """Annotate every gene-tree node with its mapped species-tree depth.

    Each node receives a ``mapped_depth`` feature equal to the topological
    depth of the corresponding species-tree node (determined via the
    species prefix of its descendant leaves).

    Args:
        gene_tree: ETE gene tree, or ``None``.
        species_tree: ETE species tree, or ``None``.

    Returns:
        The annotated gene tree, ``None`` when *gene_tree* is ``None``,
        or the original *gene_tree* unchanged when *species_tree* is ``None``.
    """
    if gene_tree is None:
        return None
    if species_tree is None:
        return gene_tree

    depth_map = get_species_map_and_depth(species_tree)
    sp_leaves = set(species_tree.get_leaf_names())

    for node in gene_tree.traverse():
        species = get_species_set(node)
        mapped_species = species & sp_leaves
        if not mapped_species:
            node.add_feature("mapped_depth", 0)
            continue
        try:
            if len(mapped_species) == 1:
                sp_node = species_tree & list(mapped_species)[0]
            else:
                sp_node = species_tree.get_common_ancestor(list(mapped_species))
            node.add_feature("mapped_depth", depth_map.get(sp_node, 0))
        except (ValueError, KeyError):
            node.add_feature("mapped_depth", 0)

    return gene_tree


def _unroot_keep_lengths(tree: object) -> object:
    """Return an unrooted copy whose former root edge keeps its full length.

    ete3's ``unroot()`` drops the length of the removed root child. Here the
    two root branches are merged into one edge (length = sum of both), so the
    unrooted tree is the same whichever edge the input happened to be rooted on.
    Trees that are already unrooted, or have fewer than three leaves, are
    returned as copies unchanged.
    """
    tree = tree.copy()
    if len(tree.children) != 2 or len(tree) < 3:
        return tree
    a, b = tree.children
    inner, other = (a, b) if not a.is_leaf() else (b, a)
    other.dist += inner.dist
    # the merged edge keeps a support label that sat on either root child
    if not other.is_leaf():
        other.support = max(other.support, inner.support)
    inner.delete(preserve_branch_length=False)
    return tree


def _canonical_start_tree(tree: object) -> object:
    """Starting tree for candidate generation that depends only on the unrooted input.

    Candidate roots (outgroup monophyly, duplication nodes, TipDev/MinVar ranking)
    are computed on a rooted starting tree. Using the input's own root made the
    result depend on where the input file happened to be rooted; the input is
    therefore unrooted and midpoint-rooted first.
    """
    return root_tre_with_midpoint_outgroup(_unroot_keep_lengths(tree))


def _root_signature(tree: object) -> tuple:
    """Build a stable signature of the current root split for candidate deduplication."""
    if len(tree.children) < 2:
        return tuple()
    parts = []
    for child in tree.children[:2]:
        parts.append(tuple(sorted(child.get_leaf_names())))
    return tuple(sorted(parts))


def _reroot_by_node_set(base_tree: object, node_list: list) -> list:
    """Generate rerooted candidates by setting outgroup to each node in ``node_list``."""
    rerooted = []
    seen = set()
    for node in node_list:
        try:
            leaf_names = node.get_leaf_names()
            tcopy = base_tree.copy()
            if len(leaf_names) == 1:
                target = tcopy & leaf_names[0]
            else:
                target = tcopy.get_common_ancestor(leaf_names)
            if target == tcopy:
                continue
            tcopy.set_outgroup(target)
            sig = _root_signature(tcopy)
            if sig in seen:
                continue
            seen.add(sig)
            rerooted.append(tcopy)
        except Exception as exc:
            logger.debug("Rerooting failed for node (non-fatal): %s", exc)
            continue
    return rerooted


def _root_to_tip_distances(tree: object, clade: bool = False) -> list:
    """Root-to-tip distance of every leaf, in ``iter_leaves`` order.

    Gives exactly the floats of ``[tree.get_distance(leaf) for leaf in
    tree.iter_leaves()]``: ete3 starts at 0.0 and adds the branch lengths from
    the leaf upwards, and so does this loop. It only leaves out the search for
    the common ancestor that ete3 repeats for every leaf, which made candidate
    selection quadratic in the number of leaves. ``tree`` may be a clade
    inside a larger tree only with ``clade=True`` (distances to the clade's
    top node; ete3 gives the same for a clade).
    """
    if tree.up is not None and not clade:  # not a root: keep the library call
        return [tree.get_distance(leaf) for leaf in tree.iter_leaves()]
    distances = []
    for leaf in tree.iter_leaves():
        distance = 0.0
        node = leaf
        while node is not tree:
            distance += node.dist
            node = node.up
        distances.append(distance)
    return distances


def _meandev_of_distances(distances: list) -> float:
    """Mean absolute deviation of the distances from their median."""
    if len(distances) < 2:
        return 0.0
    median_val = float(np.median(distances))
    return float(np.mean([abs(x - median_val) for x in distances]))


def _variance_of_distances(distances: list) -> float:
    """Same value as ``compute_tip_to_root_branch_length_variance``."""
    return float(np.var(distances)) if len(distances) > 1 else 0.0


def _tip_distance_meandev(tree: object) -> float:
    """Mean absolute deviation of the root-to-tip distances from their median.

    Used to rank TipDev candidate roots. This is not the minimal ancestor
    deviation (MAD) rooting of Tria et al. 2017, which scores ancestor
    deviations of all leaf pairs.
    """
    return _meandev_of_distances(_root_to_tip_distances(tree))


def _select_statistical_root_candidates(base_tree: object, max_candidates: int = 20) -> tuple:
    """Generate TipDev/MinVar root candidates from internal-node rerooting.

    Args:
        base_tree (object): Input rooted tree in renamed ID space.
        max_candidates (int): Max candidates kept per strategy.

    Returns:
        tuple: (tipdev_candidates, minvar_candidates)
    """
    internal_nodes = [n for n in base_tree.traverse() if (not n.is_leaf() and not n.is_root())]
    if not internal_nodes:
        return [], []

    all_candidates = _reroot_by_node_set(base_tree, internal_nodes)
    if not all_candidates:
        return [], []

    if max_candidates <= 0:
        max_candidates = 1
    keep_n = min(max_candidates, len(all_candidates))

    tipdev_ranked = sorted(all_candidates, key=_tip_distance_meandev)
    var_ranked = sorted(all_candidates, key=compute_tip_to_root_branch_length_variance)
    return tipdev_ranked[:keep_n], var_ranked[:keep_n]


@dataclass(frozen=True)
class _RootCandidate:
    """Lightweight rooted-candidate descriptor.

    Stores only the target clade leaves. The full rerooted tree is materialized
    only while scoring or writing the selected result, keeping large batches
    from holding thousands of complete tree copies in memory.
    """

    method: str
    leaf_names: tuple


def _candidate_from_leaf_names(method: str, leaf_names: list) -> _RootCandidate:
    """Create a deterministic candidate descriptor from target-clade leaves."""
    return _RootCandidate(method=method, leaf_names=tuple(sorted(leaf_names)))


_COPIED_CONTAINERS = (list, set, dict)


def _light_copy(tree: object) -> object:
    """Copy of an ete3 tree with the node attributes of ``tree.copy()``, without pickling.

    Every node gets its own attribute dict, ``features`` set and child list;
    other list, set and dict values are copied one level deep, all other
    values (names, lengths, supports, mapped names, the species function) are
    immutable or shared as ``tree.copy()`` shares them. About 4x faster than
    the pickle round trip of ``tree.copy()`` for the many candidate roots.
    """
    def clone(node):
        new = node.__class__.__new__(node.__class__)
        attrs = {}
        for key, value in node.__dict__.items():
            attrs[key] = value.copy() if isinstance(value, _COPIED_CONTAINERS) else value
        attrs["_children"] = []
        attrs["_up"] = None
        new.__dict__ = attrs
        return new

    root = clone(tree)
    stack = [(tree, root)]
    while stack:
        source, target = stack.pop()
        for child in source._children:
            new_child = clone(child)
            new_child._up = target
            target._children.append(new_child)
            stack.append((child, new_child))
    return root


def _materialize_root_candidate(base_tree: object, candidate: _RootCandidate) -> object:
    """Create a rerooted tree for a candidate descriptor."""
    tree = _light_copy(base_tree)
    leaf_names = list(candidate.leaf_names)
    if len(leaf_names) == 1:
        target = tree & leaf_names[0]
    else:
        target = tree.get_common_ancestor(leaf_names)
    if target != tree:
        tree.set_outgroup(target)
    return tree


class _SplitIndex:
    """Root split of a candidate re-rooting of ``base_tree``, without copying the tree.

    For a candidate whose leaves form a clade A of a tree with a two-child
    root, ``_root_signature(_materialize_root_candidate(base, A))`` is the
    split {A, all leaves - A}; for A = all leaves the tree is not re-rooted
    and it is the base root split. ``key`` returns that split as a frozenset
    of two frozensets, or ``None`` when the leaves are not a clade (the
    caller then materializes the candidate). Only for trees accepted by
    ``_plain_bifurcating``.
    """

    def __init__(self, base_tree: object):
        preorder = list(base_tree.traverse("preorder"))
        self.position = {}
        for node in preorder:
            if not node.children:
                self.position[node.name] = len(self.position)
        span = {}
        for node in reversed(preorder):
            if not node.children:
                i = self.position[node.name]
                span[node] = (i, i + 1)
            else:
                span[node] = (span[node.children[0]][0], span[node.children[-1]][1])
        self.clade_spans = set(span.values())
        self.all = frozenset(self.position)
        a, b = base_tree.children
        self.base = frozenset((frozenset(a.get_leaf_names()), frozenset(b.get_leaf_names())))

    def key(self, leaf_names):
        clade = frozenset(leaf_names)
        if len(clade) == len(self.all):
            return self.base if clade == self.all else None
        positions = [self.position.get(name) for name in clade]
        if not positions or None in positions:
            return None
        lo, hi = min(positions), max(positions) + 1
        if hi - lo != len(positions) or (lo, hi) not in self.clade_spans:
            return None
        return frozenset((clade, self.all - clade))

    @staticmethod
    def as_split(signature: tuple) -> frozenset:
        """``_root_signature`` of a materialized tree in the form returned by ``key``."""
        return frozenset(frozenset(part) for part in signature)


def _candidate_descriptors_by_node_set(
    base_tree: object,
    node_list: list,
    method: str,
) -> list:
    """Generate unique rerooting candidate descriptors from nodes."""
    index = _SplitIndex(base_tree) if _plain_bifurcating(base_tree) else None
    candidates = []
    seen = set()
    for node in node_list:
        try:
            leaf_names = node.get_leaf_names()
            sig = index.key(leaf_names) if index is not None else None
            if sig is not None:
                if len(leaf_names) == len(base_tree):
                    continue
            else:
                tree = _materialize_root_candidate(
                    base_tree, _candidate_from_leaf_names(method, leaf_names)
                )
                if tree == tree.get_tree_root() and len(leaf_names) == len(base_tree):
                    continue
                sig = _root_signature(tree)
                if index is not None:
                    sig = _SplitIndex.as_split(sig)
            if sig in seen:
                continue
            seen.add(sig)
            candidates.append(_candidate_from_leaf_names(method, leaf_names))
        except Exception as exc:
            logger.debug("Rerooting candidate failed for node (non-fatal): %s", exc)
            continue
    return candidates


def _pairwise_mrca_leaf_sets(tree: object, leaves: list) -> list:
    """Leaf names of the MRCA of every pair of ``leaves``, in order of first appearance.

    Gives the clades that ``tree.get_common_ancestor([a, b])`` returns for the
    pairs of ``itertools.combinations(leaves, 2)``, each clade once, in the
    order in which that loop meets them first; ``leaves`` must be in the
    tree's pre-order (``tree.get_leaves()`` order). For leaf i, the MRCAs with
    the later leaves j are the ancestors of i that hold one of them outside
    the branch leading to i; the first such j is found by bisection over the
    pre-order positions, so there are O(k x depth) steps instead of k^2
    common-ancestor searches (k = number of leaves).
    """
    preorder = list(tree.traverse("preorder"))
    names, position = [], {}
    for node in preorder:
        if not node.children:
            position[node] = len(names)
            names.append(node.name)
    span = {}
    for node in reversed(preorder):
        if not node.children:
            span[node] = (position[node], position[node] + 1)
        else:
            span[node] = (span[node.children[0]][0], span[node.children[-1]][1])
    leaf_positions = [position[leaf] for leaf in leaves]
    if any(b <= a for a, b in zip(leaf_positions, leaf_positions[1:])):
        raise ValueError("leaves must be in pre-order")
    result = []
    for index, leaf in enumerate(leaves):
        row = []
        child, ancestor = leaf, leaf.up
        while ancestor is not None:
            k = bisect_left(leaf_positions, span[child][1], lo=index + 1)
            if k < len(leaf_positions) and leaf_positions[k] < span[ancestor][1]:
                row.append((k, ancestor))
            child, ancestor = ancestor, ancestor.up
        row.sort(key=lambda item: item[0])
        for _, ancestor in row:
            start, end = span[ancestor]
            result.append(names[start:end])
    return result


def _outgroup_candidate_descriptors(tree: object, basal_species_set: set) -> list:
    """Generate outgroup candidate descriptors with the legacy candidate logic."""
    candidates = []
    added_topologies = set()

    all_basal_leaves = []
    for leaf in tree.get_leaves():
        leaf_species = leaf.name.split('_')[0] if '_' in leaf.name else leaf.name
        if leaf_species in basal_species_set:
            all_basal_leaves.append(leaf)

    if not all_basal_leaves:
        logger.info("No basal leaves found. Skipping rooting.")
        return candidates

    is_monophyletic = False
    try:
        if len(all_basal_leaves) == 1:
            is_monophyletic = True
        else:
            mrca_node = tree.get_common_ancestor(all_basal_leaves)
            mrca_leaves_names = set(mrca_node.get_leaf_names())
            basal_leaves_names = set([leaf.name for leaf in all_basal_leaves])
            if mrca_leaves_names == basal_leaves_names:
                is_monophyletic = True
    except Exception as exc:
        logger.warning("Monophyly check failed: %s", exc)
        is_monophyletic = False

    if is_monophyletic:
        try:
            basal_names = [leaf.name for leaf in all_basal_leaves]
            if len(basal_names) == 1:
                candidates.append(_candidate_from_leaf_names("outgroup", basal_names))
            else:
                full_mrca = tree.get_common_ancestor(basal_names)
                if full_mrca != tree:
                    candidates.append(
                        _candidate_from_leaf_names("outgroup", full_mrca.get_leaf_names())
                    )
        except Exception as exc:
            logger.warning("Failed optimized MRCA rooting: %s", exc)
        return candidates

    for leaf in all_basal_leaves:
        candidates.append(_candidate_from_leaf_names("outgroup", [leaf.name]))

    if len(all_basal_leaves) >= 2:
        for leaf_names in _pairwise_mrca_leaf_sets(tree, all_basal_leaves):
            mrca_leaves_signature = frozenset(leaf_names)
            if mrca_leaves_signature in added_topologies:
                continue
            added_topologies.add(mrca_leaves_signature)
            candidates.append(_candidate_from_leaf_names("outgroup", leaf_names))

    try:
        basal_leaves_names = [leaf.name for leaf in all_basal_leaves]
        full_mrca = tree.get_common_ancestor(basal_leaves_names)
        mrca_leaves_signature = frozenset(full_mrca.get_leaf_names())

        if mrca_leaves_signature not in added_topologies:
            candidates.append(
                _candidate_from_leaf_names("outgroup", full_mrca.get_leaf_names())
            )
            added_topologies.add(mrca_leaves_signature)
    except Exception as exc:
        logger.warning("Failed full basal MRCA rooting: %s", exc)

    return candidates


def _clean_outgroup_candidate(tree: object, basal_species_set: set):
    """Candidate for the branch that separates exactly the outgroup genes, or ``None``.

    The outgroup is ``basal_species_set``: the smaller species clade at the
    deepest species-tree split spanned by the gene tree. A candidate is
    returned only when one branch of the (unrooted) gene tree has every gene
    of these species on one side and every other gene on the other side.
    When the outgroup genes fall into several clades (for example outgroup
    paralogs from a duplication before the split, or gene-tree error), no
    such branch exists and ``None`` is returned.
    """
    leaves = tree.get_leaf_names()
    basal = frozenset(
        name for name in leaves
        if (name.split('_')[0] if '_' in name else name) in basal_species_set
    )
    rest = frozenset(leaves) - basal
    if not basal or not rest:
        return None
    content = tree.get_cached_content(store_attr="name")
    for target in (basal, rest):          # prefer the outgroup side for a deterministic orientation
        for node in tree.traverse("preorder"):
            if not node.is_root() and frozenset(content[node]) == target:
                return _candidate_from_leaf_names("outgroup", sorted(target))
    return None


# ---------------------------------------------------------------------------
# Outgroup rule for trees without a clean outgroup branch (rooter step 4)
# ---------------------------------------------------------------------------
# Re-implemented in PhyloTracer from a written description of the behaviour of
# OrthoFinder 2.3.8 (Emms & Kelly 2019, Genome Biol. 20:238; S_IO and S_AD as
# defined there). No OrthoFinder code is used. The candidate rule is applied
# without regard to the orientation of the input tree ("R1"): on the SimPhy
# benchmark of 2026-12-12 it recovered 0.72 of known roots in trees with an
# outgroup duplication older than the outgroup split, against 0.37 for the
# earlier outgroup-candidate enumeration and 0.58 for S_IO/S_AD over all branches.

def _sio_sad_score(a1, a2, b1, b2, n1, n2) -> float:
    """max(S_AD, S_IO) of one branch.

    ``a1``/``a2``: outgroup / ingroup species on one side of the branch,
    ``b1``/``b2`` on the other side, ``n1``/``n2``: species in the outgroup and
    ingroup clades of the species tree. S_AD (``f_dup``) scores the branch as a
    duplication older than the outgroup split, the two S_IO terms as the split
    between outgroup and ingroup in either orientation.
    """
    norm = 1.0 / (n1 * n1 * n2 * n2)
    f_dup = a1 * a2 * b1 * b2 * norm
    f_a = a1 * (n2 - a2) * (n1 - b1) * b2 * norm
    f_b = (n1 - a1) * a2 * b1 * (n2 - b2) * norm
    return max(f_dup, f_a, f_b)


def _duplication_loss_cost(rooted_tree: object, species_tree: object) -> int:
    """2 x duplications + losses of the LCA reconciliation of a rooted gene tree."""
    species_leaf = {leaf.name: leaf for leaf in species_tree.get_leaves()}
    depth = {}
    for node in species_tree.traverse("preorder"):
        depth[node] = 0 if node.is_root() else depth[node.up] + 1
    mapped = {}
    for node in rooted_tree.traverse("postorder"):
        if node.is_leaf():
            mapped[node] = species_leaf[_leaf_species(node.name)]
        else:
            targets = [mapped[child] for child in node.children]
            mapped[node] = targets[0] if len(set(targets)) == 1 else species_tree.get_common_ancestor(targets)
    duplications = losses = 0
    for node in rooted_tree.traverse():
        if node.is_leaf():
            continue
        is_dup = any(mapped[child] is mapped[node] for child in node.children)
        duplications += is_dup
        for child in node.children:
            losses += depth[mapped[child]] - depth[mapped[node]] - (0 if is_dup else 1)
    return 2 * duplications + losses


def _split_candidate(tree: object, split: frozenset) -> _RootCandidate:
    """Candidate for the branch separating ``split`` from the other leaves."""
    content = tree.get_cached_content(store_attr="name")
    leaves = frozenset(tree.get_leaf_names())
    for side in (split, leaves - split):
        for node in tree.traverse("preorder"):
            if not node.is_root() and frozenset(content[node]) == side:
                return _candidate_from_leaf_names("outgroup", sorted(side))
    raise ValueError("split is not a branch of the tree")


def outgroup_rule_root(tree: object, outgroup_species: set, species_tree: object):
    """Root of a gene tree with no branch that separates exactly the outgroup genes.

    Genes are labelled outgroup (species in ``outgroup_species``) or ingroup.
    At every node of the unrooted tree with three sides: if one side holds only
    outgroup genes, one only ingroup genes and the third both, the branch to the
    mixed side is a candidate; if two or more sides hold both, the branch to
    each of them is a candidate. Each candidate gets max(S_AD, S_IO)
    (``_sio_sad_score``), with the outgroup and ingroup clade sizes of the
    species tree (the ingroup clade is the species-tree clade of all species of
    the tree and of ``outgroup_species``, less the outgroup). The highest score
    wins; tied candidates are ordered by the duplication + loss cost (2D+L) of
    the LCA reconciliation, then by their sorted leaf names. Nodes of degree
    other than three give no candidate.

    Returns ``None`` when there is no candidate, else a dict with ``candidate``,
    ``score``, ``n_tied`` (candidates within 1e-12 of the best score) and
    ``gap`` (best score minus the second-best candidate score: 0 for a tie,
    ``nan`` with a single candidate).
    """
    leaves = tree.get_leaf_names()
    if len(leaves) < 3:
        return None
    species_of = {name: _leaf_species(name) for name in leaves}
    outgroup = set(outgroup_species)
    species_names = set(species_tree.get_leaf_names())
    spanned = sorted((set(species_of.values()) | outgroup) & species_names)
    if len(spanned) < 2:
        return None
    clade = species_tree.get_common_ancestor(spanned)
    ingroup = set(clade.get_leaf_names()) - outgroup
    n1, n2 = float(len(outgroup)), float(len(ingroup))
    if not n1 or not n2:
        return None

    all_leaves = frozenset(leaves)
    first = min(leaves)

    def canonical(side):
        return frozenset(all_leaves - side) if first in side else frozenset(side)

    work = tree.copy()
    work.set_outgroup(work & first)       # every other internal node now has three sides
    content = work.get_cached_content(store_attr="name")
    scores = {}
    for node in work.traverse("preorder"):
        if node.is_leaf() or node.is_root() or len(node.children) != 2:
            continue
        sides = [frozenset(content[child]) for child in node.children]
        sides.append(all_leaves - frozenset(content[node]))
        labels = [{species_of[name] in outgroup for name in side} for side in sides]
        mixed = [side for side, lab in zip(sides, labels) if len(lab) == 2]
        pure_out = any(lab == {True} for lab in labels)
        pure_in = any(lab == {False} for lab in labels)
        if not ((pure_out and pure_in and mixed) or len(mixed) >= 2):
            continue
        for side in mixed:
            here = {species_of[name] for name in side}
            there = {species_of[name] for name in all_leaves - side}
            scores[canonical(side)] = _sio_sad_score(
                len(here & outgroup), len(here & ingroup), len(there & outgroup), len(there & ingroup), n1, n2)
    if not scores:
        return None
    best = max(scores.values())
    tied = [split for split, value in scores.items() if value >= best - 1e-12]
    ranked = sorted(scores.values(), reverse=True)
    if len(tied) > 1:
        def order(split):
            candidate = _split_candidate(tree, split)
            return (_duplication_loss_cost(_materialize_root_candidate(tree, candidate), species_tree), sorted(split))
        tied.sort(key=order)
    return {
        "candidate": _split_candidate(tree, tied[0]),
        "score": best,
        "n_tied": len(tied),
        "gap": max(ranked[0] - ranked[1], 0.0) if len(ranked) > 1 else float("nan"),
    }



STAT_MATRIX_ROOT_COLUMNS = ["root_method", "outgroup_type", "outgroup_species", "outgroup_layer",
                            "outgroup_conflict", "score_gap", "ambiguous"]


def _outgroup_type(tree: object, outgroup_species: set, species_names=None) -> tuple:
    """``(outgroup_type, outgroup_species)`` of an unrooted gene tree.

    ``outgroup_type``: ``single_copy`` (one outgroup gene), ``monophyletic_multi``
    (several outgroup genes on one side of a branch), ``non_monophyletic``
    (several outgroup genes, no such branch) or ``absent`` (no outgroup gene,
    or no ingroup gene). ``outgroup_species``: the outgroup species of the
    tree, ``;``-separated, named through ``species_names`` when given.
    """
    leaves = tree.get_leaf_names()
    present = sorted({_leaf_species(name) for name in leaves} & set(outgroup_species))
    n_out = sum(1 for name in leaves if _leaf_species(name) in outgroup_species)
    if n_out == 0 or n_out == len(leaves):
        kind = "absent"
    elif n_out == 1:
        kind = "single_copy"
    elif _clean_outgroup_candidate(tree, outgroup_species) is not None:
        kind = "monophyletic_multi"
    else:
        kind = "non_monophyletic"
    names = sorted((species_names or {}).get(sp, sp) for sp in present)
    return kind, ";".join(names) if names else "NA"


ROOT_MODES = ("outgroup_first", "composite")
# Former name of ``composite``, still accepted (with a warning).
ROOT_MODE_ALIASES = {"score": "composite"}


def normalize_root_mode(root_mode: str) -> str:
    """Return the canonical root mode; ``score`` is the deprecated name of ``composite``."""
    if root_mode in ROOT_MODE_ALIASES:
        logger.warning("--root_mode %s is deprecated; use %s (same behaviour).", root_mode, ROOT_MODE_ALIASES[root_mode])
        return ROOT_MODE_ALIASES[root_mode]
    if root_mode not in ROOT_MODES:
        raise ValueError(f"root_mode must be one of {ROOT_MODES}, got {root_mode!r}")
    return root_mode


def _select_statistical_root_candidate_descriptors(
    base_tree: object,
    max_candidates: int = 20,
) -> tuple:
    """Select TipDev/MinVar descriptors without retaining all rerooted trees.

    The root-to-tip distances of each re-rooting are rebuilt without copying
    the tree (``_statistical_scores_without_copies``) when the tree allows it;
    otherwise each re-rooted tree is materialized. Both give the same floats.
    """
    internal_nodes = [n for n in base_tree.traverse() if (not n.is_leaf() and not n.is_root())]
    if not internal_nodes:
        return [], []

    scored = _statistical_scores_without_copies(base_tree, internal_nodes)
    if scored is None:
        scored = _statistical_scores_by_copies(base_tree, internal_nodes)
    if not scored:
        return [], []

    if max_candidates <= 0:
        max_candidates = 1
    keep_n = min(max_candidates, len(scored))

    # Ties are broken by the candidate's leaf names, not by traversal order,
    # so the selected set does not depend on how the input tree is written.
    tipdev_candidates = [
        _candidate_from_leaf_names("TipDev", item[3].leaf_names)
        for item in sorted(scored, key=lambda x: (x[0], x[3].leaf_names))[:keep_n]
    ]
    minvar_candidates = [
        _candidate_from_leaf_names("MinVar", item[3].leaf_names)
        for item in sorted(scored, key=lambda x: (x[1], x[3].leaf_names))[:keep_n]
    ]
    return tipdev_candidates, minvar_candidates


def _statistical_scores_by_copies(base_tree: object, internal_nodes: list) -> list:
    """``(TipDev, variance, order, candidate)`` of every distinct re-rooting at an internal node."""
    scored = []
    seen = set()
    order = 0
    for node in internal_nodes:
        try:
            candidate = _candidate_from_leaf_names("stat", node.get_leaf_names())
            tree = _materialize_root_candidate(base_tree, candidate)
            if tree == tree.get_tree_root() and len(candidate.leaf_names) == len(base_tree):
                continue
            sig = _root_signature(tree)
            if sig in seen:
                continue
            seen.add(sig)
            # one pass over the tree for both statistics
            distances = _root_to_tip_distances(tree)
            scored.append(
                (
                    _meandev_of_distances(distances),
                    _variance_of_distances(distances),
                    order,
                    candidate,
                )
            )
            order += 1
        except Exception as exc:
            logger.debug("Statistical rerooting candidate failed (non-fatal): %s", exc)
            continue
    return scored


def _plain_bifurcating(tree: object) -> bool:
    """Root with two children, no node with one child, unique leaf names (fast paths apply)."""
    if len(tree.children) != 2:
        return False
    names = set()
    for node in tree.traverse():
        if len(node.children) == 1:
            return False
        if not node.children:
            if node.name in names:
                return False
            names.add(node.name)
    return True


def _statistical_scores_without_copies(base_tree: object, internal_nodes: list):
    """``_statistical_scores_by_copies`` without materializing a re-rooted copy per node.

    For a re-rooting at node X, ete3's ``set_outgroup`` keeps every branch
    below the path X..old root, moves each path branch one step down, merges
    the two old root branches and halves X's branch (or, when X is a child of
    the root, splits the root edge in two). The root-to-tip distances of the
    re-rooted tree are rebuilt here with the same float additions in the same
    order (leaf upwards, as ``_root_to_tip_distances``) and listed in its
    ``iter_leaves`` order, so TipDev and variance are bit-identical. Returns
    ``None`` when the tree does not have a two-child root, has a one-child
    node or repeated leaf names (the caller then materializes the copies).
    """
    root = base_tree
    if not _plain_bifurcating(root):
        return None
    preorder = list(root.traverse("preorder"))
    leaves = [node for node in preorder if not node.children]
    names = [leaf.name for leaf in leaves]
    position = {leaf: i for i, leaf in enumerate(leaves)}
    span = {}
    for node in reversed(preorder):
        if not node.children:
            i = position[node]
            span[node] = (i, i + 1)
        else:
            span[node] = (span[node.children[0]][0], span[node.children[-1]][1])
    depth = {root: 0}
    for node in preorder[1:]:
        depth[node] = depth[node.up] + 1
    # prefix[i][j]: sum of the first j branch lengths from leaf i upwards, added one by one from 0.0
    prefix = []
    for leaf in leaves:
        sums = [0.0]
        total = 0.0
        node = leaf
        while node.up is not None:
            total += node.dist
            sums.append(total)
            node = node.up
        prefix.append(sums)
    leaf_depth = [depth[leaf] for leaf in leaves]
    all_names = frozenset(names)

    def below(clade, lo, hi):
        """distances of leaves lo..hi-1 up to (not including) the branch of ``clade``"""
        d = depth[clade]
        return [prefix[i][leaf_depth[i] - d] for i in range(lo, hi)]

    def others(parent, child):
        a, b = span[parent]
        ca, cb = span[child]
        return below(parent, a, ca) + below(parent, cb, b)

    scored, seen, order = [], set(), 0
    for x in internal_nodes:
        a, b = span[x]
        leaf_names = names[a:b]
        candidate = _candidate_from_leaf_names("stat", leaf_names)
        if len(candidate.leaf_names) == len(names):
            continue
        clade = frozenset(leaf_names)
        signature = frozenset((clade, all_names - clade))
        if signature in seen:
            continue
        seen.add(signature)
        parent = x.up
        if parent is root:
            y = root.children[1] if root.children[0] is x else root.children[0]
            half = (y.dist + x.dist) / 2
            dist = np.concatenate([np.asarray(below(x, a, b)) + half,
                                   np.asarray(below(y, *span[y])) + half])
        else:
            path = [parent]
            while path[-1].up is not root:
                path.append(path[-1].up)
            k = len(path) - 1
            top = path[k]
            y = root.children[1] if root.children[0] is top else root.children[0]
            half = (0 + x.dist) / 2
            # accumulated distances, layout [Y | level k | level k-1 | ... | level 0]
            seg_y = np.asarray(below(y, *span[y])) + (y.dist + top.dist)
            lengths = [len(seg_y)]
            acc = seg_y
            for i in range(k, -1, -1):
                level = np.asarray(others(path[i], path[i - 1] if i >= 1 else x))
                acc = np.concatenate([acc, level]) if len(level) else acc
                lengths.append(len(level))
                if i >= 1:
                    acc = acc + path[i - 1].dist
            acc = acc + half
            # re-rooted pre-order: X, level 0, level 1, ..., level k, Y
            bounds = np.cumsum([0] + lengths)
            pieces = [acc[bounds[j]:bounds[j + 1]] for j in range(len(lengths))]
            dist = np.concatenate([np.asarray(below(x, a, b)) + half] + pieces[:0:-1] + [pieces[0]])
        distances = dist.tolist()
        scored.append((_meandev_of_distances(distances), _variance_of_distances(distances), order, candidate))
        order += 1
    return scored


def _merge_unique_root_candidate_descriptors(
    base_tree: object,
    *candidate_groups: list,
) -> list:
    """Merge candidate descriptors and keep unique root-split signatures."""
    index = _SplitIndex(base_tree) if _plain_bifurcating(base_tree) else None
    merged = []
    seen = set()
    for group in candidate_groups:
        for candidate in group:
            sig = index.key(candidate.leaf_names) if index is not None else None
            if sig is not None:
                if sig in seen:
                    continue
                seen.add(sig)
                merged.append(candidate)
                continue
            try:
                tree = _materialize_root_candidate(base_tree, candidate)
                sig = _root_signature(tree)
                if index is not None:
                    sig = _SplitIndex.as_split(sig)
            except Exception as exc:
                logger.debug("Candidate descriptor materialization failed: %s", exc)
                continue
            if sig in seen:
                continue
            seen.add(sig)
            merged.append(candidate)
    return merged


_METHOD_PRIORITY = {"outgroup": 0, "GD": 1, "TipDev": 2, "MinVar": 3}
_SCORE_TIE_TOLERANCE = 1e-9


def _select_best_candidate(scores, candidates) -> int:
    """Index of the best-scoring candidate with a deterministic tie rule.

    Scores within ``_SCORE_TIE_TOLERANCE`` of the maximum are ties (exact ties
    are common because criteria are min-max scaled within each tree, and
    floating-point noise must not decide them). Ties go to the candidate source
    listed first in Methods (outgroup, duplication node, TipDev, MinVar) and then to
    the smallest sorted leaf-name tuple, which does not depend on input order.
    """
    scores = [float(sc) for sc in scores]
    finite = [sc for sc in scores if not np.isnan(sc)]
    if not finite:
        return 0
    best = max(finite)
    tied = [i for i, sc in enumerate(scores) if not np.isnan(sc) and sc >= best - _SCORE_TIE_TOLERANCE]
    return min(
        tied,
        key=lambda i: (_METHOD_PRIORITY.get(candidates[i].method, 99), candidates[i].leaf_names),
    )


def calculate_tree_statistics(
    tree: object,
    species_tree: object,
    lookup=None,
) -> tuple:
    """Compute candidate-tree statistics including RF.

    Args:
        tree (object): Candidate rooted tree.
        species_tree (object): Species tree used for GD and overlap metrics.
        lookup: optional ``SpeciesTreeLookup`` of ``species_tree``, shared by
            all candidates of one gene tree (same results without it).

    Returns:
        tuple: (deep, var, GD, species_overlap, gd_consistency, RF) summary statistics.

    Assumptions:
        The tree is bifurcating at the root.
    """
    if len(tree.children) < 2:
        return 0, 0, 0, 0, 0, 1.0  # RF fallback was 100, but normal range is [0,1]
    up_clade = tree.children[1]
    down_clade = tree.children[0]

    # = compute_tip_to_root_branch_length_variance(clade), without a common-ancestor search per leaf
    var_up = _variance_of_distances(_root_to_tip_distances(up_clade, clade=True))
    var_down = _variance_of_distances(_root_to_tip_distances(down_clade, clade=True))
    var = abs(var_up - var_down)

    def _mapped_topo_depth(clade: object) -> float:
        # Re-map by species set for the CURRENT rooted candidate tree.
        try:
            clade_species = get_species_set(clade)
            mapped_node = map_species_set_to_node(species_tree, clade_species)
            if mapped_node is not None:
                return float(species_tree.get_distance(mapped_node, topology_only=True) + 1)
        except Exception as exc:
            logger.debug("Species-set mapping failed (non-fatal): %s", exc)
        try:
            mapped_name = getattr(clade, "map", None)
            if mapped_name:
                try:
                    mapped_node = species_tree & mapped_name
                    return float(species_tree.get_distance(mapped_node, topology_only=True) + 1)
                except Exception as exc:
                    logger.debug("Named-map lookup failed (non-fatal): %s", exc)
        except Exception as exc:
            logger.debug("Map attribute access failed (non-fatal): %s", exc)
        fallback_depth = getattr(clade, "depth", 0)
        return float(0 if fallback_depth is None else fallback_depth)

    # Deep is defined on the side with fewer tips (proxy for outgroup side),
    # not by taking the minimum depth value across both sides.
    # With equal tip counts neither side is the smaller one; take the larger
    # depth of the two so the score does not depend on child order. (Tested on
    # 602 eight-species single-copy trees: agreement of the chosen root with the
    # species tree 343/602 with the larger depth, 325 with the mean, 269 with
    # the smaller; known-root simulations equal or better.)
    n_up, n_down = len(up_clade.get_leaf_names()), len(down_clade.get_leaf_names())
    if n_up > n_down:
        deep = _mapped_topo_depth(down_clade)
    elif n_down > n_up:
        deep = _mapped_topo_depth(up_clade)
    else:
        deep = max(_mapped_topo_depth(up_clade), _mapped_topo_depth(down_clade))

    species_overlap, GD, gd_consistency = calculate_species_overlap_gd_num(tree, species_tree, lookup)

    rf_val = _species_cluster_rf(tree, species_tree, lookup)
    return deep, var, GD, species_overlap, gd_consistency, rf_val


def calculate_species_overlap_gd_num(gene_tree: object, species_tree: object, lookup=None) -> tuple:
    """Compute species overlap ratio and GD count from duplication nodes.

    Args:
        gene_tree (object): Gene tree to analyze.
        species_tree (object): Species tree for duplication detection.
        lookup: optional ``SpeciesTreeLookup`` of ``species_tree`` (same results without it).

    Returns:
        float: Overlap ratio between the two child clades of the largest GD node.
        int: Number of detected duplication nodes.
        float: Mean GD consistency across duplication nodes.

    Assumptions:
        Duplication detection is performed by ``find_dup_node``.
    """
    if lookup is None or lookup.tree is not species_tree:
        lookup = SpeciesTreeLookup(species_tree)
    # Reconcile the tree being scored: rerooted candidates are copies of the
    # starting tree and would otherwise carry its is_gd/map labels, which are
    # wrong for every clade between the old and the new root.
    annotate_gene_tree(gene_tree, species_tree, lookup)
    dup_nodes = find_dup_node(gene_tree, species_tree, support_scale_mode="auto", lookup=lookup)
    if not dup_nodes:
        return 0.0, 0, 0.0
    # species and leaf counts below every node, from one post-order pass
    species_of = species_sets_by_node(gene_tree)
    n_leaves = {}
    for node in gene_tree.traverse("postorder"):
        n_leaves[node] = sum(n_leaves[child] for child in node.children) if node.children else 1
    largest_tree = max(dup_nodes, key=n_leaves.__getitem__)
    up_clade = largest_tree.children[1]
    down_clade = largest_tree.children[0]
    species_a = species_of[up_clade]
    species_b = species_of[down_clade]

    union_len = len(species_a | species_b)
    if union_len == 0:
        return 0.0, len(dup_nodes), 0.0

    overlap_ratio = len(species_a & species_b) / union_len
    gd_consistency_vals = []
    for dup_node in dup_nodes:
        if len(dup_node.children) < 2:
            continue
        left_species = species_of[dup_node.children[0]]
        right_species = species_of[dup_node.children[1]]
        if not left_species or not right_species:
            continue
        size_symmetry = min(len(left_species), len(right_species)) / max(
            len(left_species), len(right_species)
        )
        union_size = len(left_species | right_species)
        jaccard = (
            len(left_species & right_species) / union_size if union_size else 0.0
        )
        gd_consistency_vals.append(size_symmetry * jaccard)

    gd_consistency = float(np.mean(gd_consistency_vals)) if gd_consistency_vals else 0.0
    return overlap_ratio, len(dup_nodes), gd_consistency

# --------------------------
# 2. Core RF Calculation Logic
# --------------------------


def calculate_species_cluster_rf(gene_tree: PhyloTree, species_tree: PhyloTree, unrooted: bool = True) -> float:
    """Normalized species-cluster distance to the species tree (the ``RF`` metric).

    Reuses ``phylotracer.Tree_Comparator.compute_species_cluster_distance``.
    Earlier versions called this value "MulRF"; it is a rooted species-cluster
    distance, not the MulRF distance.
    """
    try:
        _ = unrooted  # kept for signature compatibility
        res = compute_species_cluster_distance(gene_tree, species_tree)
        rf_rate = res.get("normalized_distance")
        if rf_rate is None:
            return 1.0
        return float(rf_rate)
    except Exception as exc:
        logger.debug("Species-cluster distance failed: %s", exc)
        return 1.0


# deprecated name, kept for existing scripts
calculate_mulrf_rf_distance = calculate_species_cluster_rf


def _species_cluster_rf(gene_tree: object, species_tree: object, lookup=None) -> float:
    """``calculate_species_cluster_rf`` with the species-tree side computed once per species set.

    ``compute_species_cluster_distance`` copies and prunes the species tree
    for every candidate and collects the leaves below every gene-tree node.
    Here the species-tree clusters are kept per set of shared species (in
    ``lookup.memo``) and the gene-tree clusters come from one post-order
    union; the clusters, counts and the rounded value are the same.
    """
    if lookup is None or lookup.tree is not species_tree:
        lookup = SpeciesTreeLookup(species_tree)
    try:
        species = {leaf.name: infer_species_from_name(leaf.name, "_", "last") for leaf in gene_tree.iter_leaves()}
        leaf_names = lookup.memo.get("rf_leaf_names")
        if leaf_names is None:
            leaf_names = lookup.memo["rf_leaf_names"] = set(species_tree.get_leaf_names())
        shared = frozenset(set(species.values()) & leaf_names)
        if len(shared) < 2:
            return 1.0
        sp_bip = lookup.memo.get(("rf_bipartitions", shared))
        if sp_bip is None:
            pruned = species_tree.copy("newick")
            keep = sorted(shared & set(pruned.get_leaf_names()))
            if len(keep) < 2:
                return 1.0
            if len(keep) != len(pruned.get_leaf_names()):
                pruned.prune(keep, preserve_branch_length=True)
            sp_bip = lookup.memo[("rf_bipartitions", shared)] = get_bipartitions_species_tree(pruned, shared)
        n_shared = len(shared)
        gene_bip = set()
        clusters = {}
        empty = frozenset()
        for node in gene_tree.traverse("postorder"):
            if not node.children:
                sp = species.get(node.name)
                clusters[node] = frozenset((sp,)) if sp in shared else empty
                continue
            cluster = frozenset().union(*[clusters[child] for child in node.children])
            clusters[node] = cluster
            if node.up is not None and 1 < len(cluster) < n_shared:
                gene_bip.add(cluster)
        distance = len(gene_bip - sp_bip) + len(sp_bip - gene_bip)
        max_rf = len(gene_bip) + len(sp_bip)
        normalized = distance / max_rf if max_rf > 0 else 0.0
        return float(round(normalized, 6))
    except Exception as exc:
        logger.debug("Species-cluster distance failed: %s", exc)
        return 1.0


# --------------------------
# 3. Scoring and Normalization
# --------------------------


def _minmax_norm(s: pd.Series, cost: bool) -> pd.Series:
    """Direction-aware min-max normalization to [0, 1], higher = better.

    Args:
        s (pd.Series): Raw metric values.
        cost (bool): True if lower raw value is better (cost metric),
            False if higher raw value is better (benefit metric).

    Returns:
        pd.Series: Values in [0, 1] where 1 means best.
            When max == min (no discriminative power), returns 0.5 (neutral).
    """
    lo, hi = s.min(), s.max()
    if pd.isna(lo) or pd.isna(hi):  # guard against NaN in normalization
        return s
    if hi == lo:
        return pd.Series(0.5, index=s.index)
    normed = (s - lo) / (hi - lo)
    return (1.0 - normed) if cost else normed


def normalize_and_score(
    df: pd.DataFrame,
    weights: dict,
    include_rf: bool = True,
) -> pd.Series:
    """Direction-aware min-max normalization and weighted composite scoring.

    All six metrics (OD, BLV, GD, SO, GD_consistency, RF) are mapped to
    [0, 1] with **higher = better** before weighting, ensuring that assigned
    weights have their intended relative influence regardless of raw scale.

    Cost metrics (lower raw value is better):
        deep (OD), var (BLV), GD, RF -- normalized as (max - x)/(max - min).

    Benefit metrics (higher raw value is better):
        species_overlap (SO), gd_consistency -- normalized as (x - min)/(max - min).

    When max == min for any metric the column is set to 0.5 (neutral).

    Args:
        df (pd.DataFrame): Candidate-tree statistics with columns
            ``deep``, ``var``, ``GD``, ``species_overlap``, ``gd_consistency``,
            and optionally ``RF``.
        weights (dict): Prior-knowledge weights keyed by column name.
        include_rf (bool): Whether to include the RF column in scoring.

    Returns:
        pd.Series: Combined score per candidate. **Higher is better.**
    """
    COST_COLS    = ["deep", "var", "GD", "RF"]
    BENEFIT_COLS = ["species_overlap", "gd_consistency"]

    active_cols = ["deep", "var", "GD", "species_overlap", "gd_consistency"]
    if include_rf and "RF" in df.columns:
        active_cols.append("RF")

    # Build normalized DataFrame (all higher = better)
    normed = pd.DataFrame(index=df.index)
    for col in active_cols:
        if col not in df.columns:
            continue
        normed[col] = _minmax_norm(df[col], cost=(col in COST_COLS))

    # Re-normalize empirical weights to only the active (present) columns so
    # that dropping RF (include_rf=False) does not deflate the total score.
    raw_w = {c: weights.get(c, 0.0) for c in normed.columns}
    w_sum = sum(raw_w.values())
    if w_sum > 0:
        w = {c: v / w_sum for c, v in raw_w.items()}
    else:
        n = len(normed.columns)
        if n == 0:  # guard against empty columns
            return df
        w = {c: 1.0 / n for c in normed.columns}

    score = pd.Series(0.0, index=df.index)
    for col in normed.columns:
        score += normed[col] * w.get(col, 0.0)
    return score

# --------------------------
# 4. Main Process
# --------------------------


def root_one_tree(
    tree_id: str,
    tree_path: str,
    gene_to_new_name: dict,
    new_name_to_gene: dict,
    renamed_species_tree: object,
    stage1_weights: dict,
    dir_path: str,
    root_mode: str = "outgroup_first",
    manual_outgroup=None,
    species_names=None,
):
    """Root one gene tree, write ``<tree_id>.nwk`` and return its ``stat_matrix.csv`` row.

    Every tree gets a row; ``root_method`` says how its root was chosen:
    ``outgroup`` (clean outgroup branch), ``outgroup_rule`` (S_IO/S_AD rule),
    ``composite`` (six-criterion score, composite mode), ``composite_fallback``
    (six-criterion score in outgroup_first mode when the rule has no
    candidate), ``midpoint_skipped`` (one species or at most three genes;
    written midpoint-rooted) or ``no_candidate`` (written as read). The row
    also holds ``outgroup_type``, ``outgroup_species`` (names via
    ``species_names``, renamed ID -> species), ``outgroup_layer``,
    ``outgroup_conflict``, ``score_gap`` (best minus second-best candidate
    score; 0 for a tie) and ``ambiguous`` (1 when the best score is tied).

    ``root_mode="outgroup_first"`` (default): if one branch separates exactly the
    genes of the outgroup species, the tree is rooted there without scoring
    (``root_basis`` = ``outgroup``). Otherwise the outgroup rule
    (``outgroup_rule_root``: S_IO/S_AD of Emms & Kelly 2019 on OrthoFinder's
    candidate branches) chooses the root (``root_basis`` = ``outgroup_rule``);
    only a tree for which the rule finds no candidate is rooted by the
    six-criterion score over GD and statistical candidates (``root_basis`` =
    ``score``). ``root_mode="composite"`` scores the earlier outgroup
    candidates (every outgroup gene, every pair MRCA, the full MRCA), GD and
    statistical candidates together with the six criteria (``score`` is its
    former name).

    The outgroup is the first outgroup layer (``get_outgroup_layers``) or, with
    ``manual_outgroup`` (species of ``--outgroup``) present in the tree, those
    species; when none of them is present the dynamic layer is used. The
    returned row records ``outgroup_layer`` and ``outgroup_conflict``
    (``outgroup_layer_conflict`` of the written tree against the next layer).
    """

    # 1. Read and initial processing
    Phylo_t0 = read_phylo_tree(tree_path)
    Phylo_t1 = root_tre_with_midpoint_outgroup(Phylo_t0)
    Phylo_t2 = rename_input_tre(Phylo_t1, gene_to_new_name)

    # 2. Handle simple cases
    if len(get_species_set(Phylo_t2)) == 1 or len(get_species_list(Phylo_t2)) <= 3:
        rename_output_tre(
            Phylo_t2,
            new_name_to_gene,
            tree_id,
            dir_path,
            source_tree_path=tree_path,
        )
        return {"Tree": f"{tree_id}_1", "root_method": "midpoint_skipped"}

    # 3. Canonical starting tree (independent of the input's root),
    #    depth annotation & basal filtering
    renamed_species_tree = numbered_species_tree(renamed_species_tree)
    # species-tree lookups shared by every candidate of this tree (the species tree is not changed below)
    lookup = SpeciesTreeLookup(renamed_species_tree)
    Phylo_t2 = rename_input_tre(_canonical_start_tree(Phylo_t0), gene_to_new_name)
    Phylo_t2 = annotate_gene_tree(Phylo_t2, renamed_species_tree, lookup)

    root_mode = ROOT_MODE_ALIASES.get(root_mode, root_mode)
    current_gene_species = set(get_species_list(Phylo_t2))
    outgroup = resolve_outgroup(current_gene_species, renamed_species_tree, manual_outgroup)
    dynamic_basal_set = outgroup["species"]

    outgroup_type, outgroup_species = _outgroup_type(Phylo_t2, dynamic_basal_set, species_names)

    def _outgroup_fields(rooted):
        return {
            "outgroup_type": outgroup_type,
            "outgroup_species": outgroup_species,
            "outgroup_layer": outgroup["layer"],
            "outgroup_source": outgroup["source"],
            "outgroup_conflict": outgroup_layer_conflict(rooted, outgroup["species"], outgroup["second"]),
        }
    def _write_fixed_root(candidate, basis, score_gap="NA", ambiguous=0):
        best_tree = _materialize_root_candidate(Phylo_t2, candidate)
        best_tree.resolve_polytomy(recursive=True)
        outgroup_fields = _outgroup_fields(best_tree)   # before the leaves are renamed back
        deep, var, GD, species_overlap, gd_consistency, RF = calculate_tree_statistics(
            tree=best_tree,
            species_tree=renamed_species_tree,
            lookup=lookup,
        )
        rename_output_tre(
            best_tree,
            new_name_to_gene,
            tree_id,
            dir_path,
            source_tree_path=tree_path,
        )
        return {
            "Tree": f"{tree_id}_1", "score": np.nan,
            "deep": deep, "var": var, "GD": GD,
            "species_overlap": species_overlap,
            "gd_consistency": gd_consistency,
            "RF": RF,
            "root_basis": basis,
            "root_method": basis,
            **outgroup_fields,
            "score_gap": score_gap,
            "ambiguous": ambiguous,
        }

    if root_mode == "outgroup_first":
        clean = _clean_outgroup_candidate(Phylo_t2, dynamic_basal_set)
        if clean is not None:
            return _write_fixed_root(clean, "outgroup")
        ruled = outgroup_rule_root(Phylo_t2, dynamic_basal_set, renamed_species_tree)
        if ruled is not None:
            gap = "NA" if np.isnan(ruled["gap"]) else ruled["gap"]
            return _write_fixed_root(ruled["candidate"], "outgroup_rule", gap, int(ruled["n_tied"] > 1))

    # composite: the earlier outgroup-candidate enumeration, scored with GD and
    # statistical candidates. outgroup_first reaches this point only when the
    # outgroup rule found no candidate; it then scores GD and statistical
    # candidates alone.
    if root_mode == "composite":
        outgroup_root_list = _outgroup_candidate_descriptors(Phylo_t2, dynamic_basal_set)
    else:
        outgroup_root_list = []
    gd_nodes = find_dup_node(Phylo_t2, renamed_species_tree, support_scale_mode="auto", lookup=lookup)
    gd_root_list = _candidate_descriptors_by_node_set(Phylo_t2, gd_nodes, "GD")
    # A tree without branch lengths (ete3 reads every length as 1): TipDev, MinVar
    # and BLV would measure node counts, which places the root badly, so the
    # tree gets no TipDev/MinVar candidates and BLV is left out of its score
    # (design choice 2026-12-12; simulated S4 trees: outgroup-present recovery
    # 0.64 -> 0.99, the value reached with branch lengths).
    no_branch_lengths = source_has_no_branch_lengths(tree_path)
    if no_branch_lengths:
        tipdev_root_list, minvar_root_list = [], []
    else:
        tipdev_root_list, minvar_root_list = _select_statistical_root_candidate_descriptors(
            Phylo_t2, max_candidates=3
        )

    root_list = _merge_unique_root_candidate_descriptors(
        Phylo_t2,
        outgroup_root_list,
        gd_root_list,
        tipdev_root_list,
        minvar_root_list,
    )
    logger.debug(
        (
            "%s: candidate roots from outgroup=%d, from GD_nodes=%d, "
            "from TipDev=%d, from MinVar=%d, merged=%d"
        ),
        tree_id,
        len(outgroup_root_list),
        len(gd_root_list),
        len(tipdev_root_list),
        len(minvar_root_list),
        len(root_list),
    )

    if not root_list:
        logger.warning("No valid root candidates after basal filter.")
        rename_output_tre(
            Phylo_t2,
            new_name_to_gene,
            tree_id,
            dir_path,
            source_tree_path=tree_path,
        )
        return {"Tree": f"{tree_id}_1", "root_method": "no_candidate", **_outgroup_fields(Phylo_t2)}

    # ==========================================
    # Single-stage scoring: compute all metrics including RF
    # ==========================================
    temp_stats = []

    for n, candidate in enumerate(root_list):
        # tree is already in renamed Taxa ID format
        tree = _materialize_root_candidate(Phylo_t2, candidate)
        tree.resolve_polytomy(recursive=True)
        tree_key = f"{tree_id}_{n+1}"
        deep, var, GD, species_overlap, gd_consistency, RF = calculate_tree_statistics(
            tree=tree,
            species_tree=renamed_species_tree,
            lookup=lookup,
        )
        temp_stats.append({
            "Tree": tree_key,
            "deep": deep, "var": var, "GD": GD,
            "species_overlap": species_overlap,
            "gd_consistency": gd_consistency,
            "RF": RF,
        })
        # print(rename_input_tre(tree, new_name_to_gene))
        # print(deep, var, GD, species_overlap, gd_consistency, RF)
    current_df = pd.DataFrame(temp_stats)
    # without branch lengths BLV is not scored; the other weights are renormalized
    score_df = current_df.drop(columns=["var"]) if no_branch_lengths else current_df
    current_df["score"] = normalize_and_score(score_df, stage1_weights, include_rf=True)
    best_position = _select_best_candidate(current_df["score"].tolist(), root_list)
    best_row = current_df.iloc[best_position]

    # ==========================================
    # Output
    # ==========================================
    best_tree = _materialize_root_candidate(Phylo_t2, root_list[best_position])
    best_tree.resolve_polytomy(recursive=True)
    outgroup_fields = _outgroup_fields(best_tree)   # before the leaves are renamed back

    rename_output_tre(
        best_tree,
        new_name_to_gene,
        tree_id,
        dir_path,
        source_tree_path=tree_path,
    )

    record = best_row.to_dict()
    record.update(outgroup_fields)
    finite = sorted((float(x) for x in current_df["score"] if not np.isnan(x)), reverse=True)
    tied = sum(1 for x in finite if x >= finite[0] - _SCORE_TIE_TOLERANCE) if finite else 0
    record["ambiguous"] = int(tied > 1)
    record["score_gap"] = 0.0 if tied > 1 else (finite[0] - finite[1] if len(finite) > 1 else "NA")
    record["root_method"] = "composite" if root_mode == "composite" else "composite_fallback"
    if root_mode == "outgroup_first":
        record["root_basis"] = "score"
    return record


def _warn_input_caveats(tree_dict: dict) -> tuple:
    """Warn about trees whose scores rest on unit lengths or arbitrary resolutions.

    Returns ``(no_length_ids, polytomy_ids)``. A polytomy is a non-root node with
    more than two children, or a root with more than three (a root trifurcation
    is the usual unrooted form). Unreadable trees are left to the per-tree skip.
    """
    no_lengths, polytomies = [], []
    for tree_id, tree_path in tree_dict.items():
        if source_has_no_branch_lengths(tree_path):
            no_lengths.append(tree_id)
        try:
            tree = read_phylo_tree(tree_path)
        except Exception:
            continue
        if any(
            len(node.children) > (3 if node.is_root() else 2)
            for node in tree.traverse()
            if not node.is_leaf()
        ):
            polytomies.append(tree_id)
    if no_lengths:
        logger.warning(
            "%d gene tree(s) have no branch lengths (first: %s): for them BLV is left out "
            "of the score (the other weights are renormalized) and no TipDev/MinVar candidate "
            "roots are added.",
            len(no_lengths), ", ".join(no_lengths[:5]),
        )
    if polytomies:
        logger.warning(
            "%d gene tree(s) contain polytomies (first: %s): they are resolved arbitrarily "
            "for scoring and in the written trees (inserted splits: support 0, length 0).",
            len(polytomies), ", ".join(polytomies[:5]),
        )
    return no_lengths, polytomies


_ROOTING_CONTEXT: dict = {}


def _init_rooting_worker(gene_to_new_name, new_name_to_gene, renamed_species_tree, stage1_weights, dir_path,
                         root_mode="outgroup_first", manual_outgroup=None, species_names=None):
    """Store what every tree needs; runs once per worker process."""
    _ROOTING_CONTEXT.clear()
    _ROOTING_CONTEXT.update(
        gene_to_new_name=gene_to_new_name,
        new_name_to_gene=new_name_to_gene,
        renamed_species_tree=renamed_species_tree,
        stage1_weights=stage1_weights,
        dir_path=dir_path,
        root_mode=root_mode,
        manual_outgroup=manual_outgroup,
        species_names=species_names,
    )


def _root_tree_task(item):
    """Root one tree; returns ``(tree_id, tree_path, statistics_row, skip_reason)``."""
    tree_id, tree_path = item
    context = _ROOTING_CONTEXT
    try:
        record = root_one_tree(
            tree_id,
            tree_path,
            context["gene_to_new_name"],
            context["new_name_to_gene"],
            context["renamed_species_tree"],
            context["stage1_weights"],
            context["dir_path"],
            context.get("root_mode", "outgroup_first"),
            manual_outgroup=context.get("manual_outgroup"),
            species_names=context.get("species_names"),
        )
    except Exception as exc:
        # one unusable tree must not stop the batch
        remove_partial_outputs(os.path.join(context["dir_path"], f"{tree_id}.nwk"))
        return tree_id, tree_path, None, describe_exception(exc)
    return tree_id, tree_path, record, None


def root_main(
    tree_dict: dict,
    gene_to_new_name: dict,
    new_name_to_gene: dict,
    renamed_species_tree: object,
    stage1_weights: dict = None,
    threads: int = 1,
    root_mode: str = "outgroup_first",
    manual_outgroup=None,
    species_names=None,
) -> None:
    """Root gene trees and select optimal candidates using staged scoring.

    Args:
        tree_dict (dict): Mapping from tree identifiers to tree file paths.
        gene_to_new_name (dict): Mapping from original gene IDs to renamed IDs.
        new_name_to_gene (dict): Mapping from renamed IDs to original IDs.
        renamed_species_tree (object): Species tree with renamed taxa.
        stage1_weights (dict, optional): Prior-knowledge weights for
            deep/var/GD/species_overlap/gd_consistency/RF.
        threads (int): Number of worker processes. Each tree is rooted
            independently and results are collected in input order, so the
            output does not depend on this value.
        root_mode (str): ``"outgroup_first"`` (default) or ``"composite"``
            (``"score"`` is accepted as its former name); see
            ``root_one_tree``. With ``"outgroup_first"`` the run also writes
            ``root_basis.tsv`` (one row per input tree) and a ``root_basis``
            column in ``stat_matrix.csv``.
        manual_outgroup (set, optional): outgroup species (renamed IDs) from
            ``--outgroup``; a tree without any of them uses its dynamic
            outgroup layer.
        species_names (dict, optional): renamed species ID -> species name,
            for the ``outgroup_species`` column of ``stat_matrix.csv``, which
            has exactly one row per input tree.

    Returns:
        None

    Assumptions:
        Input trees are readable Newick files and species labels are consistent.
    """
    root_mode = normalize_root_mode(root_mode)
    # internal species-tree nodes need unique names for GD detection (a copy; the caller's tree is unchanged)
    renamed_species_tree = numbered_species_tree(renamed_species_tree)
    cwd = os.getcwd()
    explicit_output_dir = os.environ.get("PHYLTR_OUTPUT_DIR_EXPLICIT", "0") == "1"
    default_dir = "rooted_trees"
    dir_path = cwd if explicit_output_dir else (
        cwd
        if os.path.basename(os.path.normpath(cwd)) == default_dir
        else os.path.join(cwd, f"{default_dir}/")
    )
    if dir_path != cwd and os.path.exists(dir_path):
        shutil.rmtree(dir_path)
    os.makedirs(dir_path, exist_ok=True)


    pbar = tqdm(total=len(tree_dict), desc="Processing trees", unit="tree", dynamic_ncols=True)
    stat_matrix = []

    if stage1_weights is None:
        stage1_weights = {
            "deep": 0.30,
            "var": 0.10,
            "GD": 0.30,
            "species_overlap": 0.10,
            "gd_consistency": 0.10,
            "RF": 0.10,
        }
    logger.info(
        "Weights (OD, BLV, GD, SO, GD_consistency, RF) = %.2f, %.2f, %.2f, %.2f, %.2f, %.2f",
        stage1_weights.get("deep", 0.0),
        stage1_weights.get("var", 0.0),
        stage1_weights.get("GD", 0.0),
        stage1_weights.get("species_overlap", 0.0),
        stage1_weights.get("gd_consistency", 0.0),
        stage1_weights.get("RF", 0.0),
    )


    _warn_input_caveats(tree_dict)

    try:
        results = map_ordered(
            _root_tree_task,
            list(tree_dict.items()),
            threads=threads,
            initializer=_init_rooting_worker,
            initargs=(gene_to_new_name, new_name_to_gene, renamed_species_tree, stage1_weights, dir_path, root_mode,
                      manual_outgroup, species_names),
        )
        basis_rows = []
        for tree_id, tree_path, record, skip_reason in results:
            pbar.set_description(f"Processed {tree_id}")
            if skip_reason is not None:
                record_skipped_tree(tree_id, tree_path, "Phylo_Rooter", skip_reason)
                stat_matrix.append({"Tree": f"{tree_id}_1", "root_method": "not_rooted"})
                basis_rows.append((tree_id, "skipped", "NA", "NA", "NA"))
            else:
                stat_matrix.append(record)
                basis = record.get("root_basis") or (
                    "unscored" if record["root_method"] in ("midpoint_skipped", "no_candidate") else "score")
                basis_rows.append((tree_id, basis, record.get("outgroup_layer", "NA"),
                                   record.get("outgroup_source", "NA"), record.get("outgroup_conflict", "NA")))
            pbar.update(1)
        # trees removed by the input check never reach this function; they still get one row each
        listed = set(tree_dict)
        for tree_id, *_rest in skipped_trees():
            if _rest[1] == PREFLIGHT_STAGE and tree_id not in listed:
                listed.add(tree_id)
                stat_matrix.append({"Tree": f"{tree_id}_1", "root_method": "not_rooted"})
                basis_rows.append((tree_id, "skipped", "NA", "NA", "NA"))

        if root_mode == "outgroup_first":
            with open(os.path.join(dir_path, "root_basis.tsv"), "w") as handle:
                handle.write("tree_id\troot_basis\toutgroup_layer\toutgroup_source\toutgroup_conflict\n")
                for row in basis_rows:
                    handle.write("\t".join(str(x) for x in row) + "\n")
            counts = {b: sum(1 for row in basis_rows if row[1] == b)
                      for b in ("outgroup", "outgroup_rule", "score", "unscored", "skipped")}
            logger.info(
                "Root basis: outgroup %d, outgroup_rule %d, score %d, unscored %d, skipped %d (root_basis.tsv)",
                counts["outgroup"], counts["outgroup_rule"], counts["score"], counts["unscored"], counts["skipped"],
            )

        if manual_outgroup:
            absent = [row[0] for row in basis_rows if row[3] == "manual_absent"]
            if absent:
                logger.warning("%d gene tree(s) contain none of the --outgroup species (first: %s); they are rooted "
                               "on their own outgroup layer (outgroup_source = manual_absent).",
                               len(absent), ", ".join(absent[:5]))
        # Save report
        # one row per input tree, sorted by tree ID
        for row in stat_matrix:           # "NA" before the frame is built keeps 0/1 columns as integers
            for column in STAT_MATRIX_ROOT_COLUMNS:
                row.setdefault(column, "NA")
        stat_df = pd.DataFrame(stat_matrix)
        if not stat_df.empty:
            stat_df["tree_id"] = stat_df["Tree"].apply(lambda x: "_".join(x.split("_")[:-1]))
            score_cols = ["Tree", "score", "deep", "var", "GD", "species_overlap", "gd_consistency", "RF"]
            stat_df = stat_df.sort_values(by="tree_id", kind="stable").reindex(columns=score_cols + STAT_MATRIX_ROOT_COLUMNS)
            # rows without criteria (skipped trees) must not turn integer criteria into floats
            for column in score_cols[1:]:
                values = [row[column] for row in stat_matrix if column in row and not pd.isna(row[column])]
                if values and all(isinstance(v, (int, np.integer)) and not isinstance(v, bool) for v in values):
                    stat_df[column] = stat_df[column].astype("Int64")
            stat_df.to_csv(os.path.join(dir_path, "stat_matrix.csv"), index=False)  # save to dir_path not CWD

    finally:
        pbar.close()
