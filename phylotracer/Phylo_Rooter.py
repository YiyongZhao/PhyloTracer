
"""
Rooting utilities and RF-guided selection for the PhyloTracer pipeline.

This module generates candidate rooted trees, evaluates them using depth and
duplication statistics, and selects optimal roots with RF-based refinement.
"""

from dataclasses import dataclass
from itertools import combinations
import logging
import os
import shutil

logger = logging.getLogger(__name__)

import numpy as np
import pandas as pd
from ete3 import PhyloTree, Tree
from tqdm import tqdm

from phylotracer import (
    annotate_gene_tree,
    compute_tip_to_root_branch_length_variance,
    find_dup_node,
    get_species_list,
    get_species_set,
    map_species_set_to_node,
    read_phylo_tree,
    rename_input_tre,
    root_tre_with_midpoint_outgroup,
    serialize_tree_by_input_branch_length_style,
    source_has_no_branch_lengths,
)
from phylotracer.input_checks import (
    describe_exception,
    record_skipped_tree,
    remove_partial_outputs,
)
from phylotracer.parallel import map_ordered
from phylotracer.SpeciesCluster_Distance import compute_species_cluster_distance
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


def get_dynamic_basal_set(gene_tree_species_set: set, species_tree_root: object) -> set:
    """Compute a dynamic basal set based on gene-tree species coverage.

    Args:
        gene_tree_species_set (set): Species present in the gene tree.
        species_tree_root (object): Root node of the species tree.

    Returns:
        set: Basal species candidates for the current gene tree.

    Assumptions:
        The species tree is bifurcating; behavior for polytomies follows the
        original recursive logic.
    """
    # Recursion termination: reached a leaf node
    if species_tree_root.is_leaf():
        return set([species_tree_root.name])

    children = species_tree_root.get_children()

    # Assuming the species tree is bifurcating (if trifurcating, logic needs adjustment).
    # If there are multiple children, check which divergence the gene tree spans.

    # Get all species names under the two child branches of the current species tree node.
    # Note: Caching could optimize this, but species trees are usually small.
    clade_sets = []
    for child in children:
        clade_sets.append(set(child.get_leaf_names()))

    # Check which clades contain species from the gene tree
    present_flags = []
    for c_set in clade_sets:
        if not gene_tree_species_set.isdisjoint(c_set):
            present_flags.append(True)
        else:
            present_flags.append(False)

    # --- Core Logic ---

    # Case A: Gene tree species span the current divergence point (present in at least two sub-clades)
    if sum(present_flags) >= 2:
        # This is the earliest divergence point we are looking for.
        # We select the clade with fewer leaves as the "relative outgroup".

        valid_children = []
        for i, has_gene in enumerate(present_flags):
            if has_gene:
                valid_children.append((children[i], len(clade_sets[i])))

        # Sort by clade size in the species tree (ascending)
        valid_children.sort(key=lambda x: x[1])

        # Return all species in the smallest clade as the Basal Set
        best_outgroup_node = valid_children[0][0]
        return set(best_outgroup_node.get_leaf_names())

    # Case B: Gene tree species fall entirely within one sub-clade
    elif sum(present_flags) == 1:
        for i, has_gene in enumerate(present_flags):
            if has_gene:
                return get_dynamic_basal_set(gene_tree_species_set, children[i])

    # Case C: No gene tree species found (should not happen theoretically), return empty
    return set()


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


def _root_to_tip_distances(tree: object) -> list:
    """Root-to-tip distance of every leaf, in ``iter_leaves`` order.

    Gives exactly the floats of ``[tree.get_distance(leaf) for leaf in
    tree.iter_leaves()]``: ete3 starts at 0.0 and adds the branch lengths from
    the leaf upwards, and so does this loop. It only leaves out the search for
    the common ancestor that ete3 repeats for every leaf, which made candidate
    selection quadratic in the number of leaves.
    """
    if tree.up is not None:  # not a root: keep the library call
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


def _materialize_root_candidate(base_tree: object, candidate: _RootCandidate) -> object:
    """Create a rerooted tree for a candidate descriptor."""
    tree = base_tree.copy()
    leaf_names = list(candidate.leaf_names)
    if len(leaf_names) == 1:
        target = tree & leaf_names[0]
    else:
        target = tree.get_common_ancestor(leaf_names)
    if target != tree:
        tree.set_outgroup(target)
    return tree


def _candidate_descriptors_by_node_set(
    base_tree: object,
    node_list: list,
    method: str,
) -> list:
    """Generate unique rerooting candidate descriptors from nodes."""
    candidates = []
    seen = set()
    for node in node_list:
        try:
            leaf_names = node.get_leaf_names()
            tree = _materialize_root_candidate(
                base_tree, _candidate_from_leaf_names(method, leaf_names)
            )
            if tree == tree.get_tree_root() and len(leaf_names) == len(base_tree):
                continue
            sig = _root_signature(tree)
            if sig in seen:
                continue
            seen.add(sig)
            candidates.append(_candidate_from_leaf_names(method, leaf_names))
        except Exception as exc:
            logger.debug("Rerooting candidate failed for node (non-fatal): %s", exc)
            continue
    return candidates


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
        for leaf1, leaf2 in combinations(all_basal_leaves, 2):
            try:
                pair_mrca = tree.get_common_ancestor([leaf1, leaf2])
                mrca_leaves_signature = frozenset(pair_mrca.get_leaf_names())

                if mrca_leaves_signature in added_topologies:
                    continue
                added_topologies.add(mrca_leaves_signature)

                candidates.append(
                    _candidate_from_leaf_names("outgroup", pair_mrca.get_leaf_names())
                )
            except Exception as exc:
                logger.debug("Failed pairwise MRCA rooting (non-fatal): %s", exc)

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
    """Select TipDev/MinVar descriptors without retaining all rerooted trees."""
    internal_nodes = [n for n in base_tree.traverse() if (not n.is_leaf() and not n.is_root())]
    if not internal_nodes:
        return [], []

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


def _merge_unique_root_candidate_descriptors(
    base_tree: object,
    *candidate_groups: list,
) -> list:
    """Merge candidate descriptors and keep unique root-split signatures."""
    merged = []
    seen = set()
    for group in candidate_groups:
        for candidate in group:
            try:
                tree = _materialize_root_candidate(base_tree, candidate)
                sig = _root_signature(tree)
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
) -> tuple:
    """Compute candidate-tree statistics including RF.

    Args:
        tree (object): Candidate rooted tree.
        species_tree (object): Species tree used for GD and overlap metrics.

    Returns:
        tuple: (deep, var, GD, species_overlap, gd_consistency, RF) summary statistics.

    Assumptions:
        The tree is bifurcating at the root.
    """
    if len(tree.children) < 2:
        return 0, 0, 0, 0, 0, 1.0  # RF fallback was 100, but normal range is [0,1]
    up_clade = tree.children[1]
    down_clade = tree.children[0]

    var_up = compute_tip_to_root_branch_length_variance(up_clade)
    var_down = compute_tip_to_root_branch_length_variance(down_clade)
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

    species_overlap, GD, gd_consistency = calculate_species_overlap_gd_num(tree, species_tree)

    rf_val = calculate_species_cluster_rf(tree, species_tree)
    return deep, var, GD, species_overlap, gd_consistency, rf_val


def calculate_species_overlap_gd_num(gene_tree: object, species_tree: object) -> tuple:
    """Compute species overlap ratio and GD count from duplication nodes.

    Args:
        gene_tree (object): Gene tree to analyze.
        species_tree (object): Species tree for duplication detection.

    Returns:
        float: Overlap ratio between the two child clades of the largest GD node.
        int: Number of detected duplication nodes.
        float: Mean GD consistency across duplication nodes.

    Assumptions:
        Duplication detection is performed by ``find_dup_node``.
    """
    # Reconcile the tree being scored: rerooted candidates are copies of the
    # starting tree and would otherwise carry its is_gd/map labels, which are
    # wrong for every clade between the old and the new root.
    annotate_gene_tree(gene_tree, species_tree)
    dup_nodes = find_dup_node(gene_tree, species_tree, support_scale_mode="auto")
    if not dup_nodes:
        return 0.0, 0, 0.0
    largest_tree = max(dup_nodes, key=lambda node: len(node.get_leaves()))
    up_clade = largest_tree.children[1]
    down_clade = largest_tree.children[0]
    species_list_a = get_species_list(up_clade)
    species_list_b = get_species_list(down_clade)

    union_len = len(set(species_list_a) | set(species_list_b))
    if union_len == 0:
        return 0.0, len(dup_nodes), 0.0

    overlap_ratio = len(set(species_list_a) & set(species_list_b)) / union_len
    gd_consistency_vals = []
    for dup_node in dup_nodes:
        if len(dup_node.children) < 2:
            continue
        left_species = set(get_species_list(dup_node.children[0]))
        right_species = set(get_species_list(dup_node.children[1]))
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

    Reuses ``phylotracer.SpeciesCluster_Distance.compute_species_cluster_distance``.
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
):
    """Root one gene tree, write ``<tree_id>.nwk`` and return its statistics row.

    Returns ``None`` for trees written without scoring (one species, at most
    three genes, or no root candidate).

    ``root_mode="outgroup_first"`` (default): if one branch separates exactly the
    genes of the outgroup species, the tree is rooted there without scoring
    (``root_basis`` = ``outgroup``). Otherwise, when outgroup candidates exist,
    only they are compared (``root_basis`` = ``outgroup_candidates``); GD and
    statistical candidates are scored only for a tree without outgroup
    candidates (``root_basis`` = ``score``). ``root_mode="composite"`` scores
    outgroup, GD and statistical candidates together with the six criteria
    (``score`` is its former name).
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
        return None

    # 3. Canonical starting tree (independent of the input's root),
    #    depth annotation & basal filtering
    Phylo_t2 = rename_input_tre(_canonical_start_tree(Phylo_t0), gene_to_new_name)
    Phylo_t2 = annotate_gene_tree(Phylo_t2, renamed_species_tree)

    root_mode = ROOT_MODE_ALIASES.get(root_mode, root_mode)
    current_gene_species = set(get_species_list(Phylo_t2))
    dynamic_basal_set = get_dynamic_basal_set(current_gene_species, renamed_species_tree)
    if root_mode == "outgroup_first":
        clean = _clean_outgroup_candidate(Phylo_t2, dynamic_basal_set)
        if clean is not None:
            best_tree = _materialize_root_candidate(Phylo_t2, clean)
            best_tree.resolve_polytomy(recursive=True)
            deep, var, GD, species_overlap, gd_consistency, RF = calculate_tree_statistics(
                tree=best_tree,
                species_tree=renamed_species_tree,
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
                "root_basis": "outgroup",
            }

    outgroup_root_list = _outgroup_candidate_descriptors(Phylo_t2, dynamic_basal_set)

    # outgroup_first: with outgroup candidates, compare only them (no GD or
    # statistical candidate can win over the outgroup).
    outgroup_only = root_mode == "outgroup_first" and bool(outgroup_root_list)
    if outgroup_only:
        gd_root_list = []
    else:
        gd_nodes = find_dup_node(Phylo_t2, renamed_species_tree, support_scale_mode="auto")
        gd_root_list = _candidate_descriptors_by_node_set(Phylo_t2, gd_nodes, "GD")
    # A tree without branch lengths (ete3 reads every length as 1): TipDev, MinVar
    # and BLV would measure node counts, which places the root badly, so the
    # tree gets no TipDev/MinVar candidates and BLV is left out of its score
    # (design choice 2026-12-12; simulated S4 trees: outgroup-present recovery
    # 0.64 -> 0.99, the value reached with branch lengths).
    no_branch_lengths = source_has_no_branch_lengths(tree_path)
    if no_branch_lengths or outgroup_only:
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
        return None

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

    rename_output_tre(
        best_tree,
        new_name_to_gene,
        tree_id,
        dir_path,
        source_tree_path=tree_path,
    )

    record = best_row.to_dict()
    if root_mode == "outgroup_first":
        record["root_basis"] = "outgroup_candidates" if outgroup_only else "score"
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
                         root_mode="outgroup_first"):
    """Store what every tree needs; runs once per worker process."""
    _ROOTING_CONTEXT.clear()
    _ROOTING_CONTEXT.update(
        gene_to_new_name=gene_to_new_name,
        new_name_to_gene=new_name_to_gene,
        renamed_species_tree=renamed_species_tree,
        stage1_weights=stage1_weights,
        dir_path=dir_path,
        root_mode=root_mode,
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

    Returns:
        None

    Assumptions:
        Input trees are readable Newick files and species labels are consistent.
    """
    root_mode = normalize_root_mode(root_mode)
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
            initargs=(gene_to_new_name, new_name_to_gene, renamed_species_tree, stage1_weights, dir_path, root_mode),
        )
        basis_rows = []
        for tree_id, tree_path, record, skip_reason in results:
            pbar.set_description(f"Processed {tree_id}")
            if skip_reason is not None:
                record_skipped_tree(tree_id, tree_path, "Phylo_Rooter", skip_reason)
                basis_rows.append((tree_id, "skipped"))
            elif record is not None:
                stat_matrix.append(record)
                basis_rows.append((tree_id, record.get("root_basis", "score")))
            else:
                basis_rows.append((tree_id, "unscored"))
            pbar.update(1)

        if root_mode == "outgroup_first":
            with open(os.path.join(dir_path, "root_basis.tsv"), "w") as handle:
                handle.write("tree_id\troot_basis\n")
                for tree_id, basis in basis_rows:
                    handle.write(f"{tree_id}\t{basis}\n")
            counts = {b: sum(1 for _, x in basis_rows if x == b)
                      for b in ("outgroup", "outgroup_candidates", "score", "unscored", "skipped")}
            logger.info(
                "Root basis: outgroup %d, outgroup_candidates %d, score %d, unscored %d, skipped %d (root_basis.tsv)",
                counts["outgroup"], counts["outgroup_candidates"], counts["score"], counts["unscored"], counts["skipped"],
            )

        # Save report
        stat_df = pd.DataFrame(stat_matrix)
        if not stat_df.empty:
            stat_df["tree_id"] = stat_df["Tree"].apply(lambda x: "_".join(x.split("_")[:-1]))
            cols = ["Tree", "score", "deep", "var", "GD", "species_overlap", "gd_consistency", "RF"]
            if root_mode == "outgroup_first":
                cols.append("root_basis")
            stat_df = stat_df.sort_values(by=["tree_id", "score"], ascending=[True, False])[cols]
            stat_df.to_csv(os.path.join(dir_path, "stat_matrix.csv"), index=False)  # save to dir_path not CWD

    finally:
        pbar.close()
