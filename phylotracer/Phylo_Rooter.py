"""
Gene-tree rooting for the PhyloTracer pipeline (Phylo_Rooter).

A gene tree whose genes span the species-tree root split and whose genes of
the smaller root side form one side of a branch (the "outgroup") is rooted on
that branch; with --outgroup, the branch of the given outgroup species when
there is one. Every other tree is rooted on the branch with the highest EBc
score (``rooter_ebc``): the log-probability of its duplication/loss
reconciliation under per-branch rates learned from the run's own trees, plus a
molecular-clock term, weighted as learned from the same trees. A run with
fewer than 20 trees to learn from (``rooter_ebc.MIN_CONFIDENT_TREES``) uses the
earlier rules instead: the outgroup branch of the outgroup at the deepest
species-tree split the tree spans, else the outgroup rule of OrthoFinder
(S_IO/S_AD), else the branch with the fewest duplications x 2 + losses.
Remaining ties between candidate roots are broken by the input gene names.
"""

from dataclasses import dataclass
import logging
import os
import shutil

logger = logging.getLogger(__name__)

import numpy as np
import pandas as pd
from tqdm import tqdm

from phylotracer import (
    get_species_list,
    get_species_set,
    is_rooted,
    read_phylo_tree,
    rename_input_tre,
    root_tre_with_midpoint_outgroup,
    serialize_tree_by_input_branch_length_style,
)
from phylotracer.input_checks import (
    describe_exception,
    PREFLIGHT_STAGE,
    record_skipped_tree,
    remove_partial_outputs,
    skipped_trees,
)
from phylotracer.parallel import map_ordered
from phylotracer.BranchLength_NumericConverter import write_tree_to_newick
from phylotracer.Ortho_Retriever import _suppress_unary_nodes
from phylotracer import rooter_ebc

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


def outgroup_rule_root(tree: object, outgroup_species: set, species_tree: object, original=None):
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
    the LCA reconciliation, then by their sorted gene names (``original``:
    internal leaf name -> input gene name, so that the order does not depend
    on the imap line order). Nodes of degree other than three give no candidate.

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
    okey = _original_key(original)
    first = min(leaves, key=okey)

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
            return (_duplication_loss_cost(_materialize_root_candidate(tree, candidate), species_tree),
                    sorted(okey(name) for name in split))
        tied.sort(key=order)
    return {
        "candidate": _split_candidate(tree, tied[0]),
        "score": best,
        "n_tied": len(tied),
        "gap": max(ranked[0] - ranked[1], 0.0) if len(ranked) > 1 else float("nan"),
    }




def _original_key(original):
    """Sort key of an internal leaf name: the input gene name (``original``: internal -> input name)."""
    if not original:
        return lambda name: name
    return lambda name: original.get(name, name)


def _min_duplication_loss_root(tree: object, species_tree: object, original=None):
    """Root on the branch with the fewest duplications x 2 + losses (fallback without an outgroup root).

    LCA reconciliation on ``species_tree`` (as ``_duplication_loss_cost``) for the tree rooted on every
    branch, from one reconciliation of each side of every branch (linear in the number of branches).
    Ties go to the sorted gene names (``original``, as in ``outgroup_rule_root``) of the side without
    the smallest gene name. Returns ``None`` for fewer than three leaves, else a dict with
    ``candidate``, ``cost``, ``n_tied`` and ``gap`` (second-lowest minus lowest cost: 0 for a tie,
    ``nan`` with a single branch).
    """
    leaves = tree.get_leaf_names()
    if len(leaves) < 3:
        return None
    sp_leaves = species_tree.get_leaves()
    bit = {leaf.name: 1 << i for i, leaf in enumerate(sp_leaves)}
    mask, depth = {}, {}
    for node in species_tree.traverse("preorder"):
        depth[node] = 0 if node.is_root() else depth[node.up] + 1
    for node in species_tree.traverse("postorder"):
        mask[node] = bit[node.name] if node.is_leaf() else 0
        for child in node.children:
            mask[node] |= mask[child]
    lca_cache = {}

    def lca(m):
        found = lca_cache.get(m)
        if found is None:
            found = species_tree
            while True:
                below = [c for c in found.children if mask[c] & m == m]
                if not below:
                    break
                found = below[0]
            lca_cache[m] = found
        return found

    def combine(parts):
        m = 0
        for part in parts:
            m |= part[0]
        top = lca(m)
        dup = any(part[1] is top for part in parts)
        dups = sum(part[2] for part in parts) + int(dup)
        losses = sum(part[3] + depth[part[1]] - depth[top] - (0 if dup else 1) for part in parts)
        return m, top, dups, losses

    species_leaf = {leaf.name: leaf for leaf in sp_leaves}
    down = {}
    for node in tree.traverse("postorder"):
        if node.is_leaf():
            sp = species_leaf[_leaf_species(node.name)]
            down[node] = (bit[sp.name], sp, 0, 0)
        else:
            down[node] = combine([down[c] for c in node.children])
    up = {}
    root = tree.get_tree_root()
    for node in tree.traverse("preorder"):
        if node is root:
            continue
        parent = node.up
        parts = [down[s] for s in parent.children if s is not node]
        if parent is not root:
            parts.append(up[parent])
        up[node] = parts[0] if len(parts) == 1 else combine(parts)
    all_leaves = frozenset(leaves)
    okey = _original_key(original)
    first = min(leaves, key=okey)
    content = tree.get_cached_content(store_attr="name")
    costs = {}
    for node in tree.traverse("preorder"):
        if node is root:
            continue
        if node.up is root and len(root.children) == 2 and node is root.children[1]:
            continue      # the same branch as the root's first child
        _m, _top, dups, losses = combine([down[node], up[node]])
        side = frozenset(content[node])
        split = frozenset(all_leaves - side) if first in side else side
        costs[split] = (2 * dups + losses, sorted(content[node]))
    ranked = sorted(costs.items(), key=lambda item: (item[1][0], sorted(okey(name) for name in item[0])))
    best_split, (best_cost, side_names) = ranked[0]
    n_tied = sum(1 for _s, (c, _n) in ranked if c == best_cost)
    return {
        "candidate": _candidate_from_leaf_names("duplication_loss", side_names),
        "cost": best_cost,
        "n_tied": n_tied,
        "gap": float(ranked[1][1][0] - best_cost) if len(ranked) > 1 else float("nan"),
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


# --------------------------
# 2. Main Process
# --------------------------


def root_one_tree(
    tree_id: str,
    tree_path: str,
    gene_to_new_name: dict,
    new_name_to_gene: dict,
    renamed_species_tree: object,
    dir_path: str,
    manual_outgroup=None,
    species_names=None,
    ebc_model=None,
):
    """Root one gene tree, write ``<tree_id>.nwk`` and return its ``stat_matrix.csv`` row.

    With ``ebc_model`` (``learn_ebc_model``, learned from the run): a tree
    whose outgroup is the smaller side of the species-tree root split (outgroup
    layer 1) or the ``--outgroup`` species, and whose outgroup genes form one
    side of a branch, is rooted there (``outgroup``); every other tree on the
    branch with the highest EBc score (``ebc``; ``score_gap`` = best minus
    second-best score, ``ambiguous`` = 1 for a tie). Without a model (fewer
    than ``rooter_ebc.MIN_CONFIDENT_TREES`` trees to learn from, or a species
    tree whose root is not binary) the rules below are used unchanged.

    If one branch separates exactly the genes of the outgroup species, the
    tree is rooted there (``root_method`` = ``outgroup``). Otherwise the
    outgroup rule (``outgroup_rule_root``: S_IO/S_AD of Emms & Kelly 2019 on
    OrthoFinder's candidate branches) chooses the root (``outgroup_rule``).
    A tree for which the rule finds no candidate (for example when the
    outgroup genes sit at polytomies) is rooted on the branch with the fewest
    duplications x 2 + losses (``duplication_loss``,
    ``_min_duplication_loss_root``). A tree of at most three genes is rooted
    on its outgroup when one branch separates the outgroup genes
    (``outgroup``). A tree of one species, or of at most three genes without
    such a branch, is not scored: a rooted input keeps its root
    (``kept_input_root``), an unrooted one is midpoint-rooted
    (``midpoint_skipped``).

    The outgroup is the first outgroup layer (``get_outgroup_layers``) or, with
    ``manual_outgroup`` (species of ``--outgroup``) present in the tree, those
    species; when none of them is present the dynamic layer is used. The row
    also holds ``outgroup_type``, ``outgroup_species`` (names via
    ``species_names``, renamed ID -> species), ``outgroup_layer``,
    ``outgroup_conflict`` (``outgroup_layer_conflict`` of the written tree
    against the next layer), ``score_gap`` (outgroup rule: best minus
    second-best S_IO/S_AD score; duplication_loss: second-lowest minus lowest
    2D+L; 0 for a tie, NA with one candidate or a clean outgroup branch) and
    ``ambiguous`` (1 when the best candidate is tied).
    """

    # 1. Read and initial processing (nodes with a single child are removed, as Ortho_Retriever does)
    Phylo_t0 = _suppress_unary_nodes(read_phylo_tree(tree_path))
    Phylo_t1 = root_tre_with_midpoint_outgroup(Phylo_t0)
    Phylo_t2 = rename_input_tre(Phylo_t1, gene_to_new_name)

    # 2. Trees that are not scored: one species, or at most three genes without a clean outgroup branch
    def _write_unscored(tree):
        _canonical_child_order(tree, new_name_to_gene)
        rename_output_tre(
            tree,
            new_name_to_gene,
            tree_id,
            dir_path,
            source_tree_path=tree_path,
        )
        # root_tre_with_midpoint_outgroup keeps the root of a rooted input
        method = "kept_input_root" if is_rooted(Phylo_t0) else "midpoint_skipped"
        return {"Tree": f"{tree_id}_1", "root_method": method}

    if len(get_species_set(Phylo_t2)) == 1:
        return _write_unscored(Phylo_t2)
    small = len(get_species_list(Phylo_t2)) <= 3
    unscored_tree = Phylo_t2

    # 3. Canonical starting tree (independent of the input's root) and its outgroup
    Phylo_t2 = rename_input_tre(_canonical_start_tree(Phylo_t0), gene_to_new_name)
    current_gene_species = set(get_species_list(Phylo_t2))
    outgroup = resolve_outgroup(current_gene_species, renamed_species_tree, manual_outgroup)
    dynamic_basal_set = outgroup["species"]
    outgroup_type, outgroup_species = _outgroup_type(Phylo_t2, dynamic_basal_set, species_names)

    def _write_root(candidate, basis, score_gap="NA", ambiguous=0):
        best_tree = _materialize_root_candidate(Phylo_t2, candidate)
        best_tree.resolve_polytomy(recursive=True)
        # before the leaves are renamed back
        conflict = outgroup_layer_conflict(best_tree, outgroup["species"], outgroup["second"])
        _canonical_child_order(best_tree, new_name_to_gene)
        rename_output_tre(
            best_tree,
            new_name_to_gene,
            tree_id,
            dir_path,
            source_tree_path=tree_path,
        )
        return {
            "Tree": f"{tree_id}_1",
            "root_basis": basis,
            "root_method": basis,
            "outgroup_type": outgroup_type,
            "outgroup_species": outgroup_species,
            "outgroup_layer": outgroup["layer"],
            "outgroup_source": outgroup["source"],
            "outgroup_conflict": conflict,
            "score_gap": score_gap,
            "ambiguous": ambiguous,
        }

    clean = _clean_outgroup_candidate(Phylo_t2, dynamic_basal_set)
    if small:
        # 2-3 genes: root on the outgroup when present (the shortcut ignored it before)
        if clean is not None:
            return _write_root(clean, "outgroup")
        return _write_unscored(unscored_tree)
    if clean is not None and (ebc_model is None or outgroup["layer"] in (1, "manual")):
        return _write_root(clean, "outgroup")
    if ebc_model is not None:
        graph = rooter_ebc.GeneGraph.from_tree(_unroot_keep_lengths(Phylo_t2))
        side, margin, n_tied = rooter_ebc.best_branch(graph, ebc_model["index"], ebc_model, new_name_to_gene)
        gap = "NA" if np.isnan(margin) else round(margin, 6)
        return _write_root(_split_candidate(Phylo_t2, frozenset(side)), "ebc", gap, int(n_tied > 1))
    ruled = outgroup_rule_root(Phylo_t2, dynamic_basal_set, renamed_species_tree, new_name_to_gene)
    if ruled is not None:
        gap = "NA" if np.isnan(ruled["gap"]) else ruled["gap"]
        return _write_root(ruled["candidate"], "outgroup_rule", gap, int(ruled["n_tied"] > 1))
    lowest = _min_duplication_loss_root(Phylo_t2, renamed_species_tree, new_name_to_gene)
    gap = "NA" if np.isnan(lowest["gap"]) else lowest["gap"]
    return _write_root(lowest["candidate"], "duplication_loss", gap, int(lowest["n_tied"] > 1))


def _canonical_child_order(tree: object, original: dict) -> None:
    """Order the children of every node by the smallest input gene name below them (in place).

    The written Newick string then depends only on the rooted tree and the input gene names, not on the
    child order of the input file or the imap line order.
    """
    smallest = {}
    for node in tree.traverse("postorder"):
        if node.is_leaf():
            smallest[node] = original.get(node.name, node.name)
        else:
            node.children.sort(key=lambda child: smallest[child])
            smallest[node] = smallest[node.children[0]]


_LEARNING_CONTEXT: dict = {}


def _init_learning_worker(gene_to_new_name, renamed_species_tree):
    _LEARNING_CONTEXT.clear()
    _LEARNING_CONTEXT.update(gene_to_new_name=gene_to_new_name,
                             index=rooter_ebc.SpeciesIndex(renamed_species_tree))


def _confident_record(tree_path):
    """``rooter_ebc.confident_record`` of one input tree (internal names), or ``None``."""
    context = _LEARNING_CONTEXT
    tree = _suppress_unary_nodes(read_phylo_tree(tree_path))
    renamed = rename_input_tre(_unroot_keep_lengths(tree), context["gene_to_new_name"])
    if len(get_species_set(renamed)) == 1 or len(get_species_list(renamed)) <= 3:
        return None
    if not set(get_species_list(renamed)) <= set(context["index"].bit):
        return None
    return rooter_ebc.confident_record(rooter_ebc.GeneGraph.from_tree(renamed), context["index"])


def _learning_counts_task(item):
    """``(counts at the confident branch, has a training example)`` of one tree, or ``None``."""
    _tree_id, tree_path = item
    try:
        record = _confident_record(tree_path)
    except Exception:
        return None          # the rooting pass reports and skips the tree
    return None if record is None else (record[0], record[1] is not None)


def _learning_example_task(item):
    """Training-example features of one confident tree under the rates of the other half of the run."""
    _tree_id, tree_path, rates = item
    _counts, example = _confident_record(tree_path)
    return rooter_ebc.example_features(example, _LEARNING_CONTEXT["index"], rates)


def learn_ebc_model(tree_dict: dict, gene_to_new_name: dict, renamed_species_tree: object, threads: int = 1):
    """EBc model of one run, or ``None`` (then the earlier rooting rules are used).

    Trees are taken in sorted tree-ID order (the result does not depend on the input order or on
    ``threads``). Pass 1: reconciliation counts of the confident trees -> rates (all trees, and each half:
    even / odd rank). Pass 2: features of the training examples of each half under the rates of the other
    half -> weights (``rooter_ebc.fit_weights``).
    """
    if len(renamed_species_tree.children) != 2:
        logger.info("EBc not used: the species tree root is not binary; trees are rooted by the outgroup rules.")
        return None
    items = sorted(tree_dict.items())
    init = dict(initializer=_init_learning_worker, initargs=(gene_to_new_name, renamed_species_tree))
    found = [(item, r) for item, r in zip(items, map_ordered(_learning_counts_task, items, threads=threads, **init))
             if r is not None]
    if len(found) < rooter_ebc.MIN_CONFIDENT_TREES:
        logger.warning(
            "EBc not used: only %d gene tree(s) span the species-tree root with a clean root branch (fewer than %d); "
            "trees are rooted by the outgroup rules and the fewest duplications x 2 + losses.",
            len(found), rooter_ebc.MIN_CONFIDENT_TREES)
        return None
    index = rooter_ebc.SpeciesIndex(renamed_species_tree)
    rates = rooter_ebc.estimate_rates([r[0] for _item, r in found], index.n)
    halves = [rooter_ebc.estimate_rates([r[0] for _item, r in found[h::2]], index.n) for h in (0, 1)]
    jobs = [(item[0], item[1], halves[1 - rank % 2]) for rank, (item, r) in enumerate(found) if r[1]]
    features = list(map_ordered(_learning_example_task, jobs, threads=threads, **init))
    weights = rooter_ebc.fit_weights(features)
    logger.info("EBc learned from %d gene trees (%d training examples): weight reconciliation %.4g, clock %.4g.",
                len(found), len(features), weights[0], weights[1])
    return {"rates": rates, "weights": weights, "index": index, "n_confident": len(found),
            "n_examples": len(features)}


def _warn_polytomies(tree_dict: dict) -> list:
    """Warn about trees with polytomies; returns their IDs.

    A polytomy is a non-root node with more than two children, or a root with
    more than three (a root trifurcation is the usual unrooted form).
    Unreadable trees are left to the per-tree skip.
    """
    polytomies = []
    for tree_id, tree_path in tree_dict.items():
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
    if polytomies:
        logger.warning(
            "%d gene tree(s) contain polytomies (first: %s): a polytomy left in the rooted tree is resolved "
            "arbitrarily in the written tree (inserted splits: support 0, length 0).",
            len(polytomies), ", ".join(polytomies[:5]),
        )
    return polytomies


_ROOTING_CONTEXT: dict = {}


def _init_rooting_worker(gene_to_new_name, new_name_to_gene, renamed_species_tree, dir_path,
                         manual_outgroup=None, species_names=None, ebc_model=None):
    """Store what every tree needs; runs once per worker process."""
    _ROOTING_CONTEXT.clear()
    _ROOTING_CONTEXT.update(
        gene_to_new_name=gene_to_new_name,
        new_name_to_gene=new_name_to_gene,
        renamed_species_tree=renamed_species_tree,
        dir_path=dir_path,
        manual_outgroup=manual_outgroup,
        species_names=species_names,
        ebc_model=ebc_model,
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
            context["dir_path"],
            manual_outgroup=context.get("manual_outgroup"),
            species_names=context.get("species_names"),
            ebc_model=context.get("ebc_model"),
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
    threads: int = 1,
    manual_outgroup=None,
    species_names=None,
) -> None:
    """Root gene trees (see the module docstring and ``root_one_tree``).

    First pass: the EBc model is learned from all trees (``learn_ebc_model``);
    second pass: every tree is rooted.

    Args:
        tree_dict (dict): Mapping from tree identifiers to tree file paths.
        gene_to_new_name (dict): Mapping from original gene IDs to renamed IDs.
        new_name_to_gene (dict): Mapping from renamed IDs to original IDs.
        renamed_species_tree (object): Species tree with renamed taxa.
        threads (int): Number of worker processes. Each tree is rooted
            independently and results are collected in input order, so the
            output does not depend on this value.
        manual_outgroup (set, optional): outgroup species (renamed IDs) from
            ``--outgroup``; a tree without any of them uses its dynamic
            outgroup layer.
        species_names (dict, optional): renamed species ID -> species name,
            for the ``outgroup_species`` column of ``stat_matrix.csv``, which
            has exactly one row per input tree.

    Writes the rooted trees, ``root_basis.tsv`` (one row per input tree) and
    ``stat_matrix.csv``.

    Assumptions:
        Input trees are readable Newick files and species labels are consistent.
    """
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

    _warn_polytomies(tree_dict)
    ebc_model = learn_ebc_model(tree_dict, gene_to_new_name, renamed_species_tree, threads)

    try:
        results = map_ordered(
            _root_tree_task,
            list(tree_dict.items()),
            threads=threads,
            initializer=_init_rooting_worker,
            initargs=(gene_to_new_name, new_name_to_gene, renamed_species_tree, dir_path,
                      manual_outgroup, species_names, ebc_model),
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
                basis = record.get("root_basis") or "unscored"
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

        with open(os.path.join(dir_path, "root_basis.tsv"), "w") as handle:
            handle.write("tree_id\troot_basis\toutgroup_layer\toutgroup_source\toutgroup_conflict\n")
            for row in basis_rows:
                handle.write("\t".join(str(x) for x in row) + "\n")
        counts = {b: sum(1 for row in basis_rows if row[1] == b)
                  for b in ("outgroup", "ebc", "outgroup_rule", "duplication_loss", "unscored", "skipped")}
        logger.info(
            "Root basis: outgroup %d, ebc %d, outgroup_rule %d, duplication_loss %d, unscored %d, skipped %d "
            "(root_basis.tsv)",
            counts["outgroup"], counts["ebc"], counts["outgroup_rule"], counts["duplication_loss"],
            counts["unscored"], counts["skipped"],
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
            stat_df = stat_df.sort_values(by="tree_id", kind="stable").reindex(columns=["Tree"] + STAT_MATRIX_ROOT_COLUMNS)
            stat_df.to_csv(os.path.join(dir_path, "stat_matrix.csv"), index=False)  # save to dir_path not CWD

    finally:
        pbar.close()
