"""
Ortholog retrieval and single-copy tree extraction for PhyloTracer analyses.

This module identifies offcut paralogous clades, separates ortholog groups,
extracts single-copy subtrees, and writes summary tables for downstream use.
"""

from __future__ import annotations

import copy as _copy_module
import logging
import re
import math
import hashlib
import os
import sqlite3
import types
from collections import defaultdict, deque
from pathlib import Path

from phylotracer.input_checks import InputError, record_skipped_tree
from phylotracer import (
    is_rooted,
    read_phylo_tree,
    rename_input_tre,
    root_tre_with_midpoint_outgroup,
    serialize_tree_by_input_branch_length_style,
)

logger = logging.getLogger(__name__)

# ======================================================
# Section 1: Identifier and Tree Preparation Utilities
# ======================================================


def rename_len_dic(len_dic: dict, gene2new_named_gene_dic: dict) -> dict:
    """
    Rename length dictionary keys using the renamed gene mapping.

    Parameters
    ----------
    len_dic : dict
        Mapping from original gene identifiers to sequence lengths.
    gene2new_named_gene_dic : dict
        Mapping from original gene identifiers to renamed identifiers.

    Returns
    -------
    dict
        Mapping from renamed identifiers to sequence lengths.

    Assumptions
    -----------
    Only genes present in ``gene2new_named_gene_dic`` are retained.
    """
    # Mapping files are read as text; lengths are compared as numbers.
    return {
        gene2new_named_gene_dic[key]: float(value)
        for key, value in len_dic.items()
        if key in gene2new_named_gene_dic.keys()
    }


def count_sps_num(ev_seqs: set) -> int:
    """
    Count unique species represented by gene identifiers.

    Parameters
    ----------
    ev_seqs : set
        Set of gene identifiers.

    Returns
    -------
    int
        Number of unique species inferred from gene prefixes.

    Assumptions
    -----------
    Species codes are encoded in the first three characters of gene names.
    """
    sps_set = {gene[0:3] for gene in ev_seqs}
    return len(sps_set)


def extract_tree(ev_seqs: set, Phylo_t: object) -> object:
    """
    Prune a tree to retain only a specified gene set.

    Parameters
    ----------
    ev_seqs : set
        Set of gene identifiers to retain.
    Phylo_t : object
        ETE tree object to be pruned.

    Returns
    -------
    object
        Pruned tree containing only the specified genes.

    Assumptions
    -----------
    All identifiers in ``ev_seqs`` exist in the tree leaves.
    """
    Phylo_t.prune(ev_seqs, preserve_branch_length=True)
    return Phylo_t


_SHARED_ATTRIBUTE_TYPES = (str, int, float, bool, type(None), types.FunctionType)


def _copy_node_attributes(node: object) -> object:
    """Return a detached node whose attributes equal those of a pickle copy of ``node``.

    Children and parent links are left empty. Immutable values and functions are
    shared (pickle keeps the same values and refers to functions by name); a set
    of strings (the ``features`` set) is copied as a new set; any other
    attribute value is deep-copied.
    """
    new_node = object.__new__(node.__class__)
    attributes = {}
    for key, value in node.__dict__.items():
        if key == "_children":
            attributes[key] = []
        elif key == "_up":
            attributes[key] = None
        elif isinstance(value, _SHARED_ATTRIBUTE_TYPES):
            attributes[key] = value
        elif type(value) is set and all(type(item) is str for item in value):
            attributes[key] = set(value)
        else:
            attributes[key] = _copy_module.deepcopy(value)
    new_node.__dict__.update(attributes)
    return new_node


class _PruneSource:
    """A tree that is pruned many times without being changed.

    ``pruned_copy(names)`` returns the same tree as
    ``extract_tree(names, tree.copy())`` (ete3 ``prune`` with
    ``preserve_branch_length=True`` on a pickle copy): same topology, child
    order, names, supports, features and floating-point branch lengths. It
    copies only the kept nodes instead of the whole tree, so a small ortholog
    group costs time in proportion to its ancestors, not to the tree size.

    The fast path holds when every requested name occurs on exactly one node of
    the tree, that node is a leaf, and at least two distinct names are given.
    Otherwise (names missing or repeated, internal nodes requested, a single
    name) the ete3 path itself runs, so errors and edge cases are unchanged.

    Why the result is the same: ete3 keeps the root, the requested leaves, and
    for every set of >= 2 requested leaves the deepest node whose path set is
    exactly that set; the set of all requested leaves contains the root, so the
    common ancestor below the root is not kept. For leaves only, the kept
    internal nodes are therefore the nodes below that common ancestor with
    requested leaves under >= 2 children. ete3 then deletes all other nodes in
    postorder: a deleted node with one remaining child adds its length to that
    child, one with >= 2 adds its length to its parent, one with none changes
    nothing; the children of a deleted node are appended to its parent's
    children. Only nodes on a path from a requested leaf to the root can carry
    kept nodes, so the deletion is replayed on those nodes alone, in the same
    order and with the same additions.
    """

    _AMBIGUOUS = object()

    def __init__(self, tree: object):
        self.tree = tree
        self._name_to_node = None

    def _index(self) -> dict:
        if self._name_to_node is None:
            index = {}
            for node in self.tree.traverse():
                name = node.name
                index[name] = self._AMBIGUOUS if name in index else node
            self._name_to_node = index
        return self._name_to_node

    def unique_nodes(self, names) -> list | None:
        """Nodes of >= 2 distinct names that each name exactly one node, else None."""
        index = self._index()
        nodes = []
        for name in dict.fromkeys(names):
            node = index.get(name) if isinstance(name, str) else None
            if node is None or node is self._AMBIGUOUS:
                return None
            nodes.append(node)
        return nodes if len(nodes) >= 2 else None

    def pruned_copy(self, names) -> object:
        tree = self.tree
        names = list(names)
        unique_names = set(names)
        index = self._index()
        seeds = []
        fast = tree.up is None and len(unique_names) >= 2
        if fast:
            for name in unique_names:
                node = index.get(name) if isinstance(name, str) else None
                if node is None or node is self._AMBIGUOUS or node.children:
                    fast = False
                    break
                seeds.append(node)
        if not fast:
            return extract_tree(names, tree.copy())
        return self._replay_prune(seeds)

    def _replay_prune(self, seeds: list) -> object:
        root = self.tree
        # Nodes on the paths from the requested leaves to the root.
        on_path = set()
        for seed in seeds:
            node = seed
            while node is not None and node not in on_path:
                on_path.add(node)
                node = node.up
        # Postorder of the on-path nodes (children in their original order).
        postorder = []
        stack = [(root, False)]
        while stack:
            node, expanded = stack.pop()
            if expanded:
                postorder.append(node)
                continue
            stack.append((node, True))
            for child in reversed(node.children):
                if child in on_path:
                    stack.append((child, False))
        seed_set = set(seeds)
        total = len(seed_set)
        n_seeds = {}
        n_seed_children = {}
        for node in postorder:
            if node in seed_set:
                n_seeds[node] = 1
                continue
            count = 0
            branches = 0
            for child in node.children:
                child_count = n_seeds.get(child, 0)
                if child_count:
                    count += child_count
                    branches += 1
            n_seeds[node] = count
            n_seed_children[node] = branches
        keep = set(seed_set)
        keep.add(root)
        for node, branches in n_seed_children.items():
            # The common ancestor of all requested leaves shares its leaf set
            # with the root, which is kept instead.
            if branches >= 2 and n_seeds[node] < total:
                keep.add(node)
        # Replay ete3's postorder deletion on the on-path nodes.
        dist = {}
        current_children = {}
        for node in postorder:
            kept_children = []
            moved_children = []
            for child in node.children:
                if child not in on_path:
                    continue
                if child in keep:
                    kept_children.append(child)
                else:
                    moved_children.extend(current_children.pop(child))
            children = kept_children + moved_children
            current_children[node] = children
            if node in keep:
                continue
            node_dist = dist.get(node, node.dist)
            if len(children) == 1:
                only_child = children[0]
                dist[only_child] = dist.get(only_child, only_child.dist) + node_dist
            elif len(children) > 1:
                parent = node.up
                dist[parent] = dist.get(parent, parent.dist) + node_dist
        # Build the copy from the kept nodes.
        new_nodes = {}
        for node in postorder:
            if node not in keep:
                continue
            new_node = _copy_node_attributes(node)
            if node in dist:
                new_node.dist = dist[node]
            for child in current_children[node]:
                new_child = new_nodes[child]
                new_node.children.append(new_child)
                new_child.up = new_node
            new_nodes[node] = new_node
        return new_nodes[root]


def _find_tre_dup_pairs(tree: object) -> tuple:
    """Same result as ``phylotracer.find_tre_dup`` in less time.

    ``find_tre_dup`` calls ete3 ``get_descendant_evol_events`` (species
    overlap, threshold 0), which for every internal node collects the leaves
    and species of both children and the species of the smaller root side, and
    keeps the duplications. Here the species sets are built once from the
    leaves up, and leaf names are collected only for duplication nodes.
    Events come in the same order (breadth-first from the root); each event
    string holds the same two gene sets, joined as ete3's sets are. The trees
    are not annotated with ete3's ``evoltype`` feature (Ortho_Retriever does
    not read or write it). Errors match ete3: a root without exactly two
    children, a node with more than two children, a node with one child.
    """
    if not hasattr(tree, "get_descendant_evol_events"):
        raise ValueError("Tree does not support reconciliation events")
    root = tree.get_tree_root()
    if len(root.children) != 2:
        raise TypeError("Tree is not rooted")
    leaves = set(tree.get_leaf_names())

    order = []
    queue = deque([root])
    while queue:
        node = queue.popleft()
        order.append(node)
        children = node.children
        queue.extend(children)
        if len(children) > 2:
            raise TypeError("nodes are expected to have two childs.")
        if len(children) == 1:
            raise IndexError("list index out of range")
    # The traversal starts at the tree root, as ete3 does.
    species = {}
    for node in reversed(order):
        if node.children:
            left, right = node.children
            species[node] = species[left] | species[right]
        else:
            species[node] = frozenset((node.species,))

    def leaf_names(node):
        names = []
        stack = [node]
        while stack:
            current = stack.pop()
            if current.children:
                stack.extend(current.children)
            else:
                names.append(current.name)
        return set(names)

    pairs = []
    for node in order:
        if not node.children:
            continue
        left, right = node.children
        if species[left] & species[right]:
            pairs.append(",".join(leaf_names(left)) + "<=>" + ",".join(leaf_names(right)))
    return pairs, leaves


# ======================================================
# Section 2: Offcut Detection and Splitting
# ======================================================


def offcut_tre(Phylo_t: object, renamed_len_dic: dict, renamed2gene: dict | None = None) -> list:
    """
    Identify offcut gene sets based on duplication structure and lengths.

    Parameters
    ----------
    Phylo_t : object
        ETE tree object representing a gene family.
    renamed_len_dic : dict
        Mapping from renamed gene identifiers to sequence lengths.
    renamed2gene : dict, optional
        Mapping from renamed identifiers to the input gene names. When both
        sides of a duplication tie (same species count, gene count and mean
        length), the side holding the alphabetically first input gene name is
        kept, so the result does not depend on the child order of the Newick
        file (before 52_external_review_fixes the first-written side was kept).

    Returns
    -------
    list
        Tuple of (principal_gene_set, filtered_offcut_sets).

    Assumptions
    -----------
    Duplication structures are encoded in ``find_tre_dup`` output.
    """
    tre_ParaL, GF_leaves_S = _find_tre_dup_pairs(Phylo_t)
    offcut_ev_seqs_L0 = []
    for ev_seqs in tre_ParaL:
        fd = ev_seqs.strip().split("<=>")
        if len(fd) != 2:  # guard against malformed input without <=> separator
            continue
        ev_seqs1, ev_seqs2 = set(fd[0].split(",")), set(fd[1].split(","))
        if None in ev_seqs1 or None in ev_seqs2:
            continue
        sps_num1 = count_sps_num(ev_seqs1)
        seq_num1 = len(ev_seqs1)
        sps_num2 = count_sps_num(ev_seqs2)
        seq_num2 = len(ev_seqs2)
        if sps_num1 == sps_num2:
            if seq_num1 > seq_num2:
                offcut_ev_seqs_L0.append(ev_seqs2)
            elif seq_num1 < seq_num2:
                offcut_ev_seqs_L0.append(ev_seqs1)
            elif seq_num1 == seq_num2:
                if renamed_len_dic:
                    ev_seqs1_avg_len = (
                        sum(
                            [
                                renamed_len_dic.get(Gene, 0)
                                for Gene in ev_seqs1
                                if Gene is not None
                            ]
                        )
                        / sps_num1
                        if sps_num1
                        else 0
                    )
                    ev_seqs2_avg_len = (
                        sum(
                            [
                                renamed_len_dic.get(Gene, 0)
                                for Gene in ev_seqs2
                                if Gene is not None
                            ]
                        )
                        / sps_num2
                        if sps_num2
                        else 0
                    )
                else:
                    ev_seqs1_avg_len = 0
                    ev_seqs2_avg_len = 0
                if ev_seqs1_avg_len == ev_seqs2_avg_len:
                    names = renamed2gene or {}
                    first1 = min(names.get(gene, gene) for gene in ev_seqs1)
                    first2 = min(names.get(gene, gene) for gene in ev_seqs2)
                    offcut_ev_seqs_L0.append(ev_seqs2 if first1 < first2 else ev_seqs1)
                elif ev_seqs1_avg_len > ev_seqs2_avg_len:
                    offcut_ev_seqs_L0.append(ev_seqs2)
                else:
                    offcut_ev_seqs_L0.append(ev_seqs1)
        else:
            if sps_num1 > sps_num2:
                offcut_ev_seqs_L0.append(ev_seqs2)
            else:
                offcut_ev_seqs_L0.append(ev_seqs1)
    offcut_Gene_S = set()
    for ev_seqs in offcut_ev_seqs_L0:
        offcut_Gene_S = offcut_Gene_S | ev_seqs
    principal_gene_S = GF_leaves_S - offcut_Gene_S
    filtered_offcut_ev_seqs_L0 = []
    for ev_seqs in offcut_ev_seqs_L0:
        sps_num = count_sps_num(ev_seqs)
        if sps_num >= 2:
            filtered_offcut_ev_seqs_L0.append(ev_seqs)
    filtered_offcut_ev_seqs_L0 = rm_dup(filtered_offcut_ev_seqs_L0)
    return principal_gene_S, filtered_offcut_ev_seqs_L0


def rm_dup(paralogs_L):
    """
    Remove redundant paralog sets that are subsets of others.

    Parameters
    ----------
    paralogs_L : list
        List of paralogous gene sets.

    Returns
    -------
    list
        Deduplicated list of paralog sets.

    Assumptions
    -----------
    Gene sets are represented as Python sets.
    """
    result = []
    for i, ev_seqs1 in enumerate(paralogs_L):
        is_proper_subset = False
        for j, ev_seqs2 in enumerate(paralogs_L):
            if i != j and ev_seqs1 < ev_seqs2:
                is_proper_subset = True
                break
        if not is_proper_subset:
            result.append(ev_seqs1)
    return result


def split_offcut_ev_seqs(offcut_ev_seqs_L0: list) -> list:
    """
    Split offcut sets into ortholog and paralog collections.

    Parameters
    ----------
    offcut_ev_seqs_L0 : list
        List of offcut gene sets.

    Returns
    -------
    list
        Tuple of (ortholog_sets, paralog_sets).

    Assumptions
    -----------
    Species counts distinguish orthologs from paralogs.
    """
    othologs_L = []
    paralogs_L = []
    for ev_seqs in offcut_ev_seqs_L0:
        sps_num, seq_num = count_sps_num(ev_seqs), len(ev_seqs)
        if sps_num >= 2:
            if seq_num > sps_num:
                paralogs_L.append(ev_seqs)
            else:
                othologs_L.append(ev_seqs)
    paralogs_L = rm_dup(paralogs_L)
    return othologs_L, paralogs_L


def iterator(
    offcut_ev_seqs_L0: list,
    Phylo_t: object,
    new_named_gene2gene_dic: dict,
    minor_othologs_L: list,
    tre_path: str,
    renamed_len_dic: dict,
    renamed_tree_source: _PruneSource | None = None,
    renamed2gene: dict | None = None,
) -> list:
    """
    Recursively extract ortholog sets from offcut paralogs.

    Parameters
    ----------
    offcut_ev_seqs_L0 : list
        List of offcut gene sets.
    Phylo_t : object
        ETE tree object for the gene family.
    new_named_gene2gene_dic : dict
        Mapping from renamed identifiers to original gene identifiers.
    minor_othologs_L : list
        Accumulator list of minor ortholog sets.
    tre_path : str
        Path to the gene tree file.
    renamed_len_dic : dict
        Mapping from renamed gene identifiers to sequence lengths.
    renamed_tree_source : _PruneSource, optional
        The rooted, renamed gene tree of ``tre_path``. Each paralog set is cut
        from a pruned copy of it. If omitted, the tree is read from
        ``tre_path``, rooted and renamed once.
    renamed2gene : dict, optional
        Renamed identifier -> input gene name, for ties (see ``offcut_tre``).

    Returns
    -------
    list
        Updated list of minor ortholog sets.

    Assumptions
    -----------
    Recursive pruning terminates when no paralogs remain.
    """
    othologs_L, paralogs_L = split_offcut_ev_seqs(offcut_ev_seqs_L0)
    minor_othologs_L += othologs_L
    if paralogs_L != []:
        if renamed_tree_source is None:
            renamed_tree_source = _PruneSource(
                rename_input_tre(_read_rooted_tree(tre_path), new_named_gene2gene_dic)
            )
        for i, ev_seqs in enumerate(paralogs_L):
            Phylo_t = renamed_tree_source.pruned_copy(ev_seqs)
            principal_gene_S, offcut_ev_seqs_L0 = offcut_tre(Phylo_t, renamed_len_dic, renamed2gene)
            minor_othologs_L.append(principal_gene_S)
            iterator(
                offcut_ev_seqs_L0,
                Phylo_t,
                new_named_gene2gene_dic,
                minor_othologs_L,
                tre_path,
                renamed_len_dic,
                renamed_tree_source,
                renamed2gene,
            )
    return minor_othologs_L


def _suppress_unary_nodes(tree: object) -> object:
    """Remove nodes with a single child, as Phylo_Rooter's output does; return the root.

    The child takes the node's place among its parent's children and its
    branch length grows by the node's (ete3 ``delete(preserve_branch_length=True)``,
    but without moving the child to the end). A root with a single child is
    replaced by that child. A tree without such nodes is returned unchanged.
    """
    for node in list(tree.traverse("postorder")):
        if len(node.children) != 1 or node.up is None:
            continue
        child, parent = node.children[0], node.up
        child.dist += node.dist
        siblings = parent.children
        siblings[next(i for i, n in enumerate(siblings) if n is node)] = child
        child.up = parent
        node.children = []
        node.up = None
    while len(tree.children) == 1:
        tree = tree.children[0]
        tree.up = None
        tree.dist = 0.0  # as the root of a parsed tree
    return tree


def _read_rooted_tree(tre_path: str) -> object:
    """Read a gene tree and midpoint-root it if its root is not binary."""
    tree = _suppress_unary_nodes(read_phylo_tree(tre_path))
    if is_rooted(tree):
        return tree
    return root_tre_with_midpoint_outgroup(tree)


# ======================================================
# Section 3: Ortholog Group Naming and Extraction
# ======================================================


def rename_OGs_tre_name(
    principal_gene_S: list,
    minor_othologs_L: list,
    tre_ID: str,
) -> list:
    """
    Assign ordered names to ortholog groups for output tracking.

    Parameters
    ----------
    principal_gene_S : list
        Main ortholog gene set.
    minor_othologs_L : list
        List of minor ortholog gene sets.
    tre_ID : str
        Tree identifier used as a prefix.

    Returns
    -------
    list
        List of (tree_name, gene_set) tuples.

    Assumptions
    -----------
    Ortholog group sizes determine output ordering.
    """
    OG_count = len(minor_othologs_L) + 1
    tre_name_L = ["T" + str(i + 1) for i in range(OG_count)]
    sps_num_L = [len(OG) for OG in minor_othologs_L]

    tre_name2sps_num_dict = dict(zip(tre_name_L, sps_num_L))
    tre_name2OG_dict = dict(zip(tre_name_L, minor_othologs_L))
    orderd_OG_sps_num_L = sorted(
        tre_name2sps_num_dict.items(),
        key=lambda x: x[1],
        reverse=True,
    )

    ordered_name_OG_L = []
    ordered_name_OG_L.append(
        (str(tre_ID) + "_" + tre_name_L[0] + "_" + str(len(principal_gene_S)), principal_gene_S)
    )
    index = 0
    for name, count in orderd_OG_sps_num_L:
        index += 1
        ordered_name_OG_L.append(
            (str(tre_ID) + "_" + tre_name_L[index] + "_" + str(count), tre_name2OG_dict[name])
        )
    return ordered_name_OG_L


def get_single_copy_trees(
    Phylo_t1: object,
    renamed_len_dic: dict,
    gene2new_named_gene_dic: dict,
    new_named_gene2gene_dic: dict,
    tre_path: str,
    tre_ID: str,
    rooted_tree: object | None = None,
) -> list:
    """
    Extract single-copy ortholog subtrees from a gene family tree.

    Parameters
    ----------
    Phylo_t1 : object
        Gene family tree object.
    renamed_len_dic : dict
        Mapping from renamed gene identifiers to sequence lengths.
    gene2new_named_gene_dic : dict
        Mapping from original gene identifiers to renamed identifiers.
    new_named_gene2gene_dic : dict
        Mapping from renamed identifiers to original gene identifiers.
    tre_path : str
        Path to the gene tree file.
    tre_ID : str
        Tree identifier used in output naming.
    rooted_tree : object, optional
        The gene tree of ``tre_path`` as read and rooted (original gene IDs).
        It is not changed; every subtree is a pruned copy of it. If omitted,
        the tree is read from ``tre_path`` and rooted once.

    Returns
    -------
    list
        List of (tree_name, subtree_object) tuples.

    Assumptions
    -----------
    Input tree identifiers are consistent across mapping dictionaries.
    """
    trees = []
    principal_gene_S, filtered_offcut_ev_seqs_L0 = offcut_tre(Phylo_t1, renamed_len_dic, new_named_gene2gene_dic)
    rooted_source = _PruneSource(rooted_tree) if rooted_tree is not None else None
    renamed_source = None
    if rooted_source is not None:
        renamed_source = _PruneSource(rename_input_tre(rooted_tree, gene2new_named_gene_dic))
    minor_othologs_L = []
    minor_othologs_L = iterator(
        filtered_offcut_ev_seqs_L0,
        Phylo_t1,
        gene2new_named_gene_dic,
        minor_othologs_L,
        tre_path,
        renamed_len_dic,
        renamed_source,
        new_named_gene2gene_dic,
    )
    ordered_name_OG_L = rename_OGs_tre_name(principal_gene_S, minor_othologs_L, tre_ID)
    for tre_name, OG_S in ordered_name_OG_L:
        OG_L = [new_named_gene2gene_dic.get(OG, None) for OG in OG_S]
        if None in OG_L:
            continue
        if len({gene.split("_")[0] for gene in OG_S}) < 2:
            continue  # one species only: no orthologous relationship to report
        if rooted_source is None:
            rooted_source = _PruneSource(_read_rooted_tree(tre_path))
        Phylo_t_OG_L = rooted_source.pruned_copy(OG_L)
        trees.append((tre_name, Phylo_t_OG_L))
    return trees


#: Start of an MCScanX ``.collinearity`` anchor line: ``  0-  0:`` (block-anchor number).
_MCSCANX_ANCHOR_PREFIX = re.compile(r"^\d+-\s*\d+:\s+")


def _is_number(text: str) -> bool:
    try:
        float(text)
    except ValueError:
        return False
    return True


def _warn_if_no_tree_gene(path, n_pairs: int, has_tree_gene: bool) -> None:
    """Warn when a synteny file holds pairs but none of its genes is a gene of the input trees."""
    if n_pairs and not has_tree_gene:
        logger.warning(
            "--input_synteny_blocks: %s has %d gene pairs, but none of its genes is in --input_imap "
            "(the genes of the gene trees), so it supports no pair of the trees; check the gene IDs "
            "and the columns (gene1 gene2 [score]).", path, n_pairs,
        )


def _iter_synteny_pairs(synteny_blocks_path: str, option: str = "--input_synteny_blocks"):
    """Yield explicit anchor pairs in file order.

    Accepted lines: ``gene1 gene2 [score]`` (two-column pairs, JCVI ``.anchors``),
    WGDI rows ``gene1 n gene2 ...`` (column 2 an integer and column 3 not a
    number; ``101 205 0.9`` is the pair 101-205 with score 0.9), and MCScanX ``.collinearity`` rows
    ``N-  M:  gene1  gene2  evalue`` (the block-anchor number is dropped); lines
    starting with ``#`` are skipped. A line with one column or a score that is
    not a finite nonnegative number stops the run (``InputError`` naming
    ``option``, the file and line). A pair (in either order) listed again with
    another score gives a warning and the last score is used; it affects only
    the reported mean anchor score, not filtering.
    """
    seen = {}
    with open(synteny_blocks_path, "r", encoding="utf-8-sig") as handle:
        for line_number, raw_line in enumerate(handle, 1):
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            line = _MCSCANX_ANCHOR_PREFIX.sub("", line, count=1)
            where = f"{option}: {synteny_blocks_path}, line {line_number}"

            parts = line.split()
            if len(parts) < 2:
                raise InputError(f"{where}: expected a gene pair (gene1 gene2 [score]), found {line[:80]!r}")
            gene1 = parts[0]
            gene2 = parts[1]
            score = 1.0

            if len(parts) >= 3 and parts[1].lstrip("-").isdigit() and not _is_number(parts[2]):
                gene2 = parts[2]  # WGDI row: gene1 order1 gene2 order2 ...
            elif len(parts) >= 3:
                try:
                    score = float(parts[2])
                except ValueError:
                    raise InputError(f"{where}: the anchor score is not a number: {line[:80]!r}") from None
                if not math.isfinite(score) or score < 0:
                    raise InputError(f"{where}: the anchor score must be finite and nonnegative: {line[:80]!r}")

            if gene1 != gene2:
                pair = (gene1, gene2) if gene1 < gene2 else (gene2, gene1)
                if pair in seen and seen[pair][0] != score:
                    logger.warning(
                        "%s: %s: the pair %s %s has score %g on line %d and %g on line %d; "
                        "the last one is used (it affects only mean_matched_anchor_score)",
                        option, synteny_blocks_path, gene1, gene2,
                        seen[pair][0], seen[pair][1], score, line_number,
                    )
                seen[pair] = (score, line_number)
                yield gene1, gene2, score


def parse_synteny_blocks(synteny_blocks_path: str) -> dict[str, dict[str, float]]:
    """
    Parse explicit anchor pairs and their raw scores.

    Parameters
    ----------
    synteny_blocks_path : str
        Path to a raw block file where ``#`` starts a new block and each
        non-comment line stores a gene pair.

    Returns
    -------
    dict
        Mapping from each gene to partner genes and raw anchor scores. Pairs
        are stored in both directions; a pair listed twice keeps its last score (with a warning).

    Assumptions
    -----------
    Each non-comment line contains either:
    1. a simplified two-column gene pair, or
    2. a WGDI-style row where the first and third columns are gene IDs.
    """
    gene_to_partners = defaultdict(dict)
    for gene1, gene2, score in _iter_synteny_pairs(synteny_blocks_path):
        gene_to_partners[gene1][gene2] = score
        gene_to_partners[gene2][gene1] = score

    return dict(gene_to_partners)


class SyntenySource:
    """Read one synteny file or index species-pair ``*.anchors`` files on demand."""

    def __init__(self, path: str, gene_to_species: dict[str, str]):
        source = Path(path)
        self.files_by_species_pair = {}
        self.covered_species_pairs = set()
        self._indexed = {}
        self._db = None
        self._single_scores = None
        self._tree_genes = gene_to_species

        code_to_species = {}
        ambiguous_codes = set()
        for gene, species in gene_to_species.items():
            if "_" in gene:
                code = gene.split("_", 1)[0]
                if code in ambiguous_codes:
                    continue
                if code in code_to_species and code_to_species[code] != species:
                    ambiguous_codes.add(code)
                    del code_to_species[code]
                else:
                    code_to_species[code] = species

        if source.is_dir():
            files = sorted(source.glob("*.anchors"))
            if not files:
                raise ValueError(f"No *.anchors files found in {source}")
            for file_path in files:
                tokens = file_path.stem.split(".")
                if len(tokens) != 2:
                    raise ValueError(f"Expected SpeciesA.SpeciesB.anchors: {file_path}")
                species_pair = tuple(sorted(code_to_species.get(token, token) for token in tokens))
                if species_pair in self.files_by_species_pair:
                    raise ValueError(f"Duplicate anchors files for species pair {species_pair}")
                self.files_by_species_pair[species_pair] = file_path
                self.covered_species_pairs.add(species_pair)
            cache_root = Path(os.environ.get("XDG_CACHE_HOME", Path.home() / ".cache"))
            cache_dir = cache_root / "phylotracer" / "synteny"
            cache_dir.mkdir(parents=True, exist_ok=True)
            directory_hash = hashlib.sha256(str(source.resolve()).encode("utf-8")).hexdigest()
            self._db = sqlite3.connect(cache_dir / f"{directory_hash}.sqlite3", timeout=60)
            self._db.execute("PRAGMA journal_mode=WAL")
            self._db.execute("PRAGMA synchronous=NORMAL")
            self._db.execute(
                "CREATE TABLE IF NOT EXISTS files ("
                "id INTEGER PRIMARY KEY, filename TEXT UNIQUE NOT NULL, "
                "size INTEGER NOT NULL, mtime_ns INTEGER NOT NULL, has_pairs INTEGER NOT NULL)"
            )
            self._db.execute(
                "CREATE TABLE IF NOT EXISTS pairs ("
                "file_id INTEGER NOT NULL, gene1 TEXT NOT NULL, gene2 TEXT NOT NULL, "
                "score REAL NOT NULL, PRIMARY KEY (file_id, gene1, gene2)) WITHOUT ROWID"
            )
        else:
            self._single_scores = parse_synteny_blocks(str(source))
            _warn_if_no_tree_gene(
                source, sum(len(partners) for partners in self._single_scores.values()) // 2,
                any(gene in gene_to_species for gene in self._single_scores),
            )
            tokens = source.stem.split(".") if source.suffix == ".anchors" else []
            if len(tokens) == 2:
                self.covered_species_pairs.add(
                    tuple(sorted(code_to_species.get(token, token) for token in tokens))
                )
            else:
                for gene1, partners in self._single_scores.items():
                    species1 = gene_to_species.get(gene1)
                    if species1 is None:
                        continue
                    for gene2 in partners:
                        species2 = gene_to_species.get(gene2)
                        if species2 is not None and species1 != species2:
                            self.covered_species_pairs.add(tuple(sorted((species1, species2))))

    def _indexed_file(self, file_path: Path) -> tuple[int, bool]:
        """Index a file once per run and rebuild it if changed since a prior run."""
        filename = file_path.name
        if filename in self._indexed:
            return self._indexed[filename]
        stat = file_path.stat()
        row = self._db.execute(
            "SELECT id, size, mtime_ns, has_pairs FROM files WHERE filename = ?", (filename,)
        ).fetchone()
        if row and (row[1], row[2]) == (stat.st_size, stat.st_mtime_ns):
            result = (row[0], bool(row[3]))
            self._indexed[filename] = result
            return result

        with self._db:
            self._db.execute("BEGIN IMMEDIATE")
            row = self._db.execute(
                "SELECT id, size, mtime_ns, has_pairs FROM files WHERE filename = ?", (filename,)
            ).fetchone()
            if row and (row[1], row[2]) == (stat.st_size, stat.st_mtime_ns):
                result = (row[0], bool(row[3]))
                self._indexed[filename] = result
                return result
            if row:
                file_id = row[0]
                self._db.execute("DELETE FROM pairs WHERE file_id = ?", (file_id,))
            else:
                file_id = self._db.execute(
                    "INSERT INTO files (filename, size, mtime_ns, has_pairs) VALUES (?, ?, ?, 0)",
                    (filename, stat.st_size, stat.st_mtime_ns),
                ).lastrowid
            batch = []
            has_pairs = False
            n_pairs, has_tree_gene = 0, False
            for gene1, gene2, score in _iter_synteny_pairs(str(file_path)):
                has_pairs = True
                n_pairs += 1
                has_tree_gene = has_tree_gene or gene1 in self._tree_genes or gene2 in self._tree_genes
                batch.append((file_id, min(gene1, gene2), max(gene1, gene2), score))
                if len(batch) == 1000:
                    self._db.executemany(
                        "INSERT OR REPLACE INTO pairs VALUES (?, ?, ?, ?)", batch
                    )
                    batch.clear()
            if batch:
                self._db.executemany("INSERT OR REPLACE INTO pairs VALUES (?, ?, ?, ?)", batch)
            _warn_if_no_tree_gene(file_path, n_pairs, has_tree_gene)
            current_stat = file_path.stat()
            if (current_stat.st_size, current_stat.st_mtime_ns) != (stat.st_size, stat.st_mtime_ns):
                raise RuntimeError(f"Synteny file changed while being indexed: {file_path}")
            self._db.execute(
                "UPDATE files SET size = ?, mtime_ns = ?, has_pairs = ? WHERE id = ?",
                (stat.st_size, stat.st_mtime_ns, int(has_pairs), file_id),
            )
        result = (file_id, has_pairs)
        self._indexed[filename] = result
        return result

    def close(self):
        if self._db is not None:
            self._db.close()
            self._db = None

    def pair_score(self, gene1: str, gene2: str, species1: str, species2: str) -> tuple[bool, float | None]:
        """Return whether the species pair was assayed and its optional anchor score."""
        species_pair = tuple(sorted((species1, species2)))
        if species_pair not in self.covered_species_pairs:
            return False, None

        if self._single_scores is not None:
            scores = self._single_scores
            if not scores:
                return False, None
            return True, scores.get(gene1, {}).get(gene2)

        file_id, has_pairs = self._indexed_file(self.files_by_species_pair[species_pair])
        if not has_pairs:
            return False, None
        row = self._db.execute(
            "SELECT score FROM pairs WHERE file_id = ? AND gene1 = ? AND gene2 = ?",
            (file_id, min(gene1, gene2), max(gene1, gene2)),
        ).fetchone()
        return True, row[0] if row else None


def filter_trees_by_synteny(
    trees: list,
    gene_to_partners: SyntenySource | dict,
    gene_to_species: dict[str, str],
    synteny_threshold: float = 0.2,
) -> tuple[list, list]:
    """
    Filter candidate ortholog trees by raw synteny block support.

    Parameters
    ----------
    trees : list
        List of ``(tree_name, tree_object)`` tuples.
    gene_to_partners : SyntenySource or dict
        Synteny source or a direct gene-to-partner mapping.
    gene_to_species : dict
        Species mapping for every candidate gene. Each candidate must contain
        at most one gene per species.
    synteny_threshold : float
        Minimum matched fraction of all candidate cross-species pairs. A pair
        missing from the synteny data counts as unmatched.

    Returns
    -------
    tuple[list, list]
        Filtered trees and per-tree synteny report rows.

    Assumptions
    -----------
    A valid single-copy tree with n tips has n * (n - 1) / 2 pairs. The rate is
    ``matched_pairs / total_pairs``. Missing genes, pairs, or species-pair
    files never reduce the denominator. Raw anchor scores are reported only as
    a separate mean over matched pairs.
    """
    if not 0.0 <= synteny_threshold <= 1.0:
        raise ValueError("synteny_threshold must be between 0 and 1")

    filtered_trees = []
    report_rows = []

    for tree_name, phylo_tree in trees:
        leaf_names = [leaf.name for leaf in phylo_tree]
        if len(leaf_names) != len(set(leaf_names)):
            raise ValueError(f"Duplicate gene IDs in candidate tree {tree_name}")
        missing_species = [gene for gene in leaf_names if not gene_to_species.get(gene)]
        if missing_species:
            raise ValueError(
                f"Missing species mapping for candidate tree {tree_name}: "
                + ", ".join(missing_species)
            )
        species_names = [gene_to_species[gene] for gene in leaf_names]
        if len(species_names) != len(set(species_names)):
            raise ValueError(f"Candidate tree {tree_name} is not single-copy: duplicate species")
        total_pairs = len(leaf_names) * (len(leaf_names) - 1) // 2
        matched_pairs = 0
        pairs_without_synteny_data = 0
        total_score = 0.0
        for index, gene1 in enumerate(leaf_names):
            species1 = gene_to_species[gene1]
            for gene2 in leaf_names[index + 1:]:
                species2 = gene_to_species[gene2]
                if isinstance(gene_to_partners, SyntenySource):
                    covered, score = gene_to_partners.pair_score(
                        gene1, gene2, species1, species2
                    )
                    if not covered:
                        pairs_without_synteny_data += 1
                else:
                    partners = gene_to_partners.get(gene1, {})
                    reverse_partners = gene_to_partners.get(gene2, {})
                    score = (
                        partners.get(gene2) if isinstance(partners, dict)
                        else 1.0 if gene2 in partners else None
                    )
                    if score is None:
                        score = (
                            reverse_partners.get(gene1) if isinstance(reverse_partners, dict)
                            else 1.0 if gene1 in reverse_partners else None
                        )
                if score is not None:
                    matched_pairs += 1
                    total_score += score
        unmatched_pairs = total_pairs - matched_pairs
        synteny_rate = matched_pairs / total_pairs if total_pairs else 0.0
        avg_matched_score = total_score / matched_pairs if matched_pairs else 0.0
        passes = total_pairs > 0 and synteny_rate >= synteny_threshold
        if passes:
            filtered_trees.append((tree_name, phylo_tree))

        report_rows.append(
            (
                tree_name,
                str(len(leaf_names)),
                str(total_pairs),
                str(matched_pairs),
                str(unmatched_pairs),
                str(pairs_without_synteny_data),
                f"{synteny_rate:.6f}",
                f"{avg_matched_score:.2f}",
                f"{synteny_threshold:.4f}",
                "pass" if passes else "fail",
            )
        )

    return filtered_trees, report_rows


# ======================================================
# Section 4: Main Pipeline (Orchestration)
# ======================================================

TREE_NAME_PATTERN = re.compile(r"^(?P<gf_id>.+)_T\d+_\d+$")


def parse_original_tree_id(tree_name: str) -> str:
    """Extract the original gene-family ID from an Ortho_Retriever tree name."""
    match = TREE_NAME_PATTERN.match(tree_name.strip())
    if not match:
        raise ValueError(f"Cannot parse original tree ID from tree name: {tree_name}")
    return match.group("gf_id")


def choose_strict_single_copy_outgroup_genes(
    candidate_genes: list[str],
    gene_to_species: dict[str, str],
    ingroup_species: set[str],
) -> list[str]:
    """
    Keep only strict outgroup genes from species absent from the ingroup.

    A species is retained only when it contributes exactly one gene in the
    candidate sister clade. Multi-copy candidate species are rejected rather
    than collapsed to an arbitrary representative.
    """
    genes_by_species: dict[str, list[str]] = {}
    for gene in candidate_genes:
        species = gene_to_species.get(gene)
        if species is None or species in ingroup_species:
            continue
        genes_by_species.setdefault(species, []).append(gene)

    selected = []
    for species in sorted(genes_by_species):
        species_genes = genes_by_species[species]
        if len(species_genes) == 1:
            selected.append(species_genes[0])
    return sorted(selected)


def _largest_clade(nodes):
    """The node with the most leaves; a tie goes to the node holding the alphabetically last gene name.

    For two single genes this is the rule of earlier releases (the larger name); for clades the
    tie used to go to the first-written child (internal nodes have no name), so the result
    depended on the Newick child order (52_external_review_fixes).
    """
    return max(nodes, key=lambda node: (len(node.get_leaf_names()), max(node.get_leaf_names())))


def get_preferred_sister_subclade(mrca_node) -> object | None:
    """Return the largest child clade on the sister side of the ingroup MRCA."""
    parent = mrca_node.up
    if parent is None:
        return None

    sister_nodes = [child for child in parent.children if child is not mrca_node]
    if not sister_nodes:
        return None

    sister = _largest_clade(sister_nodes)
    if sister.is_leaf():
        return sister

    child_clades = list(sister.children)
    if not child_clades:
        return sister

    return _largest_clade(child_clades)


def select_outgroup_genes(
    ingroup_genes: list[str],
    original_tree,
    gene_to_species: dict[str, str],
    tree_source: _PruneSource | None = None,
) -> list[str]:
    """
    Select strict outgroup genes for one ortholog group.

    The outgroup must come from the sister side of the ingroup MRCA, must not
    share species with the ingroup, and each retained outgroup species must be
    single-copy within the candidate sister clade.

    ``tree_source`` (a ``_PruneSource`` of ``original_tree``) only speeds up
    the name lookup for repeated calls on one tree; the result is the same.
    """
    if not ingroup_genes:
        return []

    if len(ingroup_genes) == 1:
        mrca_node = original_tree & ingroup_genes[0]
    else:
        nodes = None
        if tree_source is not None and tree_source.tree is original_tree:
            nodes = tree_source.unique_nodes(ingroup_genes)
        if nodes is not None and all(type(node) is type(original_tree) for node in nodes):
            # node objects instead of names: ete3 then skips its whole-tree name search
            mrca_node = original_tree.get_common_ancestor(nodes)
        else:
            mrca_node = original_tree.get_common_ancestor(ingroup_genes)

    if mrca_node.is_root():
        return []

    sister_clade = get_preferred_sister_subclade(mrca_node)
    if sister_clade is None:
        return []

    if sister_clade.is_leaf():
        candidate_genes = [sister_clade.name]
    else:
        candidate_genes = sister_clade.get_leaf_names()

    ingroup_gene_set = set(ingroup_genes)
    candidate_genes = [gene for gene in candidate_genes if gene not in ingroup_gene_set]
    if not candidate_genes:
        return []

    ingroup_species = {
        gene_to_species[gene]
        for gene in ingroup_genes
        if gene in gene_to_species
    }
    return choose_strict_single_copy_outgroup_genes(
        candidate_genes,
        gene_to_species,
        ingroup_species,
    )


def build_rooted_combined_tree(
    original_tree,
    ingroup_genes: list[str],
    outgroup_genes: list[str],
    tree_source: _PruneSource | None = None,
):
    """Prune the original tree to ingroup + outgroup genes and reroot by outgroup.

    ``tree_source`` (a ``_PruneSource`` of ``original_tree``) lets repeated
    calls on one tree reuse its name index; the result is the same.
    """
    keep_genes = list(dict.fromkeys(ingroup_genes + outgroup_genes))
    if tree_source is None or tree_source.tree is not original_tree:
        tree_source = _PruneSource(original_tree)
    combined = tree_source.pruned_copy(keep_genes)

    if outgroup_genes:
        if len(outgroup_genes) == 1:
            outgroup_node = combined & outgroup_genes[0]
        else:
            outgroup_node = combined.get_common_ancestor(outgroup_genes)
        combined.set_outgroup(outgroup_node)
    return combined


def split_main(
    tre_dic,
    gene2new_named_gene_dic,
    new_named_gene2gene_dic,
    renamed_len_dic,
    synteny_blocks_path: str | None = None,
    add_outgroup: bool = False,
    gene_to_species: dict[str, str] | None = None,
    synteny_threshold: float = 0.2,
):
    """
    Split gene family trees into single-copy ortholog trees and write outputs.

    Parameters
    ----------
    tre_dic : dict
        Mapping from tree IDs to file paths.
    gene2new_named_gene_dic : dict
        Mapping from original gene identifiers to renamed identifiers.
    new_named_gene2gene_dic : dict
        Mapping from renamed identifiers to original gene identifiers.
    renamed_len_dic : dict
        Mapping from renamed gene identifiers to sequence lengths.
    synteny_threshold : float
        Minimum cross-species gene-pair rate required to retain a subtree when
        a synteny file is supplied.

    Returns
    -------
    None

    Assumptions
    -----------
    Input trees can be rooted and pruned without identifier conflicts.
    """
    import csv

    if synteny_blocks_path and gene_to_species is None:
        raise ValueError("gene_to_species is required when synteny filtering is enabled")
    if synteny_blocks_path and not 0.0 <= synteny_threshold <= 1.0:
        raise ValueError("synteny_threshold must be between 0 and 1")

    gene_to_partners = None
    if synteny_blocks_path:
        gene_to_partners = SyntenySource(synteny_blocks_path, gene_to_species)

    outgroup_report_rows = []

    with open("ortho_retriever_summary.txt", "w") as o:
        o.write("tre_name" + "\t" + "single_copy_tree" + "\n")

        processed_lines = []
        tsv_data = {}
        synteny_report_rows = []

        for tre_ID, tre_path in tre_dic.items():
            Phylo_t0 = _suppress_unary_nodes(read_phylo_tree(tre_path))
            if not Phylo_t0.children:
                record_skipped_tree(
                    tre_ID, tre_path, "Ortho_Retriever",
                    "the tree has a single gene, so it has no ortholog group",
                    category="single_species",
                )
                continue
            if is_rooted(Phylo_t0):
                Phylo_t1 = Phylo_t0
            else:
                Phylo_t1 = root_tre_with_midpoint_outgroup(Phylo_t0)

            # Every later step works on pruned copies of Phylo_t1 (never changed).
            Phylo_t2 = rename_input_tre(Phylo_t1, gene2new_named_gene_dic)
            missing = [l for l in Phylo_t1.get_leaf_names() if l not in gene2new_named_gene_dic]
            if missing:
                logger.warning(
                    "%s: %d genes are not in --input_imap (e.g. %s); subtrees containing them are not written.",
                    tre_ID, len(missing), missing[0])
            try:
                trees = get_single_copy_trees(
                    Phylo_t2,
                    renamed_len_dic,
                    gene2new_named_gene_dic,
                    new_named_gene2gene_dic,
                    tre_path,
                    tre_ID,
                    rooted_tree=Phylo_t1,
                )
            except TypeError as exc:
                if "two childs" not in str(exc):
                    raise
                # ete3 species-overlap reconciliation requires binary internal nodes
                record_skipped_tree(
                    tre_ID, tre_path, "Ortho_Retriever",
                    f"{exc} (resolve internal polytomies first)",
                    category="polytomy_in_gene_tree",
                )
                continue
            if synteny_blocks_path:
                trees, tree_report_rows = filter_trees_by_synteny(
                    trees,
                    gene_to_partners,
                    gene_to_species=gene_to_species,
                    synteny_threshold=synteny_threshold,
                )
                synteny_report_rows.extend((tre_ID,) + row for row in tree_report_rows)

            tree_ortholog_trees = []
            original_tree = Phylo_t1
            original_source = _PruneSource(original_tree)
            for clade in trees:
                tre_name = clade[0]
                Phylo_t_OG_L = clade[1]
                tree_to_write = Phylo_t_OG_L
                if add_outgroup and gene_to_species is not None:
                    ingroup_genes = [leaf.name for leaf in Phylo_t_OG_L]
                    outgroup_genes = select_outgroup_genes(
                        ingroup_genes,
                        original_tree,
                        gene_to_species,
                        tree_source=original_source,
                    )
                    if outgroup_genes:
                        tree_to_write = build_rooted_combined_tree(
                            original_tree,
                            ingroup_genes,
                            outgroup_genes,
                            tree_source=original_source,
                        )
                        outgroup_status = "ok"
                    else:
                        outgroup_status = "skip_no_valid_outgroup"
                    outgroup_report_rows.append(
                        (
                            tre_name,
                            parse_original_tree_id(tre_name),
                            str(len(ingroup_genes)),
                            str(len(outgroup_genes)),
                            ",".join(outgroup_genes),
                            outgroup_status,
                        )
                    )

                processed_lines.append(
                    tre_name + "\t" + serialize_tree_by_input_branch_length_style(
                        tree_to_write,
                        source_tree_path=tre_path,
                        fmt=0,
                    ) + "\n"
                )

                leaf_names = [leaf.name for leaf in Phylo_t_OG_L]
                tree_ortholog_trees.append(",".join(leaf_names))

            if tree_ortholog_trees:
                tsv_data[tre_ID] = tree_ortholog_trees

        sorted_lines = sorted(processed_lines, key=lambda x: len(x.split("\t")[1]), reverse=True)
        for line in sorted_lines:
            o.write(line)

    if synteny_blocks_path:
        with open("ortholog_synteny_report.tsv", "w", encoding="utf-8") as out:
            out.write(
                "tre_ID\ttre_name\tnum_genes\ttotal_pairs\tmatched_pairs\t"
                "unmatched_pairs\tpairs_without_synteny_data\tsynteny_rate\t"
                "mean_matched_anchor_score\tthreshold\tsynteny_filter\n"
            )
            for row in synteny_report_rows:
                out.write("\t".join(row) + "\n")

    if add_outgroup:
        with open("ortholog_outgroup_report.tsv", "w", encoding="utf-8") as out:
            out.write("tre_name\tgf_id\tnum_ingroup\tnum_outgroup\toutgroup_genes\tstatus\n")
            for row in outgroup_report_rows:
                out.write("\t".join(row) + "\n")

    if tsv_data:
        max_cols = max(len(trees) for trees in tsv_data.values())

        with open("ortholog_trees.tsv", "w", newline="", encoding="utf-8") as tsvfile:
            writer = csv.writer(tsvfile, delimiter='\t')

            header = ["tre_ID"] + [f"OG_{i+1}" for i in range(max_cols)]
            writer.writerow(header)

            for tre_ID, trees in tsv_data.items():
                row = [tre_ID] + trees + [""] * (max_cols - len(trees))
                writer.writerow(row)
    elif synteny_blocks_path:
        with open("ortholog_trees.tsv", "w", newline="", encoding="utf-8") as tsvfile:
            csv.writer(tsvfile, delimiter='\t').writerow(["tre_ID"])

    if isinstance(gene_to_partners, SyntenySource):
        gene_to_partners.close()


# ======================================================
# Section 5: CLI Entry Point
# ======================================================

if __name__ == "__main__":
    # One interface: running this module directly is the same as `PhyloTracer Ortho_Retriever ...`
    # (input checks, skipped_trees.tsv, run_info.json and exit codes included).
    import sys

    from phylotracer.Phylo_Tracer import main

    sys.argv = [sys.argv[0], "Ortho_Retriever"] + sys.argv[1:]
    main()
