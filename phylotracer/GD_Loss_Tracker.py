"""
Gene duplication loss tracking for the PhyloTracer pipeline.

This module evaluates loss events following duplication nodes, summarizes
loss paths, and generates tabular reports for downstream analyses.
"""

import difflib
import logging
import re
from typing import Optional

import os
from collections import defaultdict

logger = logging.getLogger(__name__)

import pandas as pd
from ete3 import PhyloTree

from phylotracer.input_checks import InputError, extend_skipped_trees
from phylotracer.parallel import map_ordered, run_one_tree, set_worker_context, worker_context
from phylotracer import cross_run
from phylotracer import (
    SpeciesTreeLookup,
    read_phylo_tree,
    rename_input_tre,
    get_species_set,
    find_dup_node,
    get_node_support,
    infer_support_scale,
    num_tre_node,
    annotate_gene_tree,
    parse_loss_path,
    parse_node_number,
)
from phylotracer.GD_Detector import drop_species_specific_duplications

# ======================================================
# Constants
# ======================================================

LOSS_TYPE_2_2 = "2_2"  # Dual-copy retention (2->2) on a directed edge; terminal presence in both GD child lineages
LOSS_TYPE_2_1 = "2_1"  # Single-copy loss (2->1) on a directed edge; terminal presence in one GD child
LOSS_TYPE_2_0 = "2_0"  # Dual-copy loss (2->0) on a directed edge; terminal absence from both GD children
LOSS_TYPE_1_0 = "1_0"  # Legacy path 1->0 transition only; never exported in formal summary/events or mapped to 2_2
LOSS_TYPE_NA = "NA"

EDGE_STATE_2_2 = LOSS_TYPE_2_2
EDGE_STATE_2_1 = LOSS_TYPE_2_1
EDGE_STATE_2_0 = LOSS_TYPE_2_0
EDGE_STATE_UNKNOWN = "unknown"
EDGE_STATE_FILTERED = "filtered"
FORMAL_LOSS_TYPES = (LOSS_TYPE_2_1, LOSS_TYPE_2_0)
DUAL_COPY_EDGE_STATES = (EDGE_STATE_2_2, EDGE_STATE_2_1, EDGE_STATE_2_0)
NODE_SUMMARY_COLUMNS = [
    "Node",
    "Mode",
    "GD event count",
    "Node loss count",
    "P2_2",
    "P2_1",
    "P2_0",
]

# Which GD child lineage a transition removes: "A" = first child, "B" = second
# child, "AB" = both at once (2_0). Used only to keep parsimony clade covers from
# merging losses of different copies; never exported.
LOST_COPY_A = "A"
LOST_COPY_B = "B"
LOST_COPY_AB = "AB"
LOST_COPY_NONE = "none"   # terminal state 2_2: nothing lost
COPY_SET_NONE = "-"       # retained-copy path: neither copy present

SORT_SENTINEL = 10**9  # Sentinel for non-S-node sorting

# ======================================================
# Helper Functions
# ======================================================


def node_sort_key(name: str) -> int:
    """Return sort key for internal node names (S0, S1, etc)."""
    num = parse_node_number(name)
    return num if num is not None else SORT_SENTINEL


def classify_copy_transition(prev_copy: int, curr_copy: int) -> str:
    """Classify a decrease between adjacent mapped lineage states (not gene totals)."""
    if curr_copy >= prev_copy:
        return LOSS_TYPE_NA
    if prev_copy == 2 and curr_copy == 0:
        return LOSS_TYPE_2_0
    elif prev_copy == 2 and curr_copy == 1:
        return LOSS_TYPE_2_1
    elif prev_copy == 1 and curr_copy == 0:
        return LOSS_TYPE_1_0
    else:
        return LOSS_TYPE_2_0 if (prev_copy - curr_copy) >= 2 else LOSS_TYPE_2_1


def classify_species_copy_state(
    species_voucher: str,
    dup_node: object,
    mapped_node: object,
    family_species_set: Optional[set] = None,
    include_unobserved_species: bool = True,
) -> tuple:
    """Classify post-GD copy state for one species at one duplication node.

    Parameters
    ----------
    species_voucher : str
        Species voucher to classify.
    dup_node : object
        Duplication node with two child lineages.
    mapped_node : object
        Species-tree node mapped from the duplication event.
    family_species_set : set, optional
        Species vouchers observed in the current gene family.

    Returns
    -------
    tuple
        ``(loss_type, left_has, right_has, confidence)`` where ``loss_type`` is
        one of ``2_2``, ``2_1``, ``2_0``, or ``NA``.
    """
    children = dup_node.get_children()
    if mapped_node is None or len(children) != 2:
        return LOSS_TYPE_NA, False, False, "invalid_node"

    if species_voucher not in set(mapped_node.get_leaf_names()):
        return LOSS_TYPE_NA, False, False, "out_of_mapped_node"

    left_child, right_child = children
    left_species = get_species_set(left_child)
    right_species = get_species_set(right_child)

    left_has = species_voucher in left_species
    right_has = species_voucher in right_species

    if family_species_set is not None and species_voucher not in family_species_set:
        if not include_unobserved_species:
            return LOSS_TYPE_NA, left_has, right_has, "unobserved_in_family"
        confidence = "unobserved_in_family_included"
    else:
        confidence = "observable"

    if left_has and right_has:
        loss_type = LOSS_TYPE_2_2
    elif left_has or right_has:
        loss_type = LOSS_TYPE_2_1
    else:
        loss_type = LOSS_TYPE_2_0

    return loss_type, left_has, right_has, confidence


def summarize_small_loss_types_from_path(path_str: str) -> tuple:
    """Extract small loss-type transitions from a path string.

    Parameters
    ----------
    path_str : str
        Path string formatted as ``node(count)->node(count)``.

    Returns
    -------
    tuple
        ``(path_count_types, c20, c21, c10, transition_keys)`` where counts are path-count
        transitions (not biological copy-number states).
    """
    parsed = parse_loss_path(path_str)
    if not parsed or len(parsed) < 2:
        return LOSS_TYPE_NA, 0, 0, 0, []

    c20 = c21 = c10 = 0
    ordered_types = []
    transition_keys = []
    for i in range(1, len(parsed)):
        prev_copy = parsed[i - 1][1]
        curr_node, curr_copy = parsed[i]

        loss_type = classify_copy_transition(prev_copy, curr_copy)
        if loss_type == LOSS_TYPE_NA:
            continue

        ordered_types.append(loss_type)
        transition_keys.append((curr_node, loss_type))

        if loss_type == LOSS_TYPE_2_0:
            c20 += 1
        elif loss_type == LOSS_TYPE_2_1:
            c21 += 1
        elif loss_type == LOSS_TYPE_1_0:
            c10 += 1

    return (",".join(ordered_types) if ordered_types else LOSS_TYPE_NA), c20, c21, c10, transition_keys


def build_transition_summary(transition_keys):
    """Convert transition-key list into exported summary fields."""
    if not transition_keys:
        return LOSS_TYPE_NA, 0, 0, 0, LOSS_TYPE_NA

    ordered_types = [trans_type for _, trans_type in transition_keys]
    c20 = ordered_types.count(LOSS_TYPE_2_0)
    c21 = ordered_types.count(LOSS_TYPE_2_1)
    c10 = ordered_types.count(LOSS_TYPE_1_0)
    node_events = ";".join(f"{node_name}|{trans_type}" for node_name, trans_type in transition_keys)
    return ",".join(ordered_types), c20, c21, c10, node_events
def get_path_node_order(path_str: str) -> dict:
    """Return node order on one loss path for stable event display."""
    parsed = parse_loss_path(path_str)
    return {node_name: idx for idx, (node_name, _) in enumerate(parsed)}


def infer_loss_node_from_path(path_str: str) -> str:
    """Return the first node where copy number decreases on a loss path."""
    parsed = parse_loss_path(path_str)
    if len(parsed) < 2:
        return LOSS_TYPE_NA

    prev = parsed[0][1]
    for node_name, curr in parsed[1:]:
        if curr < prev:
            return node_name
        prev = curr
    return LOSS_TYPE_NA


def compute_copy_presence_steps(
    raw_path_str: str,
    display_path_str: str,
    node_leaf_sets: dict,
    left_species: set,
    right_species: set,
):
    """Return ``[(display_node, has_A, has_B), ...]`` along one loss path.

    ``has_A`` is True when at least one descendant species of the node occurs in
    GD child A (first child); likewise for B. Returns ``None`` if the A/B
    presence does not reproduce the numeric copy states of ``raw_path_str``.
    """
    raw_steps = parse_loss_path(raw_path_str)
    display_steps = parse_loss_path(display_path_str)
    if not raw_steps or len(raw_steps) != len(display_steps):
        return None
    steps = []
    for (node_name, count), (display_name, _) in zip(raw_steps, display_steps):
        leaves = node_leaf_sets.get(node_name)
        if leaves is None:
            return None
        has_a = bool(leaves & left_species)
        has_b = bool(leaves & right_species)
        if int(has_a) + int(has_b) != count:
            return None
        steps.append((display_name, has_a, has_b))
    return steps


def format_copy_set(has_a: bool, has_b: bool) -> str:
    """Return ``AB``, ``A``, ``B`` or ``-`` for the copies present at one node."""
    if has_a and has_b:
        return LOST_COPY_AB
    if has_a:
        return LOST_COPY_A
    if has_b:
        return LOST_COPY_B
    return COPY_SET_NONE


def format_retained_copy_path(steps) -> str:
    """Render presence steps as ``S17(AB)->S6(B)->ARA(B)``."""
    if not steps:
        return LOSS_TYPE_NA
    return "->".join(f"{name}({format_copy_set(a, b)})" for name, a, b in steps)


def classify_species_lost_copy(left_has: bool, right_has: bool, confidence: str,
                               include_unobserved_species: bool = True) -> str:
    """Terminal lost copy for one species: ``none``, ``A``, ``B``, ``AB`` or ``NA``."""
    if confidence == "unobserved_in_family" and not include_unobserved_species:
        return LOSS_TYPE_NA
    if left_has and right_has:
        return LOST_COPY_NONE
    if left_has:
        return LOST_COPY_B
    if right_has:
        return LOST_COPY_A
    return LOST_COPY_AB


def classify_copy_specific_transitions(
    raw_path_str: str,
    display_path_str: str,
    node_leaf_sets: dict,
    left_species: set,
    right_species: set,
):
    """Label every copy-number decrease on one path with the GD copy it removes.

    The numeric path state of a species-tree node equals the number of GD child
    lineages (A = first child, B = second child) that still have at least one
    descendant species under that node. This function recomputes the A/B
    presence for each node and reports which copy disappears at each decrease.

    Parameters
    ----------
    raw_path_str : str
        Path with species-tree node names, e.g. ``S17(2)->S16(1)->ARA(1)``.
    display_path_str : str
        The same path with display labels (terminal renamed to taxa label).
    node_leaf_sets : dict
        Species-tree node name -> set of descendant species vouchers.
    left_species, right_species : set
        Species vouchers present in GD child A and child B.

    Returns
    -------
    list or None
        ``[(display_node, loss_type, lost_copy), ...]`` with ``lost_copy`` in
        {"A", "B", "AB"}; ``None`` if the recomputed A/B presence does not
        reproduce the numeric path (caller then falls back to type-only keys).
    """
    steps = compute_copy_presence_steps(
        raw_path_str, display_path_str, node_leaf_sets, left_species, right_species
    )
    if steps is None:
        return None
    states = [(has_a, has_b) for _, has_a, has_b in steps]
    display_steps = [(name, None) for name, _, _ in steps]

    keys = []
    for idx in range(1, len(states)):
        prev_a, prev_b = states[idx - 1]
        curr_a, curr_b = states[idx]
        lost_a = prev_a and not curr_a
        lost_b = prev_b and not curr_b
        if not (lost_a or lost_b):
            continue
        loss_type = classify_copy_transition(int(prev_a) + int(prev_b), int(curr_a) + int(curr_b))
        if lost_a and lost_b:
            lost_copy = LOST_COPY_AB
        elif lost_a:
            lost_copy = LOST_COPY_A
        else:
            lost_copy = LOST_COPY_B
        keys.append((display_steps[idx][0], loss_type, lost_copy))
    return keys


def infer_parsimony_transition_keys(
    rows,
    mapped_clade,
    voucher2taxa_dic,
    min_support_species: int = 2,
):
    """Infer minimal ancestor-level loss events for one GD event.

    The rule is clade-cover based: if all descendant species of a species-tree node
    share a loss transition, record the loss once at that ancestor rather than once
    for every terminal species.

    Species are grouped by transition type *and* by the GD copy that was lost
    (``copy_transition_keys``). Two species that each lost a different copy are
    never merged into one ancestral loss, because their common ancestor still
    carried both copies. Rows without ``copy_transition_keys`` (or with ``None``)
    fall back to type-only grouping.
    """
    transition_types = (LOSS_TYPE_2_0, LOSS_TYPE_2_1, LOSS_TYPE_1_0)
    assigned = {row["species_voucher"]: [] for row in rows}
    def cover_nodes(node, affected_species, out_nodes):
        leaves = set(node.get_leaf_names())
        covered = leaves & affected_species
        if not covered:
            return
        if leaves <= affected_species:
            out_nodes.append(node)
            return
        children = node.get_children()
        if not children:
            out_nodes.append(node)
            return
        for child in children:
            cover_nodes(child, affected_species, out_nodes)

    def grouped_keys(row):
        copy_keys = row.get("copy_transition_keys")
        if copy_keys is None:
            return [(node, t, None) for node, t in row["raw_transition_keys"]]
        return list(copy_keys)

    keys_by_species = {row["species_voucher"]: grouped_keys(row) for row in rows}
    copy_order = {LOST_COPY_A: 0, LOST_COPY_B: 1, LOST_COPY_AB: 2, None: 3}
    groups = sorted(
        {(t, c) for keys in keys_by_species.values() for _, t, c in keys if t in transition_types},
        key=lambda g: (transition_types.index(g[0]), copy_order.get(g[1], 4)),
    )
    assigned_copy = {row["species_voucher"]: [] for row in rows}
    for trans_type, lost_copy in groups:
        affected_species = {
            species_voucher
            for species_voucher, keys in keys_by_species.items()
            if any(t == trans_type and c == lost_copy for _, t, c in keys)
        }
        if not affected_species:
            continue
        selected_nodes = []
        cover_nodes(mapped_clade, affected_species, selected_nodes)
        for node in selected_nodes:
            desc = set(node.get_leaf_names()) & affected_species
            if not desc:
                continue
            # cover_nodes selects only fully affected clades (or single species),
            # so only the number of affected species can reject an internal clade
            if not node.is_leaf() and len(desc) < min_support_species:
                continue
            node_label = voucher2taxa_dic.get(node.name, node.name)
            for species_voucher in desc:
                if (node_label, trans_type) not in assigned[species_voucher]:
                    assigned[species_voucher].append((node_label, trans_type))
                    assigned_copy[species_voucher].append(
                        (node_label, trans_type, lost_copy if lost_copy is not None else LOSS_TYPE_NA)
                    )

    for row in rows:
        node_order = row["path_node_order"]
        row["effective_transition_keys"] = sorted(
            assigned.get(row["species_voucher"], []),
            key=lambda item: (node_order.get(item[0], SORT_SENTINEL), item[0], item[1]),
        )
        row["effective_copy_keys"] = sorted(
            assigned_copy.get(row["species_voucher"], []),
            key=lambda item: (node_order.get(item[0], SORT_SENTINEL), item[0], item[1]),
        )

    return rows


# ======================================================
# Section 2: Mapping and Path Utilities
# ======================================================


def get_maptree_internal_node_name_set(node, sptree, lookup=None):
    sps = get_species_set(node)

    node1 = node.up
    parent_species = get_species_set(node1)
    mapped = lookup.mapped_node(parent_species) if lookup is not None else None
    map_nodename1 = mapped.name if mapped is not None else get_maptree_name(sptree, parent_species)
    find = sptree.__and__ if lookup is None else lookup.find
    map_node1 = find(map_nodename1)

    names = []
    for i in sps:
        clade = find(i)
        path = get_two_nodes_path_str(clade, map_node1)
        names += path

    # Node copy-state on path annotations must stay in biological range {0,1,2},
    # so each child-side clade contributes at most one vote per internal node.
    return set(names)


def get_two_subclade_maptree_node_name_lst(max_clade, sptree, lookup=None):
    clade_up = max_clade.get_children()[0]
    clade_up_set = get_maptree_internal_node_name_set(clade_up, sptree, lookup)
    clade_down = max_clade.get_children()[1]
    clade_down_set = get_maptree_internal_node_name_set(clade_down, sptree, lookup)
    up_down_lst = list(clade_up_set) + list(clade_down_set)
    return up_down_lst


def get_maptree_internal_node_name_count_dic(
    max_clade,
    max_clade2sp,
    sptree,
    lookup=None,
):
    up_down_lst = get_two_subclade_maptree_node_name_lst(max_clade, sptree, lookup)
    dic = {i.name: 0 for i in max_clade2sp.traverse()}
    for i in up_down_lst:
        if i in dic:
            dic[i] += 1
    keys_with_zero_value = [
        key
        for key, value in dic.items()
        if value == 0 and key not in sptree.get_leaf_names()
    ]
    return dic, keys_with_zero_value


def get_maptree_name(sptree, sps_set):
    if len(sps_set) != 1:
        com = sptree.get_common_ancestor(sps_set)
        return com.name
    else:
        com = sptree & list(sps_set)[0]
        return com.name


def get_two_nodes_path_str(start_node, end_node):
    nodes = []
    current_node = start_node
    while current_node != end_node:
        nodes.append(current_node.name)
        current_node = current_node.up
        if current_node is None:
            break
    nodes.append(end_node.name)
    re_nodes = list(reversed(nodes))

    return re_nodes


def get_tips_to_clade_path_lst(taget_node: object, dic) -> list:
    path_str_lst = []
    for i in taget_node:
        path_str = get_two_nodes_path_str(i, taget_node)
        numlist = [dic[k] for k in path_str]
        result = "->".join([f"{name}({count})" for name, count in zip(path_str, numlist)])

        path_str_lst.append(result)
    return path_str_lst
# ======================================================
# Section 3: Gene Pair and Path Extraction
# ======================================================


def _check_count_mode(mode):
    """Reject retired counting modes for Python callers as well as the CLI."""
    if mode != "parsimony":
        raise InputError("GD_Loss_Tracker supports only parsimony. Omit node_count_mode.")


def get_path_str_with_count_num_lst(
    tre_id,
    gd_id_start,
    genetree,
    renamed_sptree,
    new_named_gene2gene_dic,
    voucher2taxa_dic,
    include_unobserved_species=True,
    node_count_mode: str = "parsimony",
    parsimony_min_support_species: int = 2,
    gd_support: float = 50,
    subclade_support: float = 0,
    dup_species_proportion: float = 0,
    dup_species_num: int = 2,
    deepvar: int = 1,
    ils_check: bool = False,
    lookup=None,
):
    """
    Process duplication nodes and record gene pairs and loss paths.

    Parameters
    ----------
    tre_id : object
        Tree identifier.
    gd_id_start : int
        Starting GD identifier for numbering.
    genetree : object
        Gene tree containing duplication nodes.
    renamed_sptree : object
        Renamed species tree used for mapping.
    new_named_gene2gene_dic : dict
        Mapping from renamed identifiers to original gene identifiers.
    voucher2taxa_dic : dict
        Mapping from voucher identifiers to taxa labels.

    Returns
    -------
    tuple
        (records, path_info_list, next_gd_id).

    Assumptions
    -----------
    Duplication nodes can be detected by ``find_dup_node``.
    """
    _check_count_mode(node_count_mode)
    if len(genetree.children) != 2:
        raise InputError(f"GD_Loss_Tracker requires a rooted gene tree for family {tre_id}.")
    if lookup is None:
        lookup = SpeciesTreeLookup(renamed_sptree)
    records = []
    path_info_list = []
    dup_nodes = find_dup_node(
        genetree,
        renamed_sptree,
        gd_support,
        subclade_support,
        dup_species_num,
        dup_species_proportion,
        deepvar,
        support_scale_mode="auto",
        lookup=lookup,
    )
    dup_nodes = drop_species_specific_duplications(dup_nodes, renamed_sptree, lookup)
    support_scale = infer_support_scale(genetree)

    gd_id = gd_id_start

    for dup_node in dup_nodes:
        sp = get_species_set(dup_node)

        max_clade2sp = lookup.overlap_node(sp)
        
        gd_node_name = max_clade2sp.name

        voucher_to_pretty_path = {}
        voucher_to_raw_path = {}
        if len(sp) > 1:
            count_dic, _ = get_maptree_internal_node_name_count_dic(
                dup_node,
                max_clade2sp,
                renamed_sptree,
                lookup,
            )
            path_str_lst = get_tips_to_clade_path_lst(max_clade2sp, count_dic)

            for path_str in path_str_lst:
                path_info_list.append((path_str, gd_id, gd_node_name))

            for path_str in path_str_lst:
                last_voucher = path_str.split("->")[-1].split("(")[0].strip()
                voucher_to_raw_path[last_voucher] = path_str

            for voucher, raw_path in voucher_to_raw_path.items():
                parts = raw_path.split("->")
                last_part = parts[-1]
                count_part = last_part.partition("(")[2]
                taxa_name = voucher2taxa_dic.get(voucher, voucher)
                parts[-1] = (taxa_name + "(" + count_part) if count_part else taxa_name
                voucher_to_pretty_path[voucher] = "->".join(parts)

        gd_level_name = voucher2taxa_dic.get(max_clade2sp.name, max_clade2sp.name)
        family_species_set = get_species_set(genetree)
        children = dup_node.get_children()
        if len(children) != 2:
            gd_id += 1
            continue

        left_child, right_child = children
        identity = cross_run.event(tre_id, dup_node, new_named_gene2gene_dic)
        left_species = get_species_set(left_child)
        right_species = get_species_set(right_child)
        node_leaf_sets = {n.name: set(n.get_leaf_names()) for n in max_clade2sp.traverse()}
        left_map = {}
        right_map = {}

        for gene_name in left_child.get_leaf_names():
            species = gene_name.split("_", 1)[0]
            left_map.setdefault(species, []).append(gene_name)
        for gene_name in right_child.get_leaf_names():
            species = gene_name.split("_", 1)[0]
            right_map.setdefault(species, []).append(gene_name)

        clade_species = set(max_clade2sp.get_leaf_names())
        seen_species = set()
        seen_keys = set()
        gd_counter = {LOSS_TYPE_2_2: 0, LOSS_TYPE_2_1: 0, LOSS_TYPE_2_0: 0, "missing_data": 0}
        pending_rows = []
        for species_voucher in sorted(clade_species):
            if species_voucher in seen_species:
                continue
            seen_species.add(species_voucher)
            rec_key = (tre_id, gd_id, species_voucher)
            if rec_key in seen_keys:
                continue
            seen_keys.add(rec_key)

            loss_type, left_has, right_has, confidence = classify_species_copy_state(
                species_voucher,
                dup_node,
                max_clade2sp,
                family_species_set,
                include_unobserved_species=include_unobserved_species,
            )
            # sorted by the user's gene names: the renamed IDs follow the --input_imap line order
            orig_left_genes = sorted(new_named_gene2gene_dic.get(g, g) for g in left_map.get(species_voucher, []))
            orig_right_genes = sorted(new_named_gene2gene_dic.get(g, g) for g in right_map.get(species_voucher, []))

            orig_a = ",".join(orig_left_genes) if orig_left_genes else LOSS_TYPE_NA
            orig_b = ",".join(orig_right_genes) if orig_right_genes else LOSS_TYPE_NA
            pretty_path = voucher_to_pretty_path.get(species_voucher, LOSS_TYPE_NA)
            _, _, _, _, transition_keys = summarize_small_loss_types_from_path(pretty_path)
            raw_path = voucher_to_raw_path.get(species_voucher)
            copy_transition_keys = []
            presence_steps = None
            if raw_path:
                presence_steps = compute_copy_presence_steps(
                    raw_path, pretty_path, node_leaf_sets, left_species, right_species
                )
                copy_transition_keys = classify_copy_specific_transitions(
                    raw_path, pretty_path, node_leaf_sets, left_species, right_species
                )
                if copy_transition_keys is None or [
                    (node, t) for node, t, _ in copy_transition_keys
                ] != list(transition_keys):
                    logger.warning(
                        "Copy-aware transition labels do not reproduce the numeric path; "
                        "falling back to type-only parsimony grouping: tre=%s, gd node=%s, species=%s",
                        tre_id, dup_node.name, species_voucher,
                    )
                    copy_transition_keys = None

            if confidence == "unobserved_in_family" and not include_unobserved_species:
                major_loss_class = "missing_data"
            elif loss_type == LOSS_TYPE_2_0:
                major_loss_class = "candidate_absent_both_subclades"
            elif loss_type == LOSS_TYPE_2_1:
                major_loss_class = "loss_one_copy"
            elif loss_type == LOSS_TYPE_2_2:
                major_loss_class = "no_loss"
            else:
                major_loss_class = LOSS_TYPE_NA

            if loss_type in gd_counter:
                gd_counter[loss_type] += 1
            elif major_loss_class == "missing_data":
                gd_counter["missing_data"] += 1

            pending_rows.append(
                {
                    "tre_id": tre_id,
                    "gd_id": gd_id,
                    "support": get_node_support(dup_node, support_scale),
                    "gd_gene_tree_node": dup_node.name,
                    "identity": identity,
                    "gd_level_name": gd_level_name,
                    "species_display": voucher2taxa_dic.get(species_voucher, species_voucher),
                    "species_voucher": species_voucher,
                    "gene1": orig_a,
                    "gene2": orig_b,
                    "left_gene_n": len(orig_left_genes),
                    "right_gene_n": len(orig_right_genes),
                    "loss_path": pretty_path,
                    "gd_node_name": gd_node_name,
                    "loss_type": loss_type,
                    "left_has": int(left_has),
                    "right_has": int(right_has),
                    "loss_confidence": confidence,
                    "major_loss_class": major_loss_class,
                    "raw_transition_keys": list(transition_keys),
                    "copy_transition_keys": copy_transition_keys,
                    "lost_copy": classify_species_lost_copy(
                        left_has, right_has, confidence, include_unobserved_species
                    ),
                    "retained_copy_path": format_retained_copy_path(presence_steps),
                    "path_node_order": get_path_node_order(pretty_path),
                }
            )

        pending_rows = infer_parsimony_transition_keys(
            pending_rows, max_clade2sp, voucher2taxa_dic,
            min_support_species=parsimony_min_support_species,
        )

        species_edge_states, unknown_display_nodes = compute_gd_directed_edge_states(
            max_clade2sp,
            left_species,
            right_species,
            family_species_set,
            voucher2taxa_dic,
            include_unobserved_species=include_unobserved_species,
            parsimony_min_support_species=parsimony_min_support_species,
        )
        if unknown_display_nodes:
            for row in pending_rows:
                row["effective_transition_keys"] = [
                    item for item in row.get("effective_transition_keys", [])
                    if item[0] not in unknown_display_nodes
                ]
                row["effective_copy_keys"] = [
                    item for item in row.get("effective_copy_keys", [])
                    if item[0] not in unknown_display_nodes
                ]

        if ils_check:
            from phylotracer.gd_loss_flags import annotate_loss_flags

            annotate_loss_flags(pending_rows, dup_node, dup_nodes)

        for row in pending_rows:
            effective_keys = row.get("effective_transition_keys", [])
            row["effective_transition_keys_for_export"] = effective_keys
            row["effective_copy_keys_for_export"] = row.pop("effective_copy_keys", [])
            row["directed_edge_states"] = species_edge_states.get(row["species_voucher"], [])
            path_count_types, path_count_2_0, path_count_2_1, path_count_1_0, path_count_node_events = build_transition_summary(
                effective_keys
            )
            row["path_count_node_events"] = path_count_node_events
            row["path_count_types"] = path_count_types
            row["path_count_2_0"] = path_count_2_0
            row["path_count_2_1"] = path_count_2_1
            row["path_count_1_0"] = path_count_1_0
            row.pop("raw_transition_keys", None)
            row.pop("copy_transition_keys", None)
            row.pop("path_node_order", None)
            row.pop("effective_transition_keys", None)
            records.append(row)

        clade_species_count = len(clade_species)
        observed_species_in_clade = len(clade_species & family_species_set)
        n22 = gd_counter[LOSS_TYPE_2_2]
        n21 = gd_counter[LOSS_TYPE_2_1]
        n20 = gd_counter[LOSS_TYPE_2_0]
        n_missing = gd_counter["missing_data"]
        if (n22 + n21 + n20 + n_missing) != clade_species_count:
            logger.warning(
                "Species accounting mismatch: tre=%s, gd node=%s, "
                "n22=%d, n21=%d, n20=%d, n_missing=%d, "
                "clade_species_count=%d",
                tre_id, dup_node.name, n22, n21, n20, n_missing, clade_species_count
            )
        if (
            not include_unobserved_species
            and (n22 + n21 + n20) != observed_species_in_clade
        ):
            logger.warning(
                "Observed-species accounting mismatch: tre=%s, gd node=%s, "
                "n22=%d, n21=%d, n20=%d, "
                "observed_species_in_clade=%d",
                tre_id, dup_node.name, n22, n21, n20, observed_species_in_clade
            )

        gd_id += 1

    return records, path_info_list, gd_id


# ======================================================
# Section 4: Species Tree Numbering and Path Grouping
# ======================================================


def split_dict_by_first_last_char(original_dict):
    split_dicts = {}

    for key, value in original_dict.items():
        first_char = key.split("->")[0].split("(")[0]
        last_char = key.split("->")[-1].split("(")[0]

        new_key = f"{first_char}_{last_char}"

        if new_key not in split_dicts:
            split_dicts[new_key] = {}

        split_dicts[new_key][key] = value

    return split_dicts


# ======================================================
# Section 5: Loss Path Summaries
# ======================================================


def get_path_str_num_dic(
    tre_dic,
    sptree,
    gene2new_named_gene_dic,
    new_named_gene2gene_dic,
    voucher2taxa_dic,
    taxa2voucher_dic,
    target_species_list=None,
    allowed_gd_species_sets=None,
    include_unobserved_species=True,
    node_count_mode: str = "parsimony",
    parsimony_min_support_species: int = 2,
    gd_support: float = 50,
    subclade_support: float = 0,
    dup_species_proportion: float = 0,
    dup_species_num: int = 2,
    deepvar: int = 1,
    threads: int = 1,
    ils_check: bool = False,
):
    """
    Aggregate loss-path statistics with optional filtering constraints.

    Parameters
    ----------
    tre_dic : dict
        Mapping from tree IDs to file paths.
    sptree : object
        Species tree used for mapping.
    gene2new_named_gene_dic : dict
        Mapping from gene identifiers to renamed identifiers.
    new_named_gene2gene_dic : dict
        Mapping from renamed identifiers to original gene identifiers.
    voucher2taxa_dic : dict
        Mapping from voucher identifiers to taxa labels.
    taxa2voucher_dic : dict
        Mapping from taxa labels to voucher identifiers.
    target_species_list : list, optional
        List of taxa to restrict loss endpoints.
    allowed_gd_species_sets : set, optional
        Set of frozensets representing allowed MRCA species sets.
    threads : int, optional
        Number of worker processes; the output does not depend on it.

    Returns
    -------
    tuple
        (path_str_num_dic, path2_treeid_dic).

    Assumptions
    -----------
    Species tree and gene tree identifiers are mutually compatible.
    """
    _check_count_mode(node_count_mode)
    target_voucher_set = set()
    if target_species_list:
        # A misspelled name matched no voucher and gave empty tables with exit 0.
        known = sorted(set(voucher2taxa_dic.values()))
        unknown = [taxa for taxa in target_species_list if taxa not in known]
        if unknown:
            hints = []
            for taxa in unknown:
                close = difflib.get_close_matches(taxa, known, n=3)
                hints.append(f"'{taxa}'" + (f" (closest: {', '.join(close)})" if close else ""))
            raise InputError(
                f"--target_species: species not in --input_imap: {'; '.join(hints)}. "
                f"Species in --input_imap ({len(known)}): {', '.join(known)}"
            )
        for taxa in target_species_list:
            vouchers = [k for k, v in voucher2taxa_dic.items() if v == taxa]
            target_voucher_set.update(vouchers)
        logger.info(
            "[Filter] Loss endpoint restricted to: %s (vouchers: %s)",
            target_species_list, sorted(target_voucher_set)
        )

    renamed_sptree = rename_input_tre(sptree, taxa2voucher_dic)
    path2_treeid_dic = {}
    path_str_num_dic = {}

    all_records = []
    all_path_info_list = []
    global_gd_id = 1

    # A tree is analysed completely before its records are added, so a tree
    # that fails leaves nothing behind and does not stop the run. GD IDs are
    # numbered from 1 in each tree and shifted here, in input order, so the
    # output does not depend on ``threads``.
    context = {
        "renamed_sptree": renamed_sptree,
        "gene2new_named_gene_dic": gene2new_named_gene_dic,
        "new_named_gene2gene_dic": new_named_gene2gene_dic,
        "voucher2taxa_dic": voucher2taxa_dic,
        "options": dict(
            include_unobserved_species=include_unobserved_species,
            node_count_mode=node_count_mode,
            ils_check=ils_check,
            parsimony_min_support_species=parsimony_min_support_species,
            gd_support=gd_support,
            subclade_support=subclade_support,
            dup_species_proportion=dup_species_proportion,
            dup_species_num=dup_species_num,
            deepvar=deepvar,
        ),
    }
    results = map_ordered(
        _loss_tree_task,
        list(tre_dic.items()),
        threads=threads,
        initializer=set_worker_context,
        initargs=(__name__, context),
    )
    for tre_id, result, rows in results:
        extend_skipped_trees(rows)
        if result is None:
            continue
        records, path_info_list, n_gd = result
        offset = global_gd_id - 1
        for row in records:
            row["gd_id"] += offset
        global_gd_id += n_gd

        all_records.extend(records)
        for p_str, g_id, g_node in path_info_list:
            all_path_info_list.append((p_str, g_id + offset, g_node, tre_id))

    if allowed_gd_species_sets:
        logger.info(
            "[Filter] GD event must occur at EXACT MRCA node(s), covering "
            "%d specified clade(s).", len(allowed_gd_species_sets)
        )
    else:
        logger.info("[Filter] No restriction on GD node location.")

    filtered_records = []
    for rec in all_records:
        if target_species_list and rec["species_voucher"] not in target_voucher_set:
            continue

        if allowed_gd_species_sets:
            gd_node = renamed_sptree & rec["gd_node_name"]
            gd_leaves_voucher = gd_node.get_leaf_names()
            gd_leaves_taxa = frozenset(
                voucher2taxa_dic.get(leaf, leaf) for leaf in gd_leaves_voucher
            )
            if gd_leaves_taxa not in allowed_gd_species_sets:
                continue

        if target_species_list:
            rec["target_species_filtered"] = True
        filtered_records.append(rec)

    for path_str, gd_id, gd_node_name, tre_id in all_path_info_list:
        last_node = path_str.split("->")[-1].split("(")[0].strip()

        if target_species_list:
            if last_node not in target_voucher_set:
                continue

        if allowed_gd_species_sets:
            gd_node = renamed_sptree & gd_node_name
            gd_leaves_voucher = gd_node.get_leaf_names()
            gd_leaves_taxa = frozenset(
                voucher2taxa_dic.get(leaf, leaf) for leaf in gd_leaves_voucher
            )
            if gd_leaves_taxa not in allowed_gd_species_sets:
                continue

        path_str_num_dic[path_str] = path_str_num_dic.get(path_str, 0) + 1
        path2_treeid_dic.setdefault(path_str, []).append(f"{tre_id}-{gd_id}")

    if not path_str_num_dic:
        logger.warning("No paths matched the filters. Result is empty.")

    return path_str_num_dic, path2_treeid_dic, filtered_records



def loss_records_for_tree(tre_id, tre_path, context):
    """Records of one gene tree with GD IDs numbered from 1.

    Returns ``(records, path_info_list, number_of_gd_ids)``, or None when the
    tree is skipped. A non-binary root is an input error.
    """
    t = read_phylo_tree(tre_path)

    if len(t.children) != 2:
        raise InputError(
            f"GD_Loss_Tracker requires rooted gene trees. Family {tre_id} ({tre_path}): the root has "
            f"{len(t.children)} children, expected two. Check the root or use Phylo_Rooter."
        )
    renamed_sptree = context["renamed_sptree"]
    lookup = SpeciesTreeLookup(renamed_sptree)
    t1 = rename_input_tre(t, context["gene2new_named_gene_dic"])
    # Same postorder node names (N0, N1, ...) as GD_Detector, so that
    # Tree ID + GD node identifies one duplication in both outputs.
    num_tre_node(t1)
    annotate_gene_tree(t1, renamed_sptree, lookup)
    records, path_info_list, next_gd_id = get_path_str_with_count_num_lst(
        tre_id,
        1,
        t1,
        renamed_sptree,
        context["new_named_gene2gene_dic"],
        context["voucher2taxa_dic"],
        lookup=lookup,
        **context["options"],
    )
    return records, path_info_list, next_gd_id - 1


def _loss_tree_task(item):
    """One tree in a worker process: ``(tree_id, result or None, skipped-tree rows)``."""
    tre_id, tre_path = item
    context = worker_context(__name__)
    result, rows = run_one_tree(
        lambda: loss_records_for_tree(tre_id, tre_path, context), tre_id, tre_path, "GD_Loss_Tracker",
        fatal=(InputError,),
    )
    return tre_id, result, rows

# ======================================================
# Section 6: Sorting and Excel Reporting
# ======================================================
def summarize_event_level_loss(records, node_count_mode="parsimony"):
    """Build event-level loss-node and loss-pattern labels for export."""
    _check_count_mode(node_count_mode)
    event_level = {}
    for rec in records:
        event_key = (
            str(rec.get("tre_id", LOSS_TYPE_NA)),
            str(rec.get("gd_id", LOSS_TYPE_NA)),
            str(rec.get("gd_level_name", LOSS_TYPE_NA)),
        )
        entry = event_level.setdefault(
            event_key,
            {
                "nodes": [],
                "node_seen": set(),
                "pairs": [],
                "pair_seen": set(),
                "copy_items": [],
                "copy_seen": set(),
            },
        )

        loss_node = infer_loss_node_from_path(rec.get("loss_path", LOSS_TYPE_NA))
        if (
            loss_node
            and loss_node != LOSS_TYPE_NA
            and re.fullmatch(r"S\d+", loss_node)
            and loss_node not in entry["node_seen"]
        ):
            entry["node_seen"].add(loss_node)
            entry["nodes"].append(loss_node)

        for node_name, loss_type in rec.get("effective_transition_keys_for_export", []) or []:
            if not re.fullmatch(r"S\d+", str(node_name)):
                continue
            pair = (str(node_name), str(loss_type))
            if pair in entry["pair_seen"]:
                continue
            entry["pair_seen"].add(pair)
            entry["pairs"].append(pair)

        for node_name, loss_type, lost_copy in rec.get("effective_copy_keys_for_export", []) or []:
            if not re.fullmatch(r"S\d+", str(node_name)):
                continue
            item = (str(node_name), str(loss_type), str(lost_copy))
            if item in entry["copy_seen"]:
                continue
            entry["copy_seen"].add(item)
            entry["copy_items"].append(item)

    for entry in event_level.values():
        entry["loss_pattern_copy_text"] = (
            ";".join(f"{n}:{t}[{c}]" for n, t, c in entry["copy_items"])
            if entry["copy_items"]
            else LOSS_TYPE_NA
        )
        entry["loss_node_text"] = ";".join(entry["nodes"]) if entry["nodes"] else LOSS_TYPE_NA
        entry["loss_pattern_text"] = (
            ";".join(f"{node_name}:{loss_type}" for node_name, loss_type in entry["pairs"])
            if entry["pairs"]
            else LOSS_TYPE_NA
        )
    return event_level


def write_gd_loss_csv(records, output_file="gd_loss.csv", numed_sptree_path="numed_sptree.nwk", node_count_mode="parsimony"):
    """Write the single standard GD-loss output table.

    The exported CSV also keeps the legacy path-expanded node/species columns so
    users can trace one loss path directly from the same table.
    """
    _check_count_mode(node_count_mode)
    if not records:
        logger.warning("No GD-loss records found. Creating placeholder CSV.")
        pd.DataFrame(
            {"Message": ["No gene loss paths were detected or matched the specified filters."]}
        ).to_csv(output_file, index=False)
        logger.info("Placeholder CSV saved as %s", output_file)
        return

    internal_node_columns = []
    species_columns = []
    if os.path.exists(numed_sptree_path):
        try:
            numbered_tree = PhyloTree(numed_sptree_path, format=1)
            internal_node_columns = [
                node.name for node in numbered_tree.traverse("preorder")
                if not node.is_leaf() and node.name
            ]
            species_columns = [leaf.name for leaf in numbered_tree.iter_leaves()]
            internal_node_columns = sorted(
                set(internal_node_columns),
                key=lambda name: (-node_sort_key(name), str(name)),
            )
        except Exception as exc:
            logger.warning("Failed to parse %s for path-expanded columns: %s", numed_sptree_path, exc)

    if not internal_node_columns or not species_columns:
        all_nodes = []
        all_species = []
        for rec in records:
            parsed = parse_loss_path(rec.get("loss_path", LOSS_TYPE_NA))
            for name, _ in parsed:
                if re.fullmatch(r"S\d+", name):
                    all_nodes.append(name)
                else:
                    all_species.append(name)
        internal_node_columns = sorted(set(all_nodes), key=lambda name: (-node_sort_key(name), str(name)))
        species_columns = sorted(set(all_species))

    all_path_columns = internal_node_columns + species_columns

    event_level_loss = summarize_event_level_loss(records, node_count_mode=node_count_mode)

    output_rows = []
    for rec in records:
        loss_path = rec.get("loss_path", LOSS_TYPE_NA)
        parsed = parse_loss_path(loss_path)
        step_map = {name: str(count) for name, count in parsed}

        tre_id = str(rec.get("tre_id", LOSS_TYPE_NA))
        gd_id = str(rec.get("gd_id", LOSS_TYPE_NA))
        gd_level_name = str(rec.get("gd_level_name", LOSS_TYPE_NA))
        event_key = (tre_id, gd_id, gd_level_name)
        event_info = event_level_loss.get(
            event_key,
            {"loss_node_text": LOSS_TYPE_NA, "loss_pattern_text": LOSS_TYPE_NA,
             "loss_pattern_copy_text": LOSS_TYPE_NA},
        )

        output_row = {
            "Tree ID": tre_id,
            "GD ID": gd_id,
            "GD burst node": gd_level_name,
            "GD loss node": event_info["loss_node_text"],
            "GD loss pattern": event_info["loss_pattern_text"],
            "GD support": rec.get("support", LOSS_TYPE_NA),
            "GD node": rec.get("gd_gene_tree_node", LOSS_TYPE_NA),
            "Species": rec.get("species_display", LOSS_TYPE_NA),
            "GD subclade A genes": rec.get("gene1", LOSS_TYPE_NA),
            "GD subclade B genes": rec.get("gene2", LOSS_TYPE_NA),
            "GD subclade A gene count": rec.get("left_gene_n", 0),
            "GD subclade B gene count": rec.get("right_gene_n", 0),
            "Species final loss type": rec.get("loss_type", LOSS_TYPE_NA),
            # Copy-resolved columns; A/B are the "GD subclade A/B genes" of this GD
            "Lost copy": rec.get("lost_copy", LOSS_TYPE_NA),
            "Retained copy path": rec.get("retained_copy_path", LOSS_TYPE_NA),
            "GD loss pattern by copy": event_info.get("loss_pattern_copy_text", LOSS_TYPE_NA),
            # "no": the species has no gene anywhere in this family, so its loss is inferred from absence
            "Species in family": "no" if str(rec.get("loss_confidence", "")).startswith("unobserved_in_family") else "yes",
        }
        if "loss_check" in rec:
            output_row.update({"Loss check": rec["loss_check"], "Check note": rec["loss_note"]})
        for col in all_path_columns:
            output_row[col] = step_map.get(col, LOSS_TYPE_NA)
        output_row["GD loss path"] = loss_path
        output_rows.append(output_row)

    output_df = pd.DataFrame(output_rows)

    output_df["_tree_sort"] = output_df["Tree ID"].astype(str)
    output_df["_gd_sort"] = pd.to_numeric(output_df["GD ID"], errors="coerce").fillna(SORT_SENTINEL)
    output_df["_burst_sort"] = output_df["GD burst node"].map(node_sort_key)
    output_df["_species_sort"] = output_df["Species"].astype(str)
    output_df = output_df.sort_values(
        by=["_tree_sort", "_gd_sort", "_burst_sort", "_species_sort"],
        kind="stable",
    ).reset_index(drop=True)
    output_df = output_df.drop(columns=["_tree_sort", "_gd_sort", "_burst_sort", "_species_sort"])

    output_df.to_csv(output_file, index=False)
    logger.info("CSV report successfully generated: %s", output_file)


def write_gd_loss_events_tsv(records, output_file="gd_loss_events.tsv", node_count_mode="parsimony",
                             ils_check=False):
    """Write one row per copy-resolved dual-copy loss event (``2_1`` or ``2_0``).

    An event is ``Tree ID + GD ID + Loss node + Loss type + Lost copy`` taken
    from the copy-aware clade assignments (the same assignments behind
    ``gd_loss_node_summary.tsv``), including terminal-species events. Only
    ``2_1`` and ``2_0`` losses are exported; ``1_0`` transitions and ``2_2``
    retentions are never written here. ``A`` and ``B`` are the two GD child
    lineages listed in ``gd_loss.csv`` as ``GD subclade A genes`` /
    ``GD subclade B genes``; the labels are local to one GD and must not be
    compared across GD events.
    """
    _check_count_mode(node_count_mode)
    columns = [
        "Tree ID", "GD ID", "GD node", "GD burst node", "Count mode", "Loss node", "Loss type",
        "Lost copy", "Retained copy", "N affected species", "Affected species",
        "Affected species absent from family", "Retained copy genes",
    ]
    checked = ils_check or any("event_checks" in rec for rec in records)
    if checked:
        columns.extend(["Loss check", "Check note"])
    events = {}
    for rec in records:
        tre_id = str(rec.get("tre_id", LOSS_TYPE_NA))
        gd_id = str(rec.get("gd_id", LOSS_TYPE_NA))
        burst = str(rec.get("gd_level_name", LOSS_TYPE_NA))
        gd_node = str(rec.get("gd_gene_tree_node", LOSS_TYPE_NA))
        species = str(rec.get("species_display", LOSS_TYPE_NA))
        unobserved = str(rec.get("loss_confidence", "")).startswith("unobserved_in_family")
        for node_name, loss_type, lost_copy in rec.get("effective_copy_keys_for_export", []) or []:
            norm_type = str(loss_type).replace("-", "_")
            if norm_type not in FORMAL_LOSS_TYPES:
                continue
            key = (tre_id, gd_id, gd_node, burst, str(node_name), norm_type, str(lost_copy))
            ev = events.setdefault(key, {"species": [], "absent": [], "genes": []})
            if checked:
                ev["check"] = rec["event_checks"][node_name, loss_type, lost_copy]
            if species not in ev["species"]:
                ev["species"].append(species)
                if unobserved:
                    ev["absent"].append(species)
                if norm_type == LOSS_TYPE_2_1 and lost_copy in (LOST_COPY_A, LOST_COPY_B):
                    gene_field = rec.get("gene2" if lost_copy == LOST_COPY_A else "gene1", LOSS_TYPE_NA)
                    if gene_field and gene_field != LOSS_TYPE_NA:
                        ev["genes"].extend(g for g in str(gene_field).split(",") if g)

    rows = []
    for (tre_id, gd_id, gd_node, burst, node_name, loss_type, lost_copy), ev in events.items():
        if loss_type == LOSS_TYPE_2_1 and lost_copy == LOST_COPY_A:
            retained = LOST_COPY_B
        elif loss_type == LOSS_TYPE_2_1 and lost_copy == LOST_COPY_B:
            retained = LOST_COPY_A
        elif lost_copy == LOSS_TYPE_NA:
            retained = LOSS_TYPE_NA
        else:
            retained = COPY_SET_NONE
        rows.append({
            "Tree ID": tre_id,
            "GD ID": gd_id,
            "GD node": gd_node,
            "GD burst node": burst,
            "Count mode": node_count_mode,
            "Loss node": node_name,
            "Loss type": loss_type,
            "Lost copy": lost_copy,
            "Retained copy": retained,
            "N affected species": len(ev["species"]),
            "Affected species": ",".join(sorted(ev["species"])),
            "Affected species absent from family": ",".join(sorted(ev["absent"])) or LOSS_TYPE_NA,
            "Retained copy genes": ",".join(sorted(set(ev["genes"]))) or LOSS_TYPE_NA,
        })

        if checked:
            rows[-1]["Loss check"], rows[-1]["Check note"] = ev["check"]

    df = pd.DataFrame(rows, columns=columns)
    if not df.empty:
        df["_gd"] = pd.to_numeric(df["GD ID"], errors="coerce").fillna(SORT_SENTINEL)
        df["_node"] = df["Loss node"].map(node_sort_key)
        df = df.sort_values(["Tree ID", "_gd", "_node", "Loss node", "Loss type", "Lost copy"], kind="stable")
        df = df.drop(columns=["_gd", "_node"])
    df.to_csv(output_file, sep="\t", index=False)
    logger.info("Copy-resolved loss event TSV generated: %s", output_file)


def compute_gd_directed_edge_states(
    mapped_clade,
    left_species: set,
    right_species: set,
    family_species_set: set,
    voucher2taxa_dic: dict,
    include_unobserved_species: bool = True,
    parsimony_min_support_species: int = 2,
):
    """Compute direct dual-copy outcomes on every directed edge under ``mapped_clade``.

    For each node ``u`` under ``mapped_clade``, its copy state is ``2`` if both
    GD child lineages are present among ``u``'s descendants. When
    ``include_unobserved_species`` is False and ``u`` lacks at least one copy
    while containing species absent from ``family_species_set``, ``u``'s state
    is unknown (never counted as a loss and never forged into ``2_2``).

    Returns
    -------
    tuple
        ``(species_edge_states, unknown_display_nodes)`` where
        ``species_edge_states[species_voucher]`` is a list of
        ``(parent_display, child_display, state, reason)`` tuples along the
        path from ``mapped_clade`` to ``species_voucher``.
    """
    node_state = {}
    node_leaf_counts = {}
    unknown_display_nodes = set()

    for node in mapped_clade.traverse("preorder"):
        leaves = set(node.get_leaf_names())
        node_leaf_counts[node] = len(leaves)
        has_a = bool(leaves & left_species)
        has_b = bool(leaves & right_species)
        unobs = set() if include_unobserved_species else (leaves - family_species_set)
        if has_a and has_b:
            node_state[node] = 2
        elif unobs:
            node_state[node] = None
            unknown_display_nodes.add(voucher2taxa_dic.get(node.name, node.name))
        else:
            node_state[node] = int(has_a) + int(has_b)

    edge_outcome_by_child = {}
    for parent in mapped_clade.traverse("preorder"):
        p_state = node_state[parent]
        p_display = voucher2taxa_dic.get(parent.name, parent.name)
        for child in parent.get_children():
            c_state = node_state[child]
            c_display = voucher2taxa_dic.get(child.name, child.name)
            if p_state == 2:
                if c_state is None:
                    edge_outcome_by_child[child] = (p_display, c_display, EDGE_STATE_UNKNOWN, "unobserved_species")
                elif c_state == 2:
                    edge_outcome_by_child[child] = (p_display, c_display, EDGE_STATE_2_2, None)
                else:
                    if (not child.is_leaf()) and node_leaf_counts[child] < parsimony_min_support_species:
                        edge_outcome_by_child[child] = (
                            p_display,
                            c_display,
                            EDGE_STATE_FILTERED,
                            "filtered_by_parsimony_min_support_species",
                        )
                    else:
                        state = EDGE_STATE_2_1 if c_state == 1 else EDGE_STATE_2_0
                        edge_outcome_by_child[child] = (p_display, c_display, state, None)
            elif p_state is None:
                edge_outcome_by_child[child] = (p_display, c_display, EDGE_STATE_UNKNOWN, "unobserved_species")

    species_edge_states = {}
    for leaf in mapped_clade.iter_leaves():
        chain = []
        curr = leaf
        while curr is not None and curr != mapped_clade:
            if curr in edge_outcome_by_child:
                chain.append(edge_outcome_by_child[curr])
            curr = curr.up
        chain.reverse()
        species_edge_states[leaf.name] = chain

    return species_edge_states, unknown_display_nodes


def _load_species_tree_for_summary(sptree=None, numed_sptree_path="numed_sptree.nwk"):
    """Load an ETE species tree for edge-direction and conservation checks."""
    if sptree is not None:
        return sptree
    if numed_sptree_path and os.path.exists(numed_sptree_path):
        try:
            return PhyloTree(numed_sptree_path, format=1)
        except Exception as exc:
            logger.warning("Failed to parse %s for edge conservation check: %s", numed_sptree_path, exc)
    return None


def summarize_directed_edge_states(
    records,
    sptree=None,
    numed_sptree_path="numed_sptree.nwk",
):
    """Aggregate directed-edge dual-copy outcomes and check edge conservation.

    Each unique ``(tree_id, gd_id)`` contributes at most once to each directed
    species-tree edge ``parent -> child`` on which it enters ``parent`` in the
    2-copy state. ``P2_2``, ``P2_1``, and ``P2_0`` are directly observed;
    unknown or filtered events are never forged into ``P2_2`` by subtraction.

    Returns
    -------
    tuple
        ``(summary_rows, conservation_report)`` where ``summary_rows`` has the
        exact 7-column schema ``NODE_SUMMARY_COLUMNS`` and
        ``conservation_report`` is a dict with keys ``edges``, ``all_conserved``,
        ``undeterminable_edges``, and ``violations``.
    """
    tree = _load_species_tree_for_summary(sptree=sptree, numed_sptree_path=numed_sptree_path)
    root_name = None
    parent_of = {}
    all_tree_edges = []
    descendants_of = {}
    if tree is not None:
        root_name = str(tree.name) if tree.name else None
        for node in tree.traverse("preorder"):
            node_name = str(node.name)
            descendants_of[node_name] = {str(d.name) for d in node.traverse()}
            for child in node.get_children():
                child_name = str(child.name)
                parent_of[child_name] = node_name
                all_tree_edges.append((node_name, child_name))

    gd_birth_sets = defaultdict(set)
    node_edge_counts = defaultdict(lambda: {EDGE_STATE_2_2: 0, EDGE_STATE_2_1: 0, EDGE_STATE_2_0: 0})
    seen_event_edges = {}
    edge_reasons = defaultdict(set)
    global_reasons = set()
    observed_edges = set()

    if tree is None:
        global_reasons.add("missing_species_tree")

    for rec in records:
        tree_id = str(rec.get("tre_id", LOSS_TYPE_NA))
        gd_id = str(rec.get("gd_id", LOSS_TYPE_NA))
        event_key = (tree_id, gd_id)
        birth_node = str(rec.get("gd_level_name", LOSS_TYPE_NA))
        if birth_node and birth_node != LOSS_TYPE_NA:
            gd_birth_sets[birth_node].add(event_key)
        if rec.get("target_species_filtered"):
            global_reasons.add("filtered_by_target_species")

        raw_edges = rec.get("directed_edge_states")
        if raw_edges is not None:
            edge_entries = list(raw_edges)
        else:
            loss_path = rec.get("loss_path")
            parsed = parse_loss_path(loss_path) if loss_path and loss_path != LOSS_TYPE_NA else []
            if len(parsed) >= 2:
                edge_entries = []
                if birth_node and birth_node != LOSS_TYPE_NA and parsed[0][0] != birth_node:
                    global_reasons.add("birth_node_mismatch")
                is_missing_row = (
                    str(rec.get("loss_confidence", "")) == "unobserved_in_family"
                    or str(rec.get("major_loss_class", "")) == "missing_data"
                    or str(rec.get("loss_type", "")) == LOSS_TYPE_NA
                )
                for idx in range(1, len(parsed)):
                    p_name, prev_copy = parsed[idx - 1]
                    c_name, curr_copy = parsed[idx]
                    if prev_copy != 2:
                        continue
                    if curr_copy == 2:
                        edge_entries.append((p_name, c_name, EDGE_STATE_2_2, None))
                    elif is_missing_row:
                        edge_entries.append((p_name, c_name, EDGE_STATE_UNKNOWN, "unobserved_species"))
                    elif curr_copy == 1:
                        edge_entries.append((p_name, c_name, EDGE_STATE_2_1, None))
                    elif curr_copy == 0:
                        edge_entries.append((p_name, c_name, EDGE_STATE_2_0, None))
            else:
                # Minimal synthetic records without directed_edge_states or loss_path:
                # count formal 2_1/2_0 transitions only; never forge P2_2.
                edge_entries = []
                global_reasons.add("missing_loss_path_and_species_tree")
                for node_name, transition_type in rec.get("effective_transition_keys_for_export", []) or []:
                    norm_type = str(transition_type).replace("-", "_")
                    if norm_type not in FORMAL_LOSS_TYPES:
                        continue
                    parent_name = parent_of.get(str(node_name), LOSS_TYPE_NA)
                    edge_entries.append((parent_name, str(node_name), norm_type, None))

        for parent_name, child_name, state, reason in edge_entries:
            parent_name = str(parent_name)
            child_name = str(child_name)
            state = str(state).replace("-", "_")
            edge_pair = (parent_name, child_name)

            if root_name is not None and child_name == root_name:
                edge_reasons[edge_pair].add("root_has_no_incoming_edge")
                logger.warning(
                    "Ignoring incoming edge on root %s for event (%s, %s).",
                    root_name, tree_id, gd_id,
                )
                continue

            if tree is not None and parent_name != LOSS_TYPE_NA:
                if parent_of.get(child_name) != parent_name:
                    edge_reasons[edge_pair].add("invalid_edge_direction")
                    logger.warning(
                        "Ignoring invalid edge direction %s -> %s for event (%s, %s).",
                        parent_name, child_name, tree_id, gd_id,
                    )
                    continue
                if birth_node in descendants_of:
                    clade = descendants_of[birth_node]
                    if parent_name not in clade or child_name not in clade or child_name == birth_node:
                        edge_reasons[edge_pair].add("edge_outside_birth_clade")
                        logger.warning(
                            "Ignoring edge %s -> %s outside birth node %s for event (%s, %s).",
                            parent_name, child_name, birth_node, tree_id, gd_id,
                        )
                        continue

            observed_edges.add(edge_pair)
            dedup_key = (tree_id, gd_id, parent_name, child_name)
            if dedup_key in seen_event_edges:
                prev_state, _ = seen_event_edges[dedup_key]
                if prev_state != state:
                    edge_reasons[edge_pair].add("conflicting_edge_states")
                    logger.warning(
                        "Conflicting edge states on %s -> %s for event (%s, %s): %s vs %s.",
                        parent_name, child_name, tree_id, gd_id, prev_state, state,
                    )
                continue

            seen_event_edges[dedup_key] = (state, reason)
            if state in DUAL_COPY_EDGE_STATES:
                node_edge_counts[child_name][state] += 1
            else:
                edge_reasons[edge_pair].add(reason or f"undeterminable_{state}")

    all_nodes = sorted(
        set(gd_birth_sets.keys()) | set(node_edge_counts.keys()),
        key=lambda name: (-node_sort_key(name), str(name)),
    )

    rows = []
    for node in all_nodes:
        c22 = node_edge_counts[node][EDGE_STATE_2_2]
        c21 = node_edge_counts[node][EDGE_STATE_2_1]
        c20 = node_edge_counts[node][EDGE_STATE_2_0]
        rows.append(
            {
                "Node": node,
                "Mode": "parsimony",
                "GD event count": len(gd_birth_sets.get(node, set())),
                "Node loss count": c21 + c20,
                "P2_2": c22,
                "P2_1": c21,
                "P2_0": c20,
            }
        )

    # Edge conservation check:
    # P2_2(child) + P2_1(child) + P2_0(child) == P2_2(parent) + GD event count(parent)
    edges_to_check = all_tree_edges if tree is not None else sorted(
        e for e in observed_edges if e[0] != LOSS_TYPE_NA
    )
    edge_checks = []
    undeterminable_edges = []
    violations = []
    for parent_name, child_name in edges_to_check:
        child_counts = node_edge_counts.get(
            child_name, {EDGE_STATE_2_2: 0, EDGE_STATE_2_1: 0, EDGE_STATE_2_0: 0}
        )
        parent_counts = node_edge_counts.get(
            parent_name, {EDGE_STATE_2_2: 0, EDGE_STATE_2_1: 0, EDGE_STATE_2_0: 0}
        )
        lhs = child_counts[EDGE_STATE_2_2] + child_counts[EDGE_STATE_2_1] + child_counts[EDGE_STATE_2_0]
        rhs = parent_counts[EDGE_STATE_2_2] + len(gd_birth_sets.get(parent_name, set()))
        reasons = sorted(edge_reasons.get((parent_name, child_name), set()) | global_reasons)
        determinable = not reasons
        conserved = lhs == rhs
        entry = {
            "parent": parent_name,
            "child": child_name,
            "lhs": lhs,
            "rhs": rhs,
            "determinable": determinable,
            "conserved": conserved,
            "reasons": reasons,
        }
        edge_checks.append(entry)
        if not determinable:
            undeterminable_edges.append(entry)
            if not conserved:
                logger.info(
                    "Edge conservation undeterminable on %s -> %s (child=%d, parent=%d): %s",
                    parent_name, child_name, lhs, rhs, ",".join(reasons),
                )
        elif not conserved:
            violations.append(entry)
            logger.warning(
                "Edge conservation mismatch on %s -> %s: "
                "P2_2+P2_1+P2_0(child)=%d != P2_2+GD(parent)=%d",
                parent_name, child_name, lhs, rhs,
            )

    conservation_report = {
        "edges": edge_checks,
        "all_conserved": (not violations) and (not undeterminable_edges or all(e["conserved"] for e in edge_checks)),
        "determinable_all_conserved": not violations,
        "undeterminable_edges": undeterminable_edges,
        "violations": violations,
        "global_reasons": sorted(global_reasons),
    }
    return rows, conservation_report


def write_gd_loss_node_summary_tsv(
    records,
    output_file="gd_loss_node_summary.tsv",
    node_count_mode="parsimony",
    sptree=None,
    numed_sptree_path="numed_sptree.nwk",
):
    """Write per-edge dual-copy state summary (P2_2, P2_1, P2_0) and check conservation."""
    _check_count_mode(node_count_mode)
    if not records:
        pd.DataFrame(columns=NODE_SUMMARY_COLUMNS).to_csv(output_file, sep="\t", index=False)
        logger.info("Node summary TSV generated: %s", output_file)
        return {
            "edges": [],
            "all_conserved": True,
            "determinable_all_conserved": True,
            "undeterminable_edges": [],
            "violations": [],
            "global_reasons": [],
        }

    rows, conservation_report = summarize_directed_edge_states(
        records,
        sptree=sptree,
        numed_sptree_path=numed_sptree_path,
    )
    pd.DataFrame(rows, columns=NODE_SUMMARY_COLUMNS).to_csv(output_file, sep="\t", index=False)
    logger.info("Node summary TSV generated: %s", output_file)
    return conservation_report



# ======================================================
# Section 7: CLI Entry Point
# ======================================================

if __name__ == "__main__":
    # One interface: running this module directly is the same as `PhyloTracer GD_Loss_Tracker ...`
    # (input checks, skipped_trees.tsv, run_info.json and exit codes included).
    import sys

    from phylotracer.Phylo_Tracer import main

    sys.argv = [sys.argv[0], "GD_Loss_Tracker"] + sys.argv[1:]
    main()
