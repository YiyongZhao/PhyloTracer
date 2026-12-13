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

from phylotracer.input_checks import InputError, extend_skipped_trees, record_skipped_tree
from phylotracer.parallel import map_ordered, run_one_tree, set_worker_context, worker_context
from phylotracer import (
    read_phylo_tree,
    rename_input_tre,
    get_species_set,
    find_dup_node,
    get_node_support,
    infer_support_scale,
    num_tre_node,
    annotate_gene_tree,
    map_species_set_to_node,
    parse_loss_path,
    parse_node_number,
)
from phylotracer.GD_Detector import drop_species_specific_duplications

# ======================================================
# Constants
# ======================================================

LOSS_TYPE_2_2 = "2_2"  # Terminal presence in both GD child lineages
LOSS_TYPE_2_1 = "2_1"  # Path 2->1; terminal presence in one GD child
LOSS_TYPE_2_0 = "2_0"  # Path 2->0; terminal absence from both GD children
LOSS_TYPE_1_0 = "1_0"  # Path 1->0 only; not a terminal classification
LOSS_TYPE_NA = "NA"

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


def identify_loss_detail(path_str: str):
    """Parse one loss path and return node-level copy-loss transitions.

    Returns tuples of ``(node_name, loss_type)`` where ``loss_type`` is one of
    ``2_0``, ``2_1`` or ``1_0``. The node is the node reached after the copy
    number decreases.
    """
    parsed_steps = parse_loss_path(path_str)
    if not parsed_steps:
        return []

    losses = []
    for idx in range(1, len(parsed_steps)):
        _, prev_copy = parsed_steps[idx - 1]
        curr_node, curr_copy = parsed_steps[idx]

        loss_type = classify_copy_transition(prev_copy, curr_copy)
        if loss_type != LOSS_TYPE_NA:
            losses.append((curr_node, loss_type))
    return losses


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


def get_maptree_internal_node_name_set(node, sptree):
    sps = get_species_set(node)

    node1 = node.up
    map_nodename1 = get_maptree_name(sptree, get_species_set(node1))
    map_node1 = sptree & map_nodename1

    names = []
    for i in sps:
        clade = sptree & i
        path = get_two_nodes_path_str(clade, map_node1)
        names += path

    # Node copy-state on path annotations must stay in biological range {0,1,2},
    # so each child-side clade contributes at most one vote per internal node.
    return set(names)


def get_two_subclade_maptree_node_name_lst(max_clade, sptree):
    clade_up = max_clade.get_children()[0]
    clade_up_set = get_maptree_internal_node_name_set(clade_up, sptree)
    clade_down = max_clade.get_children()[1]
    clade_down_set = get_maptree_internal_node_name_set(clade_down, sptree)
    up_down_lst = list(clade_up_set) + list(clade_down_set)
    return up_down_lst


def get_maptree_internal_node_name_count_dic(
    max_clade,
    max_clade2sp,
    sptree,
):
    up_down_lst = get_two_subclade_maptree_node_name_lst(max_clade, sptree)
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
    )
    dup_nodes = drop_species_specific_duplications(dup_nodes, renamed_sptree)
    support_scale = infer_support_scale(genetree)

    gd_id = gd_id_start

    for dup_node in dup_nodes:
        sp = get_species_set(dup_node)

        max_clade2sp = map_species_set_to_node(renamed_sptree,sp)
        
        gd_node_name = max_clade2sp.name

        voucher_to_pretty_path = {}
        voucher_to_raw_path = {}
        if len(sp) > 1:
            count_dic, _ = get_maptree_internal_node_name_count_dic(
                dup_node,
                max_clade2sp,
                renamed_sptree,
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
        mode_normalized = node_count_mode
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
            # sorted by the user's gene names: the renamed IDs follow the --input_imap line order (WD1-05)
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

        if mode_normalized == "parsimony":
            pending_rows = infer_parsimony_transition_keys(
                pending_rows,
                max_clade2sp,
                voucher2taxa_dic,
                min_support_species=parsimony_min_support_species,
            )
        else:
            for row in pending_rows:
                row["effective_transition_keys"] = row["raw_transition_keys"]
                copy_keys = row.get("copy_transition_keys")
                row["effective_copy_keys"] = (
                    list(copy_keys) if copy_keys is not None
                    else [(node, t, LOSS_TYPE_NA) for node, t in row["raw_transition_keys"]]
                )

        for row in pending_rows:
            effective_keys = row.get("effective_transition_keys", [])
            row["effective_transition_keys_for_export"] = effective_keys
            row["effective_copy_keys_for_export"] = row.pop("effective_copy_keys", [])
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
    tree is skipped (recorded in skipped_trees.tsv).
    """
    t = read_phylo_tree(tre_path)

    if len(t.children) != 2:
        record_skipped_tree(
            tre_id, tre_path, "GD_Loss_Tracker",
            f"the root has {len(t.children)} children; GD_Loss_Tracker needs a rooted "
            "(bifurcating root) gene tree, e.g. the output of Phylo_Rooter",
            category="unrooted_gene_tree",
        )
        return None
    renamed_sptree = context["renamed_sptree"]
    t1 = rename_input_tre(t, context["gene2new_named_gene_dic"])
    # Same postorder node names (N0, N1, ...) as GD_Detector, so that
    # Tree ID + GD node identifies one duplication in both outputs.
    num_tre_node(t1)
    annotate_gene_tree(t1, renamed_sptree)
    records, path_info_list, next_gd_id = get_path_str_with_count_num_lst(
        tre_id,
        1,
        t1,
        renamed_sptree,
        context["new_named_gene2gene_dic"],
        context["voucher2taxa_dic"],
        **context["options"],
    )
    return records, path_info_list, next_gd_id - 1


def _loss_tree_task(item):
    """One tree in a worker process: ``(tree_id, result or None, skipped-tree rows)``."""
    tre_id, tre_path = item
    context = worker_context(__name__)
    result, rows = run_one_tree(
        lambda: loss_records_for_tree(tre_id, tre_path, context), tre_id, tre_path, "GD_Loss_Tracker",
    )
    return tre_id, result, rows

# ======================================================
# Section 6: Sorting and Excel Reporting
# ======================================================
def summarize_event_level_loss(records, node_count_mode="parsimony"):
    """Build event-level loss-node and loss-pattern labels for export."""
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


def write_gd_loss_events_tsv(records, output_file="gd_loss_events.tsv", node_count_mode="parsimony"):
    """Write one row per copy-resolved loss event.

    An event is ``Tree ID + GD ID + Loss node + Loss type + Lost copy`` taken
    from the mode-specific effective assignments (the same assignments behind
    ``gd_loss_node_summary.tsv``), including terminal-species events. ``A`` and
    ``B`` are the two GD child lineages listed in ``gd_loss.csv`` as
    ``GD subclade A genes`` / ``GD subclade B genes``; the labels are local to
    one GD and must not be compared across GD events.
    """
    columns = [
        "Tree ID", "GD ID", "GD node", "GD burst node", "Count mode", "Loss node", "Loss type",
        "Lost copy", "Retained copy", "N affected species", "Affected species",
        "Affected species absent from family", "Retained copy genes",
    ]
    events = {}
    for rec in records:
        tre_id = str(rec.get("tre_id", LOSS_TYPE_NA))
        gd_id = str(rec.get("gd_id", LOSS_TYPE_NA))
        burst = str(rec.get("gd_level_name", LOSS_TYPE_NA))
        gd_node = str(rec.get("gd_gene_tree_node", LOSS_TYPE_NA))
        species = str(rec.get("species_display", LOSS_TYPE_NA))
        unobserved = str(rec.get("loss_confidence", "")).startswith("unobserved_in_family")
        for node_name, loss_type, lost_copy in rec.get("effective_copy_keys_for_export", []) or []:
            key = (tre_id, gd_id, gd_node, burst, str(node_name), str(loss_type), str(lost_copy))
            ev = events.setdefault(key, {"species": [], "absent": [], "genes": []})
            if species not in ev["species"]:
                ev["species"].append(species)
                if unobserved:
                    ev["absent"].append(species)
                if loss_type == LOSS_TYPE_2_1 and lost_copy in (LOST_COPY_A, LOST_COPY_B):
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

    df = pd.DataFrame(rows, columns=columns)
    if not df.empty:
        df["_gd"] = pd.to_numeric(df["GD ID"], errors="coerce").fillna(SORT_SENTINEL)
        df["_node"] = df["Loss node"].map(node_sort_key)
        df = df.sort_values(["Tree ID", "_gd", "_node", "Loss node", "Loss type", "Lost copy"], kind="stable")
        df = df.drop(columns=["_gd", "_node"])
    df.to_csv(output_file, sep="\t", index=False)
    logger.info("Copy-resolved loss event TSV generated: %s", output_file)


def write_gd_loss_node_summary_tsv(records, output_file="gd_loss_node_summary.tsv", node_count_mode="parsimony"):
    """Write node-level GD-loss summary for the selected counting mode.

    The table mirrors the statistics used by ``GD_Loss_Visualizer``:

    - ``GD event count`` is the number of unique GD events born at the node.
    - ``Node loss count`` and mode-specific ``P2_0/P2_1/P1_0`` or
      ``C2_0/C2_1/C1_0`` summarize node-level loss transitions. In accumulate
      mode, every species path transition is counted. In parsimony mode, shared
      events are collapsed by
      ``Tree ID + GD ID + Node + Type``.
    """
    mode = str(node_count_mode or "parsimony").strip().lower()
    if mode not in {"parsimony", "accumulate"}:
        mode = "parsimony"

    if not records:
        prefix = "P" if str(node_count_mode or "parsimony").strip().lower() == "parsimony" else "C"
        pd.DataFrame(
            columns=[
                "Node", "Mode", "GD event count", "Node loss count",
                f"{prefix}2_0", f"{prefix}2_1", f"{prefix}1_0",
            ]
        ).to_csv(output_file, sep="\t", index=False)
        logger.info("Node summary TSV generated: %s", output_file)
        return

    gd_birth_sets = defaultdict(set)
    node_loss_counts = defaultdict(lambda: {LOSS_TYPE_2_0: 0, LOSS_TYPE_2_1: 0, LOSS_TYPE_1_0: 0})
    seen_parsimony_events = set()

    for rec in records:
        tree_id = str(rec.get("tre_id", LOSS_TYPE_NA))
        gd_id = str(rec.get("gd_id", LOSS_TYPE_NA))
        event_key = (tree_id, gd_id)
        birth_node = str(rec.get("gd_level_name", LOSS_TYPE_NA))
        if birth_node and birth_node != LOSS_TYPE_NA:
            gd_birth_sets[birth_node].add(event_key)

        events = rec.get("effective_transition_keys_for_export", []) or []
        for node_name, transition_type in events:
            transition_type = str(transition_type).replace("-", "_")
            if transition_type not in {LOSS_TYPE_2_0, LOSS_TYPE_2_1, LOSS_TYPE_1_0}:
                continue
            if mode == "parsimony":
                logical_event = (tree_id, gd_id, node_name, transition_type)
                if logical_event in seen_parsimony_events:
                    continue
                seen_parsimony_events.add(logical_event)
            node_loss_counts[node_name][transition_type] += 1

    # Species (terminal) rows first in name order, then internal nodes from the
    # highest S number down. The name is part of the key: species rows share
    # one sort value, and without it their order followed PYTHONHASHSEED.
    all_nodes = sorted(
        set(gd_birth_sets.keys()) | set(node_loss_counts.keys()),
        key=lambda name: (-node_sort_key(name), str(name)),
    )

    rows = []
    count_prefix = "P" if mode == "parsimony" else "C"
    for node in all_nodes:
        c20 = node_loss_counts[node][LOSS_TYPE_2_0]
        c21 = node_loss_counts[node][LOSS_TYPE_2_1]
        c10 = node_loss_counts[node][LOSS_TYPE_1_0]
        rows.append(
            {
                "Node": node,
                "Mode": mode,
                "GD event count": len(gd_birth_sets.get(node, set())),
                "Node loss count": c20 + c21 + c10,
                f"{count_prefix}2_0": c20,
                f"{count_prefix}2_1": c21,
                f"{count_prefix}1_0": c10,
            }
        )

    pd.DataFrame(rows).to_csv(output_file, sep="\t", index=False)
    logger.info("Node summary TSV generated: %s", output_file)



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
