"""
Gene duplication detection and reporting for the PhyloTracer pipeline.

This module identifies duplication clades in gene trees relative to a species
framework, classifies duplication patterns, and writes detailed summaries for
phylogenomic interpretation.
"""
from __future__ import annotations

import logging
import re
from collections import Counter

logger = logging.getLogger(__name__)

import pandas as pd
from tqdm import tqdm

from phylotracer.input_checks import describe_exception, record_skipped_tree
from phylotracer.parallel import map_ordered
from phylotracer import cross_run
from phylotracer import (
    SpeciesTreeLookup,
    read_phylo_tree,
    rename_input_tre,
    num_tre_node,
    annotate_gene_tree,
    find_dup_node,
    get_node_support,
    infer_support_scale,
    get_species_set,
    map_species_set_to_node,
    get_gene_pairs,
)
from phylotracer.gd_ils_check import ILS_UNCERTAIN, classify_gd_ils_checked

# ======================================================
# Section 1: Duplication Detection and Reporting
# ======================================================


def drop_species_specific_duplications(dup_nodes, species_tree, lookup=None) -> list:
    """Remove duplications that map to a species-tree leaf.

    A GD in PhyloTracer is a duplication mapped to an internal species-tree
    node: its type (A/B descendant lineages) and its loss paths (traced from
    the mapped node to the descendant species) are defined only there. A node
    mapped to a leaf is a species-specific duplication (only one species below
    it), which ``find_dup_node`` can return when ``--dup_species_num`` is 1.
    GD_Detector and GD_Loss_Tracker both apply this rule, so they report the
    same duplications for the same trees and thresholds.
    """
    find = species_tree.__and__ if lookup is None else lookup.find
    return [n for n in dup_nodes if not find(n.map).is_leaf()]


def write_gene_duplication_results(
    output_file: str,
    tree_paths: dict,
    duplication_support_threshold: int,
    subclade_support_threshold: int,
    duplicated_species_percentage_threshold: float,
    duplicated_species_count_threshold: int,
    species_tree: object,
    gene_to_new_name: dict,
    new_name_to_gene: dict,
    voucher_to_taxa: dict,
    max_topology_distance: int,
    gdtype_mode: str = "relaxed",
    threads: int = 1,
    ils_check: bool = False,
    lineage_index=None,
) -> None:
    """
    Detect gene duplications and write detailed and summary outputs.

    Parameters
    ----------
    output_file : str
        Path to the duplication result table.
    tree_paths : dict
        Mapping from tree identifiers to file paths.
    duplication_support_threshold : int
        Minimum support required for a duplication node.
    subclade_support_threshold : int
        Minimum support required for subclade validation.
    duplicated_species_percentage_threshold : float
        Minimum duplicated species proportion for GD classification.
    duplicated_species_count_threshold : int
        Minimum duplicated species count for GD classification.
    species_tree : object
        Species tree object used for reconciliation.
    gene_to_new_name : dict
        Mapping from original gene identifiers to renamed identifiers.
    new_name_to_gene : dict
        Mapping from renamed identifiers to original gene identifiers.
    voucher_to_taxa : dict
        Mapping from voucher identifiers to taxa labels.
    max_topology_distance : int
        Maximum allowed topological deviation for model classification.
    threads : int
        Number of worker processes. Trees are analysed independently and
        collected in input order; the output does not depend on this value.
    ils_check : bool
        Append the columns ``gd_type_ils_checked`` and ``ils_check_note``
        (``gd_ils_check``) and summarize the checked types by node.

    Returns
    -------
    None

    Assumptions
    -----------
    Gene trees are compatible with the species tree and ETE utilities.
    """
    logger.info("=== Gene Duplication Detection Configuration ===")
    logger.info("GD node support threshold: %s", duplication_support_threshold)
    logger.info("Subclade support threshold: %s", subclade_support_threshold)
    logger.info("Minimum duplicated species count: %s", duplicated_species_count_threshold)
    logger.info("Duplicated species percentage threshold: %s", duplicated_species_percentage_threshold)
    logger.info("Maximum variance of deepth: %s", max_topology_distance)
    logger.info("GD type assignment mode: %s", gdtype_mode)
    logger.info("===============================================")

    gd_type_dict: dict[str, list[str]] = {}
    checked_types = (("AABB", "AXBB", "AABX", "Complex", ILS_UNCERTAIN)
                     if ils_check and gdtype_mode == "relaxed" else ())
    checked_counts = Counter()
    gd_clade_count: dict[str, int] = {}
    gd_num_dict: dict[str, int] = {}
    gd_clades_with_gd: dict[str, int] = {}

    gd_num = 1
    pbar = tqdm(total=len(tree_paths), desc="Processing trees", unit="tree")

    from contextlib import nullcontext
    index_file = (open("duplication_ids.jsonl", "w", encoding="utf-8")
                  if lineage_index is not None else nullcontext())
    with index_file as index_out, open(output_file, "w") as fout:
        fout.write(
            "#tree_ID\tgd_id\tgd_support\tgene1\tgene2\t"
            "level\tspecies\tGD_dup_sps\tdup_ratio\tgd_type\tcomment\t"
            "gd_node\tsingle_copy_lineage"
            + ("\tgd_type_ils_checked\tils_check_note" if ils_check else "")
            + "\n"
        )

        # One tree is analysed as a whole and only then added to the tables,
        # so a tree that fails leaves no partial rows behind. GD numbers are
        # assigned here, in input order, whatever the number of processes.
        results = map_ordered(
            _analyse_tree_task,
            list(tree_paths.items()),
            threads=threads,
            initializer=_init_detection_worker,
            initargs=((
                species_tree,
                gene_to_new_name,
                new_name_to_gene,
                voucher_to_taxa,
                duplication_support_threshold,
                subclade_support_threshold,
                duplicated_species_count_threshold,
                duplicated_species_percentage_threshold,
                max_topology_distance,
                gdtype_mode,
                ils_check,
            ),),
        )
        for tree_id, tree_path, result, failure in results:
            pbar.set_description(f"Processed {tree_id}")
            if failure is not None or result["skip_reason"]:
                if failure is not None:
                    # an exception: not an expected input problem
                    record_skipped_tree(tree_id, tree_path, "GD_Detector", failure)
                else:
                    record_skipped_tree(tree_id, tree_path, "GD_Detector", result["skip_reason"],
                                        category="unrooted_gene_tree")
                pbar.update()
                continue

            for level in result["clade_levels"]:
                gd_clade_count[level] = gd_clade_count.get(level, 0) + 1
            for level in result["gd_clade_levels"]:
                gd_clades_with_gd[level] = gd_clades_with_gd.get(level, 0) + 1
            for i, (level, gd_type_for_output, row_tails) in enumerate(result["gd_events"]):
                if index_out is not None or checked_types:
                    node, identity, checked = result["identities"][i]
                if checked_types:
                    # Count the local classification once per GD, before expanding its gene pairs.
                    checked_counts[level, checked] += 1
                if index_out is not None:
                    first = lineage_index[level]["lineage_1"]
                    cross_run.write_event(index_out, tree_id, gd_num, level, identity, gene_node=node,
                                          stable_type=cross_run.canonical_type(gd_type_for_output, first),
                                          stable_ils_type=cross_run.canonical_type(checked, first))
                gd_num_dict[level] = gd_num_dict.get(level, 0) + 1
                gd_type_dict.setdefault(level, []).append(gd_type_for_output)
                for tail in row_tails:
                    fout.write(f"{tree_id}\t{gd_num}\t{tail}\n")
                gd_num += 1
            pbar.update()
        pbar.close()

    rows = []

    for node_name in gd_clade_count:
        gd_num = gd_num_dict.get(node_name, 0)
        clade_count = gd_clade_count[node_name]
        ratio = gd_num / clade_count if clade_count else 0
        ratio_str = f"{ratio * 100:.2f}%" if ratio else "0.00%"
        clades_with_gd = gd_clades_with_gd.get(node_name, 0)
        clade_ratio = clades_with_gd / clade_count if clade_count else 0

        type_counter = Counter(gd_type_dict.get(node_name, []))

        rows.append(
            {
                "Newick_label": node_name,
                "GD": gd_num,
                "NUM": clade_count,
                "GD_ratio": ratio_str,
                "GD_clades": clades_with_gd,
                "GD_clade_ratio": f"{clade_ratio * 100:.2f}%",
                "AABB": type_counter.get("AABB", 0),
                "AXBB": type_counter.get("AXBB", 0),
                "AABX": type_counter.get("AABX", 0),
                "Complex": type_counter.get("Complex", 0),
                **{f"{label}_ils_checked": checked_counts[node_name, label] for label in checked_types},
            }
        )

    # Explicit columns: with no mapped clade at all (every tree skipped, or an
    # empty list) the table is written with its header only instead of failing.
    df = pd.DataFrame(
        rows,
        columns=["Newick_label", "GD", "NUM", "GD_ratio", "GD_clades", "GD_clade_ratio",
                 "AABB", "AXBB", "AABX", "Complex", *[f"{label}_ils_checked" for label in checked_types]],
    )
    if df.empty:
        logger.warning(
            "No gene tree contributed to the GD summary (%d listed); "
            "gd_type_%s.tsv holds the header only.", len(tree_paths), gdtype_mode,
        )

    def _safe_sort_key(name):
        m = re.match(r'^([A-Za-z]*)(\d+)(.*)$', name or '')
        if m:
            return (m.group(1), int(m.group(2)), m.group(3))
        return (name or '', 0, '')

    df = df.sort_values("Newick_label", key=lambda x: x.map(_safe_sort_key))
    df.to_csv(f"gd_type_{gdtype_mode}.tsv", sep="\t", index=False)


_DETECTION_ARGUMENTS: list = []


def _init_detection_worker(arguments):
    """Store the arguments shared by all trees; runs once per worker process."""
    del _DETECTION_ARGUMENTS[:]
    _DETECTION_ARGUMENTS.extend(arguments)


def _analyse_tree_task(item):
    """Analyse one tree; returns ``(tree_id, tree_path, result, failure)``."""
    tree_id, tree_path = item
    try:
        return tree_id, tree_path, analyse_gene_tree(tree_path, *_DETECTION_ARGUMENTS, family=tree_id), None
    except Exception as exc:
        return tree_id, tree_path, None, describe_exception(exc)


def analyse_gene_tree(
    tree_path: str,
    species_tree: object,
    gene_to_new_name: dict,
    new_name_to_gene: dict,
    voucher_to_taxa: dict,
    duplication_support_threshold: float,
    subclade_support_threshold: float,
    duplicated_species_count_threshold: int,
    duplicated_species_percentage_threshold: float,
    max_topology_distance: int,
    gdtype_mode: str = "relaxed",
    ils_check: bool = False,
    family=None,
) -> dict:
    """Detect and type the duplications of one gene tree.

    Returns a dictionary with

    ``skip_reason``
        ``None``, or why the tree is not analysed (its root is not bifurcating).
    ``clade_levels``
        One species-tree level per mapped clade of the gene tree (the ``NUM``
        column of ``gd_type_<mode>.tsv`` counts these).
    ``gd_clade_levels``
        One species-tree level per mapped clade (as counted in ``clade_levels``)
        that holds at least one duplication; nested duplications with the same
        mapping fall in one clade, so the clade is listed once
        (``GD_clades`` of ``gd_type_<mode>.tsv``).
    ``gd_events``
        One ``(level, gd_type, row_tails)`` triple per duplication, in postorder.
        ``row_tails`` are the result rows without the leading tree ID and GD
        number, which the caller assigns across trees.
    """
    gene_tree = read_phylo_tree(tree_path)
    gene_tree = rename_input_tre(gene_tree, gene_to_new_name)

    if len(gene_tree.children) != 2:
        return {
            "skip_reason": (
                f"the root has {len(gene_tree.children)} children; GD_Detector needs a rooted "
                "(bifurcating root) gene tree, e.g. the output of Phylo_Rooter"
            ),
            "clade_levels": [],
            "gd_clade_levels": [],
            "gd_events": [],
        }

    lookup = SpeciesTreeLookup(species_tree)
    num_tre_node(gene_tree)
    annotate_gene_tree(gene_tree, species_tree, lookup)

    dup_node_list = find_dup_node(
        gene_tree,
        species_tree,
        duplication_support_threshold,
        subclade_support_threshold,
        duplicated_species_count_threshold,
        duplicated_species_percentage_threshold,
        max_topology_distance,
        support_scale_mode="auto",
        lookup=lookup,
    )
    dup_node_list = drop_species_specific_duplications(dup_node_list, species_tree, lookup)
    support_scale = infer_support_scale(gene_tree)

    clade_levels = []
    for node in gene_tree.traverse("postorder"):
        if not hasattr(node, "map"):
            continue
        parent = node.up
        if parent and hasattr(parent, "map") and parent.map == node.map:
            continue
        level = voucher_to_taxa.get(node.map, node.map)
        if lookup.find(node.map).is_leaf():
            continue
        clade_levels.append(level)

    def _chain_top(node):
        # the mapped clade a duplication belongs to: the top of its chain of
        # nested clades with the same mapping (the unit NUM counts)
        while node.up is not None and getattr(node.up, "map", None) == node.map:
            node = node.up
        return node

    identities = []
    gd_events = []
    gd_clade_tops = {}
    for clade in dup_node_list:
        species_set = lookup.species_below(clade.map)
        child_a, child_b = clade.get_children()
        dup_species_count = len(get_species_set(child_a) & get_species_set(child_b))
        dup_ratio = dup_species_count / len(species_set) if species_set else 0

        if gdtype_mode == "strict":
            gd_type_for_output, single_copy_lineage = classify_gd_strict(
                clade,
                species_tree,
                max_topology_distance,
            )
        else:
            gd_type_for_output, single_copy_lineage = classify_gd_relaxed(clade, species_tree)
        single_copy_label = (
            voucher_to_taxa.get(single_copy_lineage, single_copy_lineage)
            if single_copy_lineage else "NA"
        )
        ils_tail = ""
        if ils_check:
            ils_tail = _ils_check_columns(clade, species_tree, dup_node_list, voucher_to_taxa)

        # Keep numerator/denominator consistent with the clade count
        # by excluding leaf-level mappings from GD ratio counting.
        level_key = voucher_to_taxa.get(clade.map, clade.map)

        gene_pairs = get_gene_pairs(clade)
        parent = clade.map if hasattr(clade, "map") else None
        level = voucher_to_taxa.get(parent, parent) if parent else "unknown"

        row_tails = []
        for sp, gene_a, gene_b in gene_pairs:
            species = voucher_to_taxa.get(sp, sp)
            row_tails.append(
                f"{get_node_support(clade, support_scale)}\t"
                f"{new_name_to_gene.get(gene_a, 'NA')}\t"
                f"{new_name_to_gene.get(gene_b, 'NA')}\t"
                f"{level}\t{species}\t"
                f"{dup_species_count}\t{dup_ratio * 100:.2f}%\t"
                f"{gd_type_for_output}\t-\t"
                f"{clade.name}\t{single_copy_label}{ils_tail}"
            )
        gd_events.append((level_key, gd_type_for_output, row_tails))
        if family is not None:
            identities.append((clade.name, cross_run.event(family, clade, new_name_to_gene),
                               ils_tail.split("\t")[1] if ils_tail else None))
        gd_clade_tops[id(_chain_top(clade))] = level_key

    return {
        "skip_reason": None,
        "clade_levels": clade_levels,
        "gd_clade_levels": list(gd_clade_tops.values()),
        "gd_events": gd_events,
        "identities": identities,
    }


# ======================================================
# Section 2: Model Classification Utilities
# ======================================================


def _ils_check_columns(clade, species_tree, dup_node_list, voucher_to_taxa) -> str:
    """Tab-prefixed ``gd_type_ils_checked`` and ``ils_check_note`` cells of one GD.

    The check is defined on the relaxed coverage code (``gd_ils_check``); the
    note names the lineage(s) it refers to, e.g. ``second_copy_in_gd_clade:S3``.
    """
    raw, lineage_a, lineage_b = _raw_model(clade, species_tree)
    label, note, lineages = classify_gd_ils_checked(clade, raw, lineage_a, lineage_b, dup_node_list)
    if lineages:
        note = note + ":" + ",".join(voucher_to_taxa.get(x, x) for x in lineages)
    return f"\t{label}\t{note}"


def normalize_model(raw_model: str) -> str:
    """
    Normalize a raw four-slot duplication model into a canonical GD type.

    Parameters
    ----------
    raw_model : str
        Raw model string in slot order ``copy1-A, copy2-A, copy1-B, copy2-B``
        (letters A/B for covered, X for not covered), or a legacy label.

    Returns
    -------
    str
        ``AABB`` (both child lineages carry both copies), ``AXBB`` (lineage A
        carries only one copy), ``AABX`` (lineage B carries only one copy) or
        ``Complex`` (anything else).

    Notes
    -----
    As in Tree2GD, A and B are the two child lineages of the mapped species-tree
    node in the order they appear in the species tree, so the AXBB/AABX split
    follows the Newick order and reverses when the species tree is written the
    other way round. The ``single_copy_lineage`` output column names the lineage
    that kept one copy by its species name or its ``S#`` node label; the lineage
    does not depend on that order, its ``S#`` label does. Legacy labels ABAB,
    ABB and AAB are mapped to AABB, AXBB and AABX.
    """
    if raw_model in ("AABB", "ABAB"):
        return "AABB"
    if raw_model in ("AXBB", "XABB", "ABB"):
        return "AXBB"
    if raw_model in ("AABX", "AAXB", "AAB"):
        return "AABX"
    return "Complex"


def order_children_by_name(n):
    c1, c2 = n.get_children()
    def key(x):
        m = x.num
        return int(m) if m else 10**18
    return (c1, c2) if key(c1) <= key(c2) else (c2, c1)


def _species_node_depth(node) -> int:
    """Topological depth of a species-tree node (root = 0)."""
    return len(node.get_ancestors())


def _single_copy_lineage(raw_model: str, lineage_a, lineage_b):
    """Name of the species-tree child lineage that kept only one copy, or None."""
    if raw_model in ("AXBB", "XABB"):
        return lineage_a.name
    if raw_model in ("AABX", "AAXB"):
        return lineage_b.name
    return None


def _raw_model(clade, species_tree, deepvar=None):
    """Raw four-slot code for one duplication node.

    For each GD copy (gene-tree child) and each child lineage (A, B) of the mapped
    species-tree node, the slot is covered when the copy contains at least one
    species of that lineage. With ``deepvar`` set (strict mode) a covered slot is
    additionally required to reach the lineage: the species-tree LCA of the
    covered species must lie at most ``deepvar`` nodes below the lineage node,
    otherwise the slot is X. Copies and lineages are assigned by species
    membership, never by child order.
    """
    map_node = species_tree & clade.map
    lineage_a, lineage_b = order_children_by_name(map_node)
    a_species = get_species_set(lineage_a)
    b_species = get_species_set(lineage_b)
    copy1, copy2 = clade.get_children()

    def slot(copy, lineage, lineage_species, letter):
        covered = get_species_set(copy) & lineage_species
        if not covered:
            return "X"
        if deepvar is None:
            return letter
        lca = map_species_set_to_node(species_tree, covered)
        if lca is None:
            return "X"
        gap = _species_node_depth(lca) - _species_node_depth(lineage)
        return letter if gap <= deepvar else "X"

    raw = (
        slot(copy1, lineage_a, a_species, "A")
        + slot(copy2, lineage_a, a_species, "A")
        + slot(copy1, lineage_b, b_species, "B")
        + slot(copy2, lineage_b, b_species, "B")
    )
    return raw, lineage_a, lineage_b


def get_model(clade: object, species_tree: object) -> str:
    """Raw relaxed model: coverage of the two child lineages by the two copies."""
    return _raw_model(clade, species_tree)[0]


def get_model_strict(clade: object, species_tree: object, deepvar: int) -> str:
    """Raw strict model: relaxed coverage plus the depth requirement.

    A covered slot becomes X when the copy reaches the lineage only through a
    clade more than ``deepvar`` nodes below the lineage node. Without gene loss
    strict and relaxed models are identical.
    """
    return _raw_model(clade, species_tree, deepvar=deepvar)[0]


def classify_gd_relaxed(clade: object, species_tree: object):
    """Return ``(gd_type, single_copy_lineage_name or None)`` in relaxed mode."""
    raw, la, lb = _raw_model(clade, species_tree)
    gd_type = normalize_model(raw)
    return gd_type, (_single_copy_lineage(raw, la, lb) if gd_type in ("AXBB", "AABX") else None)


def classify_gd_strict(clade: object, species_tree: object, deepvar: int):
    """Return ``(gd_type, single_copy_lineage_name or None)`` in strict mode."""
    raw, la, lb = _raw_model(clade, species_tree, deepvar=deepvar)
    gd_type = normalize_model(raw)
    return gd_type, (_single_copy_lineage(raw, la, lb) if gd_type in ("AXBB", "AABX") else None)


# ======================================================
# Section 3: CLI Entry Point
# ======================================================

if __name__ == "__main__":
    # One interface: running this module directly is the same as `PhyloTracer GD_Detector ...`
    # (input checks, skipped_trees.tsv, run_info.json and exit codes included).
    import sys

    from phylotracer.Phylo_Tracer import main

    sys.argv = [sys.argv[0], "GD_Detector"] + sys.argv[1:]
    main()
