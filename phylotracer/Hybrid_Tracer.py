"""
HyDe-based admixture screening for the PhyloTracer pipeline.

This module identifies candidate duplication clades, builds gene matrices,
runs HyDe analyses, and writes filtered HyDe summary results for downstream
interpretation.
"""

from __future__ import annotations

import csv
import difflib
import math
import logging
import os

logger = logging.getLogger(__name__)
from collections import Counter, defaultdict

import pandas as pd
try:
    import phyde as hd
except ImportError:
    hd = None
from Bio import SeqIO

from phylotracer import cross_run
from phylotracer import (
    SpeciesTreeLookup,
    annotate_gene_tree,
    find_dup_node,
    get_species_list,
    get_species_set,
    read_phylo_tree,
    rename_input_tre,
)
from phylotracer.GD_Detector import get_model as detector_get_model, normalize_model
from phylotracer.input_checks import InputError, skip_if_unrooted
from phylotracer.gd_diagnostics import DEFAULTS as GD_DEFAULTS

DEFAULT_GROUPS = 5


# ======================================================
# Section 1: Species Tree and Sequence Utilities
# ======================================================
def create_fasta_dict(fasta_file, gene2new_named_gene_dic):
    """
    Parse a FASTA file into a dictionary keyed by renamed gene IDs.

    Parameters
    ----------
    fasta_file : object
        Path to a FASTA file.
    gene2new_named_gene_dic : dict
        Mapping from original gene identifiers to renamed identifiers.

    Returns
    -------
    dict
        Mapping from renamed gene identifiers to sequence strings.

    Assumptions
    -----------
    All record IDs are present in ``gene2new_named_gene_dic``.
    """
    fasta_dict = {}
    for record in SeqIO.parse(fasta_file, "fasta"):
        new_id = gene2new_named_gene_dic.get(record.id)
        if new_id is None:
            logger.warning("FASTA record '%s' not found in gene-to-species mapping; skipping.", record.id)
            continue
        fasta_dict[new_id] = str(record.seq)
    return fasta_dict
def get_dynamic_basal_set_for_gd(gene_tree_species_set: set, species_tree_root: object) -> set:
    """
    Outgroup species of a gene tree, as in Phylo_Rooter: the first outgroup layer.

    Returns ``get_outgroup_layers(...)[0]`` (the smaller species clade at the
    deepest species-tree split spanned by the gene tree); a gene tree of one
    species gives that species, one with no species in the species tree an
    empty set (``Phylo_Rooter.get_dynamic_basal_set``).

    Parameters
    ----------
    gene_tree_species_set : set
        Species covered by the current gene tree.
    species_tree_root : object
        Root of the species tree.

    Returns
    -------
    set
        Candidate outgroup species set for the current gene tree.
    """
    from phylotracer.Phylo_Rooter import get_dynamic_basal_set, get_outgroup_layers

    layers = get_outgroup_layers(gene_tree_species_set, species_tree_root)
    if layers:
        return layers[0]
    return get_dynamic_basal_set(gene_tree_species_set, species_tree_root)


def get_outsps_min_distance_gene(node, sps):
    """
    Identify the closest gene in a node matching a species prefix.

    Parameters
    ----------
    node : object
        Tree node containing candidate genes.
    sps : object
        Species prefix to match.

    Returns
    -------
    object
        Gene name with minimal distance, or None if absent.

    Assumptions
    -----------
    Gene names include species identifiers as prefixes.
    """
    dic = {i.name: node.get_distance(i) for i in node if sps in i.name}
    if not dic:
        return None
    return min(dic, key=dic.get)


def get_sister_nodes(node):
    """
    Collect sister nodes along the path to the root.

    Parameters
    ----------
    node : object
        Tree node from which to traverse upward.

    Returns
    -------
    list
        List of sister nodes encountered on the path to the root.

    Assumptions
    -----------
    Tree is connected and node has a valid ancestor chain.
    """
    sister_nodes = []
    current_node = node
    while current_node and not current_node.is_root():
        sisters = current_node.get_sisters()
        if sisters:
            sister_nodes.append(sisters[0])
        current_node = current_node.up
    return sister_nodes
def get_outgroup_species_candidates_for_gd_node(gd_node_name, sptree):
    """
    Return sister-branch outgroup species candidates ordered by proximity.

    Parameters
    ----------
    gd_node_name : str
        Species-tree node name to which the GD group is mapped.
    sptree : object
        Species tree used for reconciliation.

    Returns
    -------
    list
        Candidate outgroup species ordered by topological distance.
    """
    map_t = sptree & gd_node_name
    sister_nodes = map_t.get_sisters()
    if not sister_nodes:
        return []

    sister_species = sister_nodes[0].get_leaf_names()
    if not sister_species:
        return []

    species_distances = []
    for species in sister_species:
        species_node = sptree & species
        distance = map_t.get_distance(species_node, topology_only=True)
        species_distances.append((distance, species))

    species_distances.sort(key=lambda x: (x[0], x[1]))
    return [species for _, species in species_distances]


def get_outgroup_gene(gd_clade, outgroup_species, sequences=None, original=None):
    """
    Identify the closest outgroup gene of a fixed outgroup species.

    Parameters
    ----------
    gd_clade : object
        Duplication clade in the gene tree.
    outgroup_species : str
        Fixed outgroup species for the current GD node.

    Returns
    -------
    str or None
        Closest outgroup gene name, or None if absent.

    Assumptions
    -----------
    Candidate outgroup genes are searched only in sister lineages of the GD
    clade along the path to the root.
    """
    distances = {leaf.name: gd_clade.get_distance(leaf)
                 for sister in get_sister_nodes(gd_clade) for leaf in sister.iter_leaves()
                 if leaf.name.split("_")[0] == outgroup_species}
    if not distances:
        return None
    nearest = min(distances.values())
    tied = [gene for gene, distance in distances.items() if distance <= nearest + 1e-12]
    if len(tied) == 1:
        return tied[0]

    # Prefer callable DNA, then the original identifier. Internal vouchers
    # can change when the input map is reordered. Never use a HyDe result.
    names = original or {}
    quality = {g: sum(b in "ACGT" for b in (sequences or {}).get(g, "").upper()) for g in tied}
    winner = min(tied, key=lambda g: (-quality[g], names.get(g, g)))
    logger.info("Outgroup tie at distance %.16g, callable bases %s, selected %s",
                nearest, sorted((names.get(g, g), quality[g]) for g in tied), names.get(winner, winner))
    return winner


def normalize_requested_outgroup_species(requested_outgroup_species, voucher2taxa_dic):
    """
    Resolve a user-specified outgroup species to the internal voucher name.

    Parameters
    ----------
    requested_outgroup_species : str or None
        User-provided species label, either original taxon name or voucher name.
    voucher2taxa_dic : dict
        Mapping from voucher identifiers to taxa labels.

    Returns
    -------
    str or None
        Voucher-form species name used internally, or None if not provided.
    """
    if not requested_outgroup_species:
        return None

    requested = requested_outgroup_species.strip()
    if not requested:
        return None

    if requested in voucher2taxa_dic:
        return requested

    taxa2voucher_dic = {taxa: voucher for voucher, taxa in voucher2taxa_dic.items()}
    return taxa2voucher_dic.get(requested, requested)


# ======================================================
# Section 2: Duplication Model Assignment
# ======================================================


def get_model(clade, sptree):
    """
    Assign GD type using the project-standard detector definitions.

    Parameters
    ----------
    clade : object
        Gene clade with mapped species-tree label.
    sptree : object
        Species tree used for reconciliation.

    Returns
    -------
    str
        Canonical GD type (AABB/AXBB/AABX/Complex).
    """
    return normalize_model(detector_get_model(clade, sptree))


# ======================================================
# Section 3: GD Counting and Filtering
# ======================================================


def count_elements_in_lists(data):
    """
    Count GD model labels across clades using canonical detector types.

    Parameters
    ----------
    data : dict
        Mapping from node to list of model labels.

    Returns
    -------
    dict
        Mapping from node to Counter of canonical model types.

    Assumptions
    -----------
    Input values are canonical GD types from ``GD_Detector.normalize_model``.
    """
    return {key: Counter(value) for key, value in data.items()}


def write_filter_counts(counts, target, stages=None):
    """First failing criterion per mapped duplication, before quartet selection."""
    import json
    counts.setdefault("candidates", 0)
    counts.setdefault("accepted", 0)
    with open("gd_filters.json", "w", encoding="utf-8") as stream:
        result = {"target": target or "all", "counts": counts}
        if stages is not None:
            result["events_after_initial_screen"] = stages
        json.dump(result, stream, sort_keys=True, indent=2)


def get_gd_count_dic_and_gd_type_dic(
    tre_dic,
    gene2new_named_gene_dic,
    rename_sptree,
    gd_support=50,
    subclade_support=0,
    dup_species_num=GD_DEFAULTS["dup_species_num"],
    dup_species_proportion=0,
    deepvar=GD_DEFAULTS["max_topology_distance"],
    audit=None,
    audit_target=None,
    stages=None,
):
    """
    Collect duplication counts and model types across gene trees.

    Parameters
    ----------
    tre_dic : dict
        Mapping from tree IDs to file paths.
    gene2new_named_gene_dic : dict
        Mapping from gene identifiers to renamed identifiers.
    rename_sptree : object
        Renamed species tree used for mapping.
    gd_support, subclade_support, dup_species_num, dup_species_proportion, deepvar
        Require one shared species and impose no depth limit by default.
    Returns
    -------
    tuple
        (gd_count_dic, gd_type_dic) dictionaries.

    Assumptions
    -----------
    Duplication nodes are detected by ``find_dup_node`` with these thresholds
    and the tree-level support rule (``infer_support_scale``). Unrooted trees
    (root with more than two children) are skipped (``unrooted_gene_tree``).
    """

    gd_num = 0
    gd_count_dic = {}
    gd_type_dic = {}
    untyped = []
    species_lookup = SpeciesTreeLookup(rename_sptree)
    for tre_id, tre_path in tre_dic.items():
        t = read_phylo_tree(tre_path)
        # duplications, their child clades and the outgroup gene are read from the root:
        # an unrooted tree (root with > 2 children) is skipped and listed in skipped_trees.tsv
        if skip_if_unrooted(t, tre_id, tre_path, "Hybrid_Tracer"):
            continue
        t1 = rename_input_tre(t, gene2new_named_gene_dic)
        lookup = species_lookup.for_family()
        annotate_gene_tree(t1, rename_sptree, lookup)
        gds = find_dup_node(
            t1,
            rename_sptree,
            gd_support=gd_support,
            clade_support=subclade_support,
            dup_species_num=dup_species_num,
            dup_species_percent=dup_species_proportion,
            max_topology_distance=deepvar, audit=audit, audit_target=audit_target, lookup=lookup,
        )

        for gd in gds:
            mapped_node = rename_sptree & gd.map
            track = stages is not None and (audit_target is None or audit_target == gd.map)
            if len(get_species_set(mapped_node)) < 2 or len(mapped_node.get_children()) < 2:
                if track:
                    stages["excluded_nonbranching"] += 1
                continue
            try:
                type_str = get_model(gd, rename_sptree)
            except Exception as exc:
                if track:
                    stages["excluded_untyped"] += 1
                untyped.append((tre_id, gd.map, f"{type(exc).__name__}: {exc}"))
                continue
            if gd.map in gd_count_dic:
                gd_count_dic[gd.map].append((tre_id + "-" + str(gd_num), gd))
                gd_type_dic[gd.map].append(type_str)
            else:
                gd_count_dic[gd.map] = [(tre_id + "-" + str(gd_num), gd)]
                gd_type_dic[gd.map] = [type_str]
            gd_num += 1
    if untyped:
        logger.warning(
            "Hybrid_Tracer: %d duplication node(s) could not be typed and were left out of the HyDe gene sets; "
            "first: %s",
            len(untyped),
            "; ".join(f"{t} at {m} ({e})" for t, m, e in untyped[:5]),
        )
    return gd_count_dic, gd_type_dic


def get_process_gd_clade(gd_type_dic, gd_count_dic, stages=None, target=None):
    """
    Filter GD clades based on model composition thresholds.

    Parameters
    ----------
    gd_type_dic : dict
        Mapping from clade to model type counters.
    gd_count_dic : dict
        Mapping from clade to GD event lists.

    Returns
    -------
    list
        List of filtered GD clades with event lists.

    Assumptions
    -----------
    Require at least ten typed events and at least 10% asymmetric retention.
    """
    gd_clade = []
    for k, v in gd_type_dic.items():
        asymmetric_num = v.get("AXBB", 0) + v.get("AABX", 0)
        total_num = asymmetric_num + v.get("AABB", 0)
        if total_num < 10:
            reason = "excluded_node_count"
        elif asymmetric_num / total_num < 0.1:
            reason = "excluded_node_asymmetry"
        else:
            reason = "retained"
            gd_clade.append((k, gd_count_dic[k]))
        if stages is not None and (target is None or k == target):
            stages[reason] += len(gd_count_dic[k])
    return gd_clade


# ======================================================
# Section 4: HyDe Output Formatting
# ======================================================


def write_unified_gene_matrix_csv(gene_matrices_data, voucher2taxa_dic, new_named_gene2gene_dic, output_file="hyde_gene_matrices_unified.csv"):
    """
    Write all GD event gene matrices to a unified CSV file with original gene IDs.

    Parameters
    ----------
    gene_matrices_data : list
        List of dictionaries containing matrix data for each GD event.
    voucher2taxa_dic : dict
        Mapping from voucher names to taxa names.
    new_named_gene2gene_dic : dict
        Reverse mapping from renamed gene IDs to original gene IDs.
    output_file : str
        Output CSV file path.

    Returns
    -------
    None

    Assumptions
    -----------
    Each dictionary in gene_matrices_data contains keys: gd_node, gd_event_id,
    tree_id, outgroup_species, and matrix (pd.DataFrame).
    """
    if not gene_matrices_data:
        logger.warning("No gene matrix data to write.")
        return

    # Nested duplications can give a few very wide rows. Pad on disk so we
    # never materialize a dense table of every species times the widest GD.
    width = max(item["matrix"].shape[1] for item in gene_matrices_data)
    count = 0
    with open(output_file, "w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["gd_node", "gd_event_id", "tree_id", "outgroup", "species"] +
                        [f"ortholog_group_{i+1}" for i in range(width)])
        for data in gene_matrices_data:
            matrix = data["matrix"]
            out = data["outgroup_species"]
            prefix = [data["gd_node"], data["gd_event_id"], data["tree_id"],
                      voucher2taxa_dic.get(out, out)]
            padding = [""] * (width - matrix.shape[1])
            for species, values in zip(matrix.index, matrix.to_numpy(copy=False)):
                genes = ["-" if g == "-" else new_named_gene2gene_dic.get(g, g) for g in values]
                writer.writerow(prefix + [voucher2taxa_dic.get(species, species)] + genes + padding)
                count += 1
    logger.info("Unified gene matrix saved: %s (%d rows, %d GD events)",
                output_file, count, len(gene_matrices_data))


def write_out(out, triple, outfile, outgroup_species=None):
    """
    Write a HyDe result record to an output file.

    Parameters
    ----------
    out : dict
        HyDe result dictionary.
    triple : tuple
        Taxon triple tuple.
    outfile : object
        Open file handle for output.

    Returns
    -------
    None

    Assumptions
    -----------
    HyDe output dictionary contains required keys.
    """
    row_values = []
    if outgroup_species is not None:
        row_values.append(str(outgroup_species))

    row_values.extend([str(triple[0]), str(triple[1]), str(triple[2])])
    row_values.extend(
        str(out[key]) for key in [
            "Zscore", "Pvalue", "Gamma", "AAAA", "AAAB", "AABA", "AABB", "AABC",
            "ABAA", "ABAB", "ABAC", "ABBA", "BAAA", "ABBC", "CABC", "BACA", "BCAA", "ABCD",
        ]
    )
    outfile.write("\t".join(row_values) + "\n")


# ======================================================
# Section 5: HyDe Processing Pipeline
# ======================================================


def write_summary_report(summary_path, overall_stats, per_node_stats):
    """Write a compact run summary for Hybrid_Tracer outputs."""
    with open(summary_path, "w") as out:
        out.write("metric	value\n")
        for key in [
            "gd_nodes_detected",
            "gd_nodes_processed",
            "gd_events_total",
            "gd_events_skipped_no_outgroup",
            "hyde_triples_tested",
            "hyde_triples_filtered",
        ]:
            out.write(f"{key}\t{overall_stats.get(key, 0)}\n")
        out.write(f"hyde_filter\tBenjamini-Hochberg FDR q={HYDE_FDR_Q} over all tests of the run\n")
        out.write(
            "interpretation\tSignificant HyDe results indicate site patterns compatible with admixture. "
            "Such signals may also occur without an allopolyploid origin. Interpret them alongside "
            "gene-tree topology, duplication history and independent genomic evidence.\n"
        )
        out.write("\nnode	gd_events	skipped_no_outgroup	hyde_triples	filtered_triples	note\n")
        for node_name, stats in per_node_stats.items():
            out.write(
                f"{node_name}\t{stats.get('gd_events', 0)}\t{stats.get('skipped_no_outgroup', 0)}\t"
                f"{stats.get('hyde_triples', 0)}\t{stats.get('filtered_triples', 0)}\t"
                f"{'; '.join(stats.get('notes', [])) or '-'}\n"
            )


def event_batches(events, count, original):
    """Preserve pooled order. Split multiple batches by actual daughter membership."""
    if count == 1:
        return [events]

    def key(event):
        event_id, node = event
        return event_id.rsplit("-", 1)[0], sorted(cross_run.daughters(node, original))

    ordered = sorted(events, key=key)
    width, extra = divmod(len(ordered), count)
    batches = []
    start = 0
    for i in range(min(count, len(events))):
        end = start + width + (i < extra)
        batches.append(ordered[start:end])
        start = end
    return batches


def write_event_assignment_report(assignments_path, event_assignments, grouped=False):
    """Write per-event outgroup assignment details for traceability."""
    with open(assignments_path, "w") as out:
        header = "gd_node\tgd_event_id\ttree_id\tstatus\toutgroup\tcandidates"
        print(header + ("\tbatch" if grouped else ""), file=out)
        for row in event_assignments:
            out.write("\t".join(row) + "\n")


def check_node_options(rename_sptree, voucher2taxa_dic, target_node, outgroup_voucher, outgroup_requested):
    """Stop with an input error when --outgroup_species cannot be used for the --mrca_node clade.

    Both cases gave empty tables with exit code 0: an --outgroup_species that is not a species of
    the data, and an --outgroup_species inside the selected clade.
    """
    if target_node is None or not outgroup_voucher:
        return
    species = {leaf: voucher2taxa_dic[leaf] for leaf in rename_sptree.get_leaf_names() if leaf in voucher2taxa_dic}
    if outgroup_voucher not in species:
        names = sorted(species.values())
        close = difflib.get_close_matches(outgroup_requested, names, n=3)
        raise InputError(
            f"--outgroup_species '{outgroup_requested}' is not a species of --input_imap and the species tree"
            + (f" (closest: {', '.join(close)})" if close else "")
            + f"; species ({len(names)}): {', '.join(names)}"
        )
    clade = rename_sptree & target_node
    if outgroup_voucher in clade.get_leaf_names():
        raise InputError(
            f"--outgroup_species '{species[outgroup_voucher]}' lies inside the --mrca_node clade "
            f"{target_node} ({', '.join(sorted(species.get(leaf, leaf) for leaf in clade.get_leaf_names()))}); "
            "choose a species outside it"
        )


def hyde_main(
    tre_dic,
    seq_path_dic,
    rename_sptree,
    gene2new_named_gene_dic,
    voucher2taxa_dic,
    target_node=None,
    gd_group: int = DEFAULT_GROUPS,
    requested_outgroup_species: str | None = None,
    gd_support: float = 50,
    subclade_support: float = 0,
    dup_species_num: int = GD_DEFAULTS["dup_species_num"],
    dup_species_proportion: float = 0,
    deepvar: float = GD_DEFAULTS["max_topology_distance"],
):
    """
    Run HyDe analyses on filtered duplication clades.

    Parameters
    ----------
    tre_dic : dict
        Mapping from tree IDs to file paths.
    seq_path_dic : dict
        Mapping from tree IDs to FASTA file paths.
    rename_sptree : object
        Renamed species tree used for mapping.
    gene2new_named_gene_dic : dict
        Mapping from gene identifiers to renamed identifiers.
    voucher2taxa_dic : dict
        Mapping from voucher identifiers to taxa labels.
    target_node : object, optional
        Specific species-tree node to focus on.
    gd_group : int, optional
        Number of ordinary event batches per node (default five).
    requested_outgroup_species : str, optional
        Explicit outgroup species requested by the user.
    gd_support, subclade_support, dup_species_num, dup_species_proportion, deepvar
        Require one shared species and impose no depth limit by default.
    Returns
    -------
    None

    Assumptions
    -----------
    HyDe summary tables are written to ``hyde_out.txt`` and
    ``hyde_filtered_out.txt``.
    """
    hyde_tuple_lst = []
    hyde_node_lst = []  # GD node of each entry of hyde_tuple_lst
    all_gene_matrices_data = []  # Collect all gene matrix data
    overall_stats = {
        "gd_nodes_detected": 0,
        "gd_nodes_processed": 0,
        "gd_events_total": 0,
        "gd_events_skipped_no_outgroup": 0,
        "hyde_triples_tested": 0,
        "hyde_triples_filtered": 0,
    }
    per_node_stats = {}
    event_assignments = []
    requested_outgroup_voucher = normalize_requested_outgroup_species(
        requested_outgroup_species,
        voucher2taxa_dic,
    )
    check_node_options(rename_sptree, voucher2taxa_dic, target_node, requested_outgroup_voucher,
                       requested_outgroup_species)
    counts = Counter()
    stages = dict.fromkeys(("excluded_nonbranching", "excluded_untyped", "excluded_node_count",
                            "excluded_node_asymmetry", "retained"), 0)
    gd_count_dic, gd_type_dic = get_gd_count_dic_and_gd_type_dic(
        tre_dic,
        gene2new_named_gene_dic,
        rename_sptree,
        gd_support=gd_support,
        subclade_support=subclade_support,
        dup_species_num=dup_species_num,
        dup_species_proportion=dup_species_proportion,
        deepvar=deepvar, audit=counts, audit_target=target_node, stages=stages,
    )
    if requested_outgroup_voucher:
        logger.info(
            "[Hybrid_Tracer] Requested outgroup species resolved to %s",
            voucher2taxa_dic.get(requested_outgroup_voucher, requested_outgroup_voucher),
        )
    data = count_elements_in_lists(gd_type_dic)
    gd_clades = get_process_gd_clade(data, gd_count_dic, stages, target_node)
    write_filter_counts(counts, target_node, stages)
    original = {v: k for k, v in gene2new_named_gene_dic.items()}
    test_batches = []
    if gd_group > 1:
        gd_clades.sort(key=lambda item: sorted((rename_sptree & item[0]).get_leaf_names()))
    overall_stats["gd_nodes_detected"] = len(gd_clades)

    identities = {}
    for gd in gd_clades:
        gd_name, gds = gd
        if target_node and gd_name != target_node:
            continue

        logger.info("%s is processing", gd_name)
        logger.info("Total gene duplication events in dataset: %d", len(gds))
        logger.info("Requested event batches: %d", gd_group)

        # Calculate target clade size for adaptive matrix filtering
        target_node_obj = rename_sptree & (target_node if target_node else gd_name)
        target_clade_sz = len(target_node_obj.get_leaf_names())
        # min species per column = target clade species + outgroup(s)
        min_spp_col = max(target_clade_sz + 1, 4)

        overall_stats["gd_nodes_processed"] += 1
        overall_stats["gd_events_total"] += len(gds)
        per_node_stats[gd_name] = {
            "gd_events": len(gds),
            "skipped_no_outgroup": 0,
            "hyde_triples": 0,
            "filtered_triples": 0,
            "notes": [],
        }

        split_gds = event_batches(gds, gd_group, original)
        for event_id, node in gds:
            family = event_id.rsplit("-", 1)[0]
            identities[event_id] = cross_run.event(family, node, original)
        outgroup_species_candidates = get_outgroup_species_candidates_for_gd_node(gd_name, rename_sptree)
        if target_node and requested_outgroup_voucher:
            outgroup_species_candidates = [requested_outgroup_voucher]
        if not outgroup_species_candidates:
            logger.warning(
                "[Hybrid_Tracer][Skip] GD node %s has no sister-branch "
                "outgroup candidates. All events are skipped.", gd_name
            )
            per_node_stats[gd_name]["notes"].append("no sister-branch outgroup species; HyDe not run")
            per_node_stats[gd_name]["skipped_no_outgroup"] = len(gds)
            overall_stats["gd_events_skipped_no_outgroup"] += len(gds)
            for batch, group in enumerate(split_gds, 1):
                for event_id, _ in group:
                    family = event_id.rsplit("-", 1)[0]
                    row = (gd_name, event_id, family, "skipped_no_outgroup", "", "")
                    event_assignments.append((*row, str(batch)) if gd_group > 1 else row)
            continue
        logger.info(
            "[Hybrid_Tracer] GD node %s outgroup candidates (nearest first): %s",
            gd_name,
            ", ".join(voucher2taxa_dic.get(species, species) for species in outgroup_species_candidates[:10]),
        )

        logger.info("Gene duplication events partitioned into %d processing batches", len(split_gds))
        for i, sub_group in enumerate(split_gds):
            logger.info("Batch %d: %d gene duplication events", i+1, len(sub_group))
        for batch, sub_group in enumerate(split_gds, 1):
            hyde_result_lst, group_stats, group_event_assignments, gene_matrices_data = process_gd_group(
                sub_group,
                rename_sptree,
                gd_name,
                seq_path_dic,
                gene2new_named_gene_dic,
                voucher2taxa_dic,
                target_node,
                outgroup_species_candidates,
                min_species_per_column=min_spp_col,
                original_ids=original,
            )
            hyde_tuple_lst.extend(hyde_result_lst)
            hyde_node_lst.extend([gd_name] * len(hyde_result_lst))
            if gd_group > 1:
                test_batches.extend([batch] * len(hyde_result_lst))
                event_assignments.extend((*row, str(batch)) for row in group_event_assignments)
            else:
                event_assignments.extend(group_event_assignments)
            all_gene_matrices_data.extend(gene_matrices_data)  # Collect matrix data
            overall_stats["gd_events_skipped_no_outgroup"] += group_stats.get("skipped_no_outgroup", 0)
            overall_stats["hyde_triples_tested"] += len(hyde_result_lst)
            per_node_stats[gd_name]["skipped_no_outgroup"] += group_stats.get("skipped_no_outgroup", 0)
            per_node_stats[gd_name]["hyde_triples"] += len(hyde_result_lst)
            per_node_stats[gd_name]["notes"].extend(group_stats.get("notes", []))
    # One Benjamini-Hochberg correction over every test of this run (all GD
    # nodes, --split_groups batches and outgroup species together).
    passed = filter_hyde_results(hyde_tuple_lst)
    overall_stats["hyde_triples_filtered"] = sum(passed)
    for node_name, ok in zip(hyde_node_lst, passed):
        if ok:
            per_node_stats[node_name]["filtered_triples"] += 1
    header = (
        "Outgroup\tP1\tHybrid\tP2\tZscore\tPvalue\tGamma\tAAAA\tAAAB\tAABA\tAABB\tAABC\tABAA\t"
        "ABAB\tABAC\tABBA\tBAAA\tABBC\tCABC\tBACA\tBCAA\tABCD\n"
    )
    with open("hyde_out.txt", "w") as out_file, open(
        "hyde_filtered_out.txt", "w"
    ) as filtered_out_file:
        print(header, end="", file=out_file)
        print(header, end="", file=filtered_out_file)

        for (outgroup_species, t, res, _t_num), ok in zip(hyde_tuple_lst, passed):
            write_out(res, t, out_file, outgroup_species=outgroup_species)
            if ok:
                write_out(res, t, filtered_out_file, outgroup_species=outgroup_species)

    write_summary_report("hyde_summary.txt", overall_stats, per_node_stats)
    write_event_assignment_report("hyde_event_assignments.tsv", event_assignments, gd_group > 1)
    with open("duplication_ids.jsonl", "w", encoding="utf-8") as stream:
        for assignment in event_assignments:
            node, event_id, family = assignment[:3]
            cross_run.write_event(stream, family, event_id, node, identities[event_id],
                                  batch=int(assignment[-1]) if gd_group > 1 else 1)
    if gd_group > 1:
        # Preserve the public 22-column HyDe tables and index their data rows separately.
        with open("hyde_batches.tsv", "w") as stream:
            print("result_row\tfiltered_row\tgd_node\tbatch\toutgroup", file=stream)
            filtered = 0
            entries = zip(hyde_node_lst, test_batches, hyde_tuple_lst, passed, strict=True)
            for row, (node, batch, result, ok) in enumerate(entries, 1):
                if ok:
                    filtered += 1
                print(row, filtered if ok else "", node, batch, result[0], sep="\t", file=stream)

    # Write unified gene matrix CSV
    write_unified_gene_matrix_csv(all_gene_matrices_data, voucher2taxa_dic, original)


def process_gd_group(
    gds,
    rename_sptree,
    gd_name,
    seq_path_dic,
    gene2new_named_gene_dic,
    voucher2taxa_dic,
    target_node,
    outgroup_species_candidates=None,
    min_species_per_column=4,
    original_ids=None,
):
    """
    Process a subset of GD events for HyDe analysis.

    Parameters
    ----------
    gds : list
        List of GD events for processing.
    rename_sptree : object
        Renamed species tree.
    gd_name : object
        GD clade name.
    seq_path_dic : dict
        Mapping from tree IDs to FASTA file paths.
    gene2new_named_gene_dic : dict
        Mapping from gene identifiers to renamed identifiers.
    voucher2taxa_dic : dict
        Mapping from voucher identifiers to taxa labels.
    target_node : object
        Target species-tree node used for filtering.
    outgroup_species_candidates : list, optional
        Ordered outgroup species candidates from the sister branch.
    original_ids : dict, optional
        Reverse ID mapping shared by all batches in a run.
    Returns
    -------
    list
        List of HyDe results for the processed group.

    Assumptions
    -----------
    Outgroup selection uses ``get_outgroup_gene`` heuristics.
    """
    group_stats = {"skipped_no_outgroup": 0, "notes": []}
    event_assignments = []
    gene_matrices_data = []  # Collect gene matrix data
    target_node_name = target_node if target_node else gd_name
    target_clade = rename_sptree & target_node_name
    bucket_matrices = defaultdict(list)
    if original_ids is None:
        original_ids = {v: k for k, v in gene2new_named_gene_dic.items()}
    # Events in a batch are typically consecutive by family. Keep only the last alignment.
    cached_family = None
    bucket_seq_dic = defaultdict(dict)
    bucket_col_counter = defaultdict(lambda: 1)
    skipped_no_outgroup = 0

    for gd_clade_set in gds:
        gdid = gd_clade_set[0]
        gd_clade = gd_clade_set[1]

        outfile = gdid
        tre_id1 = outfile.rsplit("-", 1)[0]  # tree IDs may themselves contain '-' 

        try:
            if tre_id1 != cached_family:
                seq_dic = create_fasta_dict(seq_path_dic[tre_id1], gene2new_named_gene_dic)
                cached_family = tre_id1
        except KeyError as e:
            logger.warning("KeyError encountered for GD %s: %s. Skipping this GD.", gdid, e)
            continue

        selected_outgroup_species = None
        outgroup_gene = None
        for outgroup_species in outgroup_species_candidates or []:
            outgroup_gene = get_outgroup_gene(gd_clade, outgroup_species, seq_dic, original_ids)
            if outgroup_gene is not None:
                selected_outgroup_species = outgroup_species
                break
        if outgroup_gene is None or selected_outgroup_species is None:
            skipped_no_outgroup += 1
            group_stats["skipped_no_outgroup"] += 1
            gd_map = rename_sptree.get_common_ancestor(get_species_set(gd_clade))
            expected_outgroup_species = ",".join(
                voucher2taxa_dic.get(species, species)
                for species in (outgroup_species_candidates or [])
            ) or "None"
            logger.warning(
                "[Hybrid_Tracer][Skip] GD event %s (map=%s) has no valid outgroup gene "
                "from candidate outgroup species %s.", gdid, gd_map.name, expected_outgroup_species
            )
            event_assignments.append(
                (
                    gd_name,
                    gdid,
                    tre_id1,
                    "skipped_no_outgroup",
                    "",
                    expected_outgroup_species,
                )
            )
            continue
        one_gd_matrix = process_one_gd(gd_clade, outgroup_gene)

        # Save matrix data before renaming columns
        gene_matrices_data.append({
            'gd_node': gd_name,
            'gd_event_id': gdid,
            'tree_id': tre_id1,
            'outgroup_species': selected_outgroup_species,
            'matrix': one_gd_matrix.copy(),
        })

        num_cols = one_gd_matrix.shape[1]
        col_counter = bucket_col_counter[selected_outgroup_species]
        new_col_names = [f"col{col_counter + i}" for i in range(num_cols)]
        one_gd_matrix.columns = new_col_names

        bucket_col_counter[selected_outgroup_species] += num_cols

        bucket_matrices[selected_outgroup_species].append(one_gd_matrix)
        bucket_seq_dic[selected_outgroup_species].update(seq_dic)
        event_assignments.append(
            (
                gd_name,
                gdid,
                tre_id1,
                "used",
                voucher2taxa_dic.get(selected_outgroup_species, selected_outgroup_species),
                ",".join(voucher2taxa_dic.get(species, species) for species in (outgroup_species_candidates or [])),
            )
        )

    if skipped_no_outgroup > 0:
        logger.info(
            "[Hybrid_Tracer][Summary] GD node %s: skipped %d events "
            "due to missing valid outgroup genes.", gd_name, skipped_no_outgroup
        )

    if not bucket_matrices:
        logger.warning("No valid matrices found for GD group %s. Returning empty result.", gd_name)
        return [], group_stats, event_assignments, gene_matrices_data

    hyde_result_lst = []
    for outgroup_species, matrices in bucket_matrices.items():
        merged_matrix = pd.concat(matrices, axis=1)
        merged_matrix = merged_matrix.fillna("-")
        clean_matrix = clean_matrix_by_dash_count(merged_matrix, min_species_per_column=min_species_per_column)
        outgroup_original = voucher2taxa_dic.get(outgroup_species, outgroup_species)
        if clean_matrix.shape[1] == 0:
            # no column has enough species: HyDe is not run (this was silent before)
            n_rows = merged_matrix.shape[0]
            note = (
                f"outgroup {outgroup_original}: no column of the {len(matrices)}-event matrix has "
                f">= {min(min_species_per_column, n_rows)} of its {n_rows} species; HyDe not run"
            )
            logger.warning("[Hybrid_Tracer] GD node %s: %s", gd_name, note)
            group_stats["notes"].append(note)
            continue
        logger.info(
            "[Hybrid_Tracer] GD node %s: running HyDe with outgroup species %s across %d GD events",
            gd_name,
            outgroup_original,
            len(matrices),
        )
        hyde_result_lst.extend(
            run_hyde_from_matrix_integrated(
                clean_matrix,
                bucket_seq_dic[outgroup_species],
                voucher2taxa_dic,
                target_clade,
                outgroup_species=outgroup_original,
            )
        )
    return hyde_result_lst, group_stats, event_assignments, gene_matrices_data


def run_hyde_from_matrix_integrated(
    clean_matrix: pd.DataFrame,
    seq_dic: dict,
    voucher2taxa_dic: dict,
    clade: object,
    outgroup_species: str | None = None,
    trim: bool = True,
):
    """
    Run HyDe analysis from a cleaned gene matrix.

    Parameters
    ----------
    clean_matrix : pd.DataFrame
        Cleaned gene matrix with species as rows.
    seq_dic : dict
        Mapping from gene identifiers to sequences.
    voucher2taxa_dic : dict
        Mapping from voucher identifiers to taxa labels.
    clade : object
        Target clade defining in-group species.
    trim : bool, optional
        Whether to trim columns of all gaps.

    Returns
    -------
    list
        List of HyDe result tuples.

    Assumptions
    -----------
    Temporary files ``temp.phy`` and ``temp.imap`` can be created.
    """
    if clean_matrix is None or clean_matrix.empty or clean_matrix.shape[1] == 0:
        return []
    if not seq_dic:
        return []

    # HyDe tests ordered (P1, Hybrid, P2) triples in the order taxa appear in
    # the map file, and its Z-score and gamma depend on that orientation (gamma
    # becomes 1 - gamma, and Z differs when gamma is outside 0-1). Write the rows
    # of the target clade sorted by species name (other taxa after, sorted), so
    # P1 is always the alphabetically first parent, whatever the Newick child
    # order of the species tree.
    clade_order = sorted(sp for sp in clade.get_leaf_names() if sp in clean_matrix.index)
    others = sorted(sp for sp in clean_matrix.index if sp not in set(clade_order))
    clean_matrix = clean_matrix.loc[clade_order + others]

    target_sps = clade.get_leaf_names()

    import tempfile

    tmp_phy = tempfile.NamedTemporaryFile(mode='w', suffix='.phy', delete=False)
    tmp_imap = tempfile.NamedTemporaryFile(mode='w', suffix='.imap', delete=False)
    tmp_phy_path = tmp_phy.name
    tmp_imap_path = tmp_imap.name
    tmp_phy.close()
    tmp_imap.close()

    matrix_to_phy(clean_matrix, seq_dic, voucher2taxa_dic, tmp_phy_path, trim=trim)

    imap = {}
    with open(tmp_imap_path, "w") as imap_file:
        for species in clean_matrix.index:
            sp_0 = voucher2taxa_dic.get(species, species)  # guard against missing voucher
            if species not in target_sps:
                imap[sp_0] = "out"
                imap_file.write(f"{sp_0}\tout\n")
            else:
                imap[sp_0] = sp_0
                imap_file.write(f"{sp_0}\t{sp_0}\n")

    with open(tmp_phy_path, "r") as f:
        first_line = f.readline().strip()
        num_species, max_length = map(int, first_line.split())

    hyde_result_lst = []
    sps_num = len(imap.keys())
    taxa_num = len(set(imap.values()))

    if hd is None:
        logger.error("phyde is not installed. Install it with: pip install phyde")
        os.remove(tmp_phy_path)
        os.remove(tmp_imap_path)
        return hyde_result_lst

    try:
        dat = hd.HydeData(tmp_phy_path, tmp_imap_path, "out", sps_num, taxa_num, max_length, quiet=True)
        res = dat.list_triples()

        for t in res:
            p1, hyb, p2 = t
            result = dat.test_triple(p1, hyb, p2)
            combined_element = (outgroup_species, t, result, len(res))
            hyde_result_lst.append(combined_element)
    finally:
        os.remove(tmp_phy_path)
        os.remove(tmp_imap_path)

    return hyde_result_lst


def clean_matrix_by_dash_count(matrix: pd.DataFrame, min_species_per_column: int = 4):
    """
    Remove duplicate columns and columns with excessive missing data.

    Parameters
    ----------
    matrix : pd.DataFrame
        Input gene matrix.
    min_species_per_column : int, optional
        Minimum number of non-dash species required per column.
        Default 4 (keeps columns with ≥4 species present). With fewer rows
        than this, columns with every species present are kept.

    Returns
    -------
    pd.DataFrame
        Cleaned gene matrix.

    Assumptions
    -----------
    Dash characters represent missing data.
    """
    matrix = matrix.T.drop_duplicates().T
    n_species = matrix.shape[0]
    # Fewer rows than required: keep columns with every species present (the
    # closest the data allow). The fallback kept every column with >= 1 species
    # before, i.e. the weakest filter exactly when the requirement was strictest.
    max_allowed_dashes = max(n_species - min_species_per_column, 0)
    dash_counts = (matrix == "-").sum(axis=0)
    matrix = matrix.loc[:, dash_counts <= max_allowed_dashes]

    matrix.columns = [f"col{i+1}" for i in range(matrix.shape[1])]

    return matrix


def matrix_to_phy(
    clean_matrix: pd.DataFrame,
    seq_dic: dict,
    voucher2taxa_dic,
    output_file: str = "output.phy",
    trim: bool = True,
):
    """
    Convert a gene matrix to PHYLIP format.

    Parameters
    ----------
    clean_matrix : pd.DataFrame
        Cleaned gene matrix with species as rows.
    seq_dic : dict
        Mapping from gene identifiers to sequences.
    voucher2taxa_dic : dict
        Mapping from voucher identifiers to taxa labels.
    output_file : str, optional
        Output PHYLIP file path.
    trim : bool, optional
        Whether to trim columns of all gaps.

    Returns
    -------
    None

    Assumptions
    -----------
    Gene identifiers in the matrix correspond to keys in ``seq_dic``.
    """
    species_seqs = defaultdict(str)

    for col in clean_matrix.columns:
        present = [g for g in clean_matrix[col] if g != "-" and g in seq_dic]
        if not present:
            continue
        # Genes of one column come from one family alignment; a missing gene is
        # padded to that alignment's length (not the longest sequence of the
        # whole batch, which shifted every later gene of that species).
        col_len = max(len(seq_dic[g]) for g in present)
        if any(len(seq_dic[g]) != col_len for g in present):
            logger.warning("Column %s: sequences of unequal length (unaligned input?); padding to %d", col, col_len)
        for species, gene_id in clean_matrix[col].items():
            sp = voucher2taxa_dic.get(species, species)  # guard against missing voucher
            seq = seq_dic[gene_id] if (gene_id != "-" and gene_id in seq_dic) else ""
            species_seqs[sp] += seq + "-" * (col_len - len(seq))

    if trim:
        def trimal_matrix(concat_matrix: dict):
            """
            Remove columns consisting entirely of gaps.

            Parameters
            ----------
            concat_matrix : dict
                Mapping from species name to concatenated sequence.

            Returns
            -------
            tuple
                (filtered_matrix, new_length).

            Assumptions
            -----------
            Sequences can be padded to a common length with gaps.
            """
            max_len = max(len(seq) for seq in concat_matrix.values())

            for sp in concat_matrix:
                seq = concat_matrix[sp]
                if len(seq) < max_len:
                    concat_matrix[sp] = seq + "-" * (max_len - len(seq))

            valid_cols = [
                i
                for i in range(max_len)
                if any(concat_matrix[sp][i] != "-" for sp in concat_matrix)
            ]

            filtered_matrix = {
                sp: "".join(concat_matrix[sp][i] for i in valid_cols)
                for sp in concat_matrix
            }

            return filtered_matrix, len(valid_cols)

        species_seqs, trimmed_len = trimal_matrix(species_seqs)
    else:
        if not species_seqs:  # guard against empty species_seqs
            return None
    trimmed_len = len(next(iter(species_seqs.values())))

    num_species = len(species_seqs)
    with open(output_file, "w") as f:
        f.write(f"{num_species} {trimmed_len}\n")
        for species, seq in species_seqs.items():
            name = species[:10].ljust(10)
            f.write(f"{name} {seq}\n")


def process_one_gd(gd_clade: object, outgroup_gene: str):
    """
    Build a gene matrix for a single GD clade and outgroup gene.

    Parameters
    ----------
    gd_clade : object
        Duplication clade to process.
    outgroup_gene : str
        Outgroup gene identifier.

    Returns
    -------
    pd.DataFrame
        Gene matrix for the GD clade.

    Assumptions
    -----------
    Gene identifiers encode species prefixes separated by underscores.
    """
    result = []

    def is_dup_node(node):
        genes = get_species_list(node)
        species = get_species_set(node)
        return len(genes) != len(species)

    def traverse(node):
        if is_dup_node(node):
            for child in getattr(node, "children", []):
                traverse(child)
        else:
            genes = node.get_leaf_names() if hasattr(node, "get_leaf_names") else []
            tuple_genes = tuple(sorted(genes + [outgroup_gene], key=lambda x: x.split("_")[0]))
            result.append(tuple_genes)

    traverse(gd_clade)

    if not result:
        return pd.DataFrame()

    all_species = set()
    for triple in result:
        for gene in triple:
            species = gene.split("_")[0]
            all_species.add(species)

    all_species = sorted(list(all_species))

    matrix_data = []
    for i, triple in enumerate(result):
        column_data = []
        for species in all_species:
            genes_in_species = [gene for gene in triple if gene.split("_")[0] == species]
            if genes_in_species:
                column_data.append(genes_in_species[0])  # pick first gene for multi-copy species (was ";".join which fails seq_dic lookup)
            else:
                column_data.append("-")
        matrix_data.append(column_data)

    matrix_df = pd.DataFrame(matrix_data).T
    matrix_df.index = all_species
    matrix_df.columns = [f"col_{i+1}" for i in range(len(result))]

    return matrix_df


HYDE_FDR_Q = 0.05
HYDE_Z_SENTINEL = 99999.9


def benjamini_hochberg(pvalues, q=HYDE_FDR_Q):
    """Benjamini-Hochberg step-up procedure at false discovery rate ``q``.

    Returns one bool per P-value, True where the test is rejected. Every entry
    counts in m; a missing or non-finite P-value is never rejected.
    """
    m = len(pvalues)
    clean = [
        float(p) if isinstance(p, (int, float)) and math.isfinite(p) else math.inf
        for p in pvalues
    ]
    order = sorted(range(m), key=lambda k: clean[k])
    n_reject = 0
    for rank, k in enumerate(order, 1):
        if clean[k] <= q * rank / m:
            n_reject = rank
    rejected = set(order[:n_reject])
    return [k in rejected for k in range(m)]


def hyde_result_shape_ok(res):
    """HyDe's own validity conditions: a real Z-score and 0 < gamma < 1."""
    z = res["Zscore"]
    return not math.isnan(z) and abs(z) != HYDE_Z_SENTINEL and 0.0 < res["Gamma"] < 1.0


def filter_hyde_results(hyde_tuple_lst, q=HYDE_FDR_Q):
    """Which HyDe tests enter ``hyde_filtered_out.txt``.

    ``hyde_tuple_lst`` holds every test of one Hybrid_Tracer run as
    ``(outgroup, triple, result, n_triples_in_its_HyDe_run)``. A test is kept when
    the Benjamini-Hochberg procedure over all tests of the run rejects it at FDR
    ``q`` and its result is valid (``hyde_result_shape_ok``). The scope does not
    depend on ``--split_groups``.
    """
    rejected = benjamini_hochberg([res["Pvalue"] for _, _, res, _ in hyde_tuple_lst], q)
    return [
        ok and hyde_result_shape_ok(res)
        for ok, (_, _, res, _) in zip(rejected, hyde_tuple_lst)
    ]


def focal_quartets(tree, species_tree, target, trios, outgroup, rename, vouchers, settings, sequences=None, counts=None,
                   family=None, identities=None, diagnostics=None, labels=None):
    """Yield complete quartets and audit records from GDs mapped exactly to target.

    Keep a trio within a single recursively resolved daughter. In a nested
    duplication the deepest usable GD owns each ingroup gene trio, even if a
    more basal GD would choose a different copy of the outgroup.
    """
    renamed = rename_input_tre(tree, rename)
    lookup = SpeciesTreeLookup(species_tree)
    annotate_gene_tree(renamed, species_tree, lookup)
    events = find_dup_node(renamed, species_tree, audit=counts, audit_target=target, lookup=lookup, **settings)
    original = {rename[g]: g for g in tree.get_leaf_names()}
    seqs = {g: sequences[name] for g, name in original.items()} if sequences else {}
    outgroups = {}

    def get_out(gd):
        if gd not in outgroups:
            outgroups[gd] = get_outgroup_gene(gd, vouchers[outgroup], seqs, original)
        return outgroups[gd]

    if diagnostics is not None:
        from phylotracer.gd_diagnostics import inspect_splits

        diagnostics.extend(inspect_splits(renamed, species_tree, target, events, family, original, vouchers,
                                          labels, settings, outgroup, get_out, lookup))
    seen = set()
    for i, gd in enumerate(events, 1):
        if gd.map != target:
            continue
        if identities is not None:
            identities[i] = cross_run.event(family, gd, original)
        out = get_out(gd)
        if out is None:
            yield i, None, (), "missing_outgroup"
            continue
        matrix = process_one_gd(gd, out)
        found = False
        for trio in trios:
            keys = [vouchers[t] for t in trio]
            if not set(keys).issubset(matrix.index):
                continue
            for genes in matrix.loc[keys].T.itertuples(index=False, name=None):
                if any(g not in original for g in genes):
                    continue
                found = True
                names = tuple(original[g] for g in (*genes, out))
                if genes in seen:
                    yield i, trio, names, "nested_duplicate"
                else:
                    seen.add(genes)
                    yield i, trio, names, "used"
        if not found:
            yield i, None, (), "incomplete_daughters"


def test_focal_group(rows):
    """Test all three directions with stable parent order and fixed alias IDs."""
    import tempfile
    if hd is None:
        raise InputError("The integrated workflow requires phyde")
    lengths = {len(s) for s in rows}
    if len(rows) != 4 or len(lengths) != 1 or not rows[0]:
        raise InputError("Expected four nonempty aligned DNA sequences")
    with tempfile.TemporaryDirectory() as tmp:
        phy = os.path.join(tmp, "group.phy")
        imap = os.path.join(tmp, "group.imap")
        with open(phy, "w") as seq, open(imap, "w") as labels:
            print(4, len(rows[0]), file=seq)
            for alias, bases in zip("ABCO", rows):
                print(alias, bases, file=seq)
                print(alias, alias, sep="\t", file=labels)
        data = hd.HydeData(phy, imap, "O", 4, 4, len(rows[0]), quiet=True)
        return [data.test_triple(*order) for order in ("BAC", "ABC", "ACB")]
