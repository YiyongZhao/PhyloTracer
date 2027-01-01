"""Public table schema, species-tree ID validation, and atomic writers for Hybrid_Tracer."""
from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
import csv
from typing import Any, Iterable, Optional, Sequence

from phylotracer import hybrid_prescreen as hp
from phylotracer.input_checks import InputError

_STATUS_ONLY_TOKENS = frozenset({"mixed", "outer", "unresolved", "none", "polytomy"})
EXCLUDED_LT2_STATUSES = frozenset({"zero_target_genes", "single_target_gene"})

POLYPLOID_TWO_PARENTS = "ALLOPOLYPLOIDY_TWO_EXTANT_PARENTS"
POLYPLOID_ONE_PARENT = "ALLOPOLYPLOIDY_ONE_EXTANT_PARENT"
POLYPLOID_ZERO_PARENTS = "NO_EXTANT_PARENT_ALLO_OR_AUTOPOLYPLOIDY"
POLYPLOID_NONE_DETERMINED = "NONE_DETERMINED"

SAMPLING_SCOPE_WITHIN_SAMPLED = "within_sampled_taxa_only"
FORMAL_ORIGIN_MODEL_PENDING = "pending_confirmation"
FORMAL_ORIGIN_MODEL_NOTE = (
    "Formal origin model not yet specified (pending_confirmation); "
    "zero/one/two-parent comparison is a deterministic, recountable rule-based summary "
    "within sampled taxa, not a calibrated likelihood or statistical probability."
)
ZERO_PARENT_INTERPRETATION_NOTE = (
    "No extant parent detected != autopolyploidy; allopolyploidy with both parents "
    "unsampled/extinct/missing or autopolyploidy are both possible within sampled taxa."
)
_HYDE_PRIMARY_SIGNIFICANT_STATUSES = frozenset(
    {
        "EXPLORATORY_POOLED_TARGET_H_SIGNAL",
        "EXPLORATORY_REPLICATED_TARGET_H_SIGNAL",
        "POOLED_SIGNAL_NOT_REPLICATED",
        "POOLED_SIGNAL_REPLICATION_UNTESTABLE",
    }
)

TOPO_SUMMARY_FIELDS = (
    "topology",
    "topology_structure",
    "gd_count",
    "total_gds",
    "og_count",
    "total_ogs",
    "representative_ogs",
    "total_representative_ogs",
    "status",
    "biological_meaning",
    "cautions",
)

SISTER_PAIR_MATRIX_FIELDS = (
    "row_kind",
    "sister_a",
    "sister_b",
    "count",
    "lineage",
    "observable_ogs",
    "supporting_ogs",
    "support_fraction",
    "selected",
    "members",
    "single_ogs",
    "t1_count",
    "t4_count",
    "other_both_p1_count",
    "other_both_p2_count",
    "other_complex_count",
    "other_topo_count",
    "paired_representative_ogs",
    "unpaired_representative_ogs",
    "total_representative_ogs",
)

PER_UNIT_TOPOLOGIES_FIELDS = (
    "og_id",
    "unit_id",
    "unit_idx",
    "family_vote",
    "status",
    "relation",
    "topo_class",
    "topology_note",
    "observed_topology_newick",
    "copy1_genes",
    "copy2_genes",
    "copy1_support",
    "copy2_support",
    "sister1",
    "sister2",
    "sister1_status",
    "sister2_status",
    "sister1_genes",
    "sister2_genes",
    "lca_support",
    "sister1_support",
    "sister2_support",
    "nested_mid_support",
    "parent_clade_support",
    "raw_target_gene_count",
    "target_clade_count",
    "copy_complexity",
    "unit_species",
    "support_source",
    "n_outgroup_genes",
    "tandem_status",
    "subgenome_status",
    "unit_genes",
)

GD_GENE_PAIRS_FIELDS = (
    "tree_ID",
    "gd_id",
    "TopologyID",
    "targetGene1",
    "Gene1_sister",
    "sister1_support",
    "targetGene2",
    "Gene2_sister",
    "sister2_support",
)


@dataclass
class PublicTablesBundle:
    """Validated in-memory payloads for all five Hybrid_Tracer public tables."""

    topo_summary_rows: list[dict[str, Any]]
    sister_pair_matrix_rows: list[dict[str, Any]]
    polyploid_label: str
    polyploid_reasons: list[str]
    polyploid_type_lines: list[str]
    per_unit_rows: list[dict[str, Any]]
    gd_gene_pairs_rows: list[dict[str, Any]]


def write_tsv(path: Path | str, fields: str | Sequence[str], rows: Iterable[dict[str, Any]]) -> None:
    """Write a TSV table after asserting unique column headers (never overwriting)."""
    cols = fields.split() if isinstance(fields, str) else list(fields)
    if len(cols) != len(set(cols)):
        dups = sorted(k for k, c in Counter(cols).items() if c > 1)
        raise InputError(f"Duplicate column names in {path}: {dups}")
    with Path(path).open("x", encoding="utf-8", newline="") as out:
        writer = csv.DictWriter(
            out,
            fieldnames=cols,
            delimiter="\t",
            extrasaction="ignore",
            restval="NA",
            lineterminator="\n",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({k: "NA" if v is None else v for k, v in row.items()})


def canonical_num_sptree(tree):
    """Assign rotation-invariant internal node IDs (``S0..Sk``) and ``num`` features.

    Uses two explicit-stack iterative postorder passes (O(N) memory, no recursion)
    so arbitrarily deep species trees never hit Python's recursion limit. Siblings
    are ordered by ``(leaf_count, min_leaf_name)`` without mutating ``node.children``
    or branch lengths, giving identical ``S#`` clade IDs across all child rotations
    while preserving the input Newick layout.
    """
    node_keys: dict[Any, tuple[int, str]] = {}
    stack: list[tuple[Any, bool]] = [(tree, False)]
    while stack:
        node, visited = stack.pop()
        if visited:
            if node.is_leaf():
                node_keys[node] = (1, node.name or "")
            else:
                total = 0
                min_leaf: Optional[str] = None
                for child in node.children:
                    c_cnt, c_min = node_keys[child]
                    total += c_cnt
                    if min_leaf is None or c_min < min_leaf:
                        min_leaf = c_min
                node_keys[node] = (total, min_leaf or "")
        else:
            stack.append((node, True))
            if not node.is_leaf():
                stack.extend((child, False) for child in node.children)

    idx = 0
    num = 1
    stack = [(tree, False)]
    while stack:
        node, visited = stack.pop()
        if visited:
            node.add_feature("num", num)
            num += 1
            if not node.is_leaf():
                node.name = f"S{idx}"
                idx += 1
        else:
            stack.append((node, True))
            if not node.is_leaf():
                ordered = sorted(node.children, key=node_keys.__getitem__)
                for child in reversed(ordered):
                    stack.append((child, False))
    return tree


def ensure_numbered_species_tree(tree):
    """Ensure every internal node of ``tree`` carries a real species-tree node ID."""
    if any(not n.is_leaf() and not n.name for n in tree.traverse()):
        canonical_num_sptree(tree)
    return tree


def valid_species_tree_ids(tree) -> set[str]:
    """Return all real leaf and internal node IDs present in ``tree``."""
    return {n.name for n in tree.traverse() if n.name}


def resolve_species_clade_id(tree, species_set) -> str:
    """Resolve a monophyletic species subset to its real leaf or internal node ID in ``tree``."""
    sps = sorted(set(species_set))
    if not sps:
        raise InputError("Cannot resolve empty species set to a species-tree ID")
    leaves = set(tree.get_leaf_names())
    if not set(sps) <= leaves:
        raise InputError(f"Unknown species not in species tree: {sorted(set(sps) - leaves)}")
    if len(sps) == 1:
        return sps[0]
    mrca = tree.get_common_ancestor(*sps)
    if set(mrca.get_leaf_names()) != set(sps):
        raise InputError(f"Species set {sps} is not monophyletic in the species tree")
    if not mrca.name:
        raise InputError(f"Internal species-tree node for {sps} has no node ID")
    return mrca.name


def validate_species_clade_id(
    value: Any,
    valid_ids: set[str],
    field_name: str,
    *,
    allow_na: bool = True,
) -> Optional[str]:
    """Validate that a species/clade field holds only a real species-tree leaf or internal node ID."""
    if value is None or value == "" or value == "NA":
        if allow_na:
            return None
        raise InputError(f"Missing required species/clade ID for {field_name}")
    text = str(value)
    if text in _STATUS_ONLY_TOKENS:
        raise InputError(
            f"Status token {text!r} is forbidden in species/clade field {field_name}; "
            "place it in a status column instead."
        )
    if text not in valid_ids:
        raise InputError(
            f"Invalid species/clade ID {text!r} in field {field_name}; "
            "must be a leaf or internal node ID of the input species tree."
        )
    return text


def validate_table_species_columns(
    rows: Sequence[dict[str, Any]],
    valid_ids: set[str],
    column_specs: Sequence[tuple[str, bool]],
    table_name: str,
) -> None:
    """Validate all species/clade columns of ``rows`` before writing ``table_name``."""
    for idx, row in enumerate(rows, 1):
        for col, allow_na in column_specs:
            validate_species_clade_id(
                row.get(col),
                valid_ids,
                f"{table_name}[row {idx}].{col}",
                allow_na=allow_na,
            )


def determine_polyploid_type(result: dict[str, Any], params: dict[str, Any]) -> tuple[str, list[str]]:
    """Return ``(polyploid_type_label, reasons)`` using strict rule sufficiency."""
    call = result["call"]
    reason = result["reason"]
    if call == "two":
        return POLYPLOID_TWO_PARENTS, [reason]
    if call == "one":
        return POLYPLOID_ONE_PARENT, [reason]
    if call == "zero":
        return POLYPLOID_ZERO_PARENTS, [reason]

    reasons = [reason]
    if result["usable_families"] < params["min_n"]:
        reasons.append(f"usable_families={result['usable_families']}<min_classified={params['min_n']}")
    if not result["observable"]:
        reasons.append("no_non_target_lineage_observed")
    if call == "ambiguous":
        ext = result.get("external_fraction")
        if ext is not None and ext < params["cutoff"]:
            reasons.append(f"external_fraction={ext:.4g}<ext_ratio_cutoff={params['cutoff']}")
        reasons.append(f"external_families={result['external_families']}")
        reasons.append(f"ambiguous_families={result.get('ambiguous_families', 0)}")
    return POLYPLOID_NONE_DETERMINED, list(dict.fromkeys(reasons))


def build_topo_summary_rows(
    rows: Sequence[dict[str, Any]],
    counts: dict[str, int],
    ogcounts: dict[str, int],
    target_id: str,
    p1: Optional[str],
    p2: Optional[str],
) -> list[dict[str, Any]]:
    """Build in-memory rows for ``topo_summary.tsv`` with explicit denominators and unresolved states."""
    templates = hp.topology_descriptions(target_id, p1, p2)
    eligible_rows = [r for r in rows if r.get("status") not in EXCLUDED_LT2_STATUSES]
    distinct_ogs: dict[str, set[str]] = defaultdict(set)
    all_ogs: set[str] = set()
    total_gds = len(eligible_rows)
    total_rep_ogs = 0
    for r in eligible_rows:
        distinct_ogs[r["topo_class"]].add(r["og_id"])
        all_ogs.add(r["og_id"])
        if r.get("family_vote"):
            total_rep_ogs += 1
    total_ogs = len(all_ogs)

    out_rows: list[dict[str, Any]] = []
    for topo in dict.fromkeys([*hp._TOPO_ORDER, *sorted(counts)]):
        tpl = templates.get(topo, {})
        out_rows.append(
            dict(
                topology=topo,
                topology_structure=tpl.get("template", ""),
                gd_count=counts.get(topo, 0),
                total_gds=total_gds,
                og_count=len(distinct_ogs[topo]),
                total_ogs=total_ogs,
                representative_ogs=ogcounts.get(topo, 0),
                total_representative_ogs=total_rep_ogs,
                status=hp.topology_status(topo),
                biological_meaning=tpl.get("biological_interpretation", ""),
                cautions=tpl.get("alternative_explanations", ""),
            )
        )
    return out_rows


def build_sister_pair_matrix_rows(
    voters: Sequence[dict[str, Any]],
    groups: dict[str, set[str]],
    result: dict[str, Any],
    valid_ids: set[str],
) -> list[dict[str, Any]]:
    """Build and validate consolidated ``sister_pair_matrix.tsv`` rows (``pair`` + ``candidate``).

    Preserves the first 9 columns in exact order and appends ``members``, ``single_ogs``,
    per-pair topology breakdown counts, and paired/unpaired/total representative OG denominators
    so that every count cross-checks exactly against ``topo_summary.tsv``.
    """
    parents = result["parents"]
    eligible_voters = [r for r in voters if r.get("status") not in EXCLUDED_LT2_STATUSES]
    pair_counts: Counter[tuple[str, str]] = Counter()
    pair_topo_counts: dict[tuple[str, str], Counter[str]] = defaultdict(Counter)
    for r in eligible_voters:
        s1, s2 = r.get("sister1"), r.get("sister2")
        if s1 is not None and s2 is not None:
            pair_key = tuple(sorted((str(s1), str(s2))))
            pair_counts[pair_key] += 1
            pair_topo_counts[pair_key][str(r.get("topo_class") or "Other_complex")] += 1

    total_rep = len(eligible_voters)
    paired_rep = sum(pair_counts.values())
    unpaired_rep = total_rep - paired_rep

    pair_rows: list[dict[str, Any]] = []
    for (a, b), cnt in sorted(pair_counts.items(), key=lambda x: (-x[1], x[0])):
        tc = pair_topo_counts[(a, b)]
        t1_c = tc.get("T1", 0)
        t4_c = tc.get("T4", 0)
        obp1_c = tc.get("Other_both_P1", 0)
        obp2_c = tc.get("Other_both_P2", 0)
        oc_c = tc.get("Other_complex", 0)
        other_c = cnt - (t1_c + t4_c + obp1_c + obp2_c + oc_c)
        pair_rows.append(
            dict(
                row_kind="pair",
                sister_a=a,
                sister_b=b,
                count=cnt,
                lineage=None,
                observable_ogs=None,
                supporting_ogs=None,
                support_fraction=None,
                selected=None,
                members=None,
                single_ogs=None,
                t1_count=t1_c,
                t4_count=t4_c,
                other_both_p1_count=obp1_c,
                other_both_p2_count=obp2_c,
                other_complex_count=oc_c,
                other_topo_count=other_c,
                paired_representative_ogs=paired_rep,
                unpaired_representative_ogs=unpaired_rep,
                total_representative_ogs=total_rep,
            )
        )
    validate_table_species_columns(
        pair_rows,
        valid_ids,
        [("sister_a", False), ("sister_b", False), ("lineage", True)],
        "sister_pair_matrix.tsv(pair)",
    )

    single_map = result.get("single") or {}
    candidate_rows: list[dict[str, Any]] = []
    for idx, lineage_id in enumerate(
        sorted(groups, key=lambda name: (-result["support"].get(name, 0), name)), 1
    ):
        sorted_members = sorted(groups[lineage_id])
        for sp in sorted_members:
            validate_species_clade_id(
                sp,
                valid_ids,
                f"sister_pair_matrix.tsv(candidate)[row {idx}].members",
                allow_na=False,
            )
        obs = result["observable"].get(lineage_id, 0)
        sup = result["support"].get(lineage_id, 0)
        candidate_rows.append(
            dict(
                row_kind="candidate",
                sister_a=None,
                sister_b=None,
                count=None,
                lineage=lineage_id,
                observable_ogs=obs,
                supporting_ogs=sup,
                support_fraction=(sup / obs) if obs else None,
                selected=lineage_id in parents,
                members=",".join(sorted_members),
                single_ogs=single_map.get(lineage_id, 0),
                t1_count=None,
                t4_count=None,
                other_both_p1_count=None,
                other_both_p2_count=None,
                other_complex_count=None,
                other_topo_count=None,
                paired_representative_ogs=paired_rep,
                unpaired_representative_ogs=unpaired_rep,
                total_representative_ogs=total_rep,
            )
        )
    validate_table_species_columns(
        candidate_rows,
        valid_ids,
        [("sister_a", True), ("sister_b", True), ("lineage", False)],
        "sister_pair_matrix.tsv(candidate)",
    )

    return pair_rows + candidate_rows


def _fmt_ratio(value: Optional[float]) -> str:
    if value is None:
        return "NA"
    return f"{value:.6g}"


def build_hypothesis_comparison(result: dict[str, Any], params: dict[str, Any]) -> dict[str, Any]:
    """Build a deterministic, recountable rule-based comparison of zero/one/two-parent hypotheses.

    Does not alter voting calls, thresholds, or formulas, and does not emit uncalibrated
    likelihoods or statistical probabilities. Formal origin model selection remains
    ``pending_confirmation``.
    """
    call = result["call"]
    n = int(result["usable_families"])
    external = int(result["external_families"])
    direct = int(result["direct_sister_families"])
    ambiguous = int(result.get("ambiguous_families", 0))
    ext_frac = result.get("external_fraction")
    direct_frac = (direct / n) if n else None

    min_n = int(params["min_n"])
    min_pair = int(params["min_pair"])
    min_single = int(params["min_single"])
    cutoff = float(params["cutoff"])

    pairs = list(result.get("pairs") or ())
    support = {k: int(v) for k, v in (result.get("support") or {}).items()}
    single = {k: int(v) for k, v in (result.get("single") or {}).items()}
    observable = {k: int(v) for k, v in (result.get("observable") or {}).items()}

    total_pair_families = sum(int(p["families"]) for p in pairs)
    top_pair = pairs[0] if pairs else None
    top_pair_families = int(top_pair["families"]) if top_pair else 0
    top_pair_parents = (
        sorted([top_pair["parent1"], top_pair["parent2"]], key=lambda x: (-support.get(x, 0), x))
        if top_pair
        else []
    )
    competing_pair_families = total_pair_families - top_pair_families
    top_pair_share_of_pairs = (top_pair_families / total_pair_families) if total_pair_families else None
    top_pair_share_of_external = (top_pair_families / external) if external else None

    all_lineages = sorted(
        set(observable) | set(support) | set(single),
        key=lambda x: (-support.get(x, 0), x),
    )
    top_single_lineage = all_lineages[0] if all_lineages else None
    top_single_families = int(single.get(top_single_lineage, 0)) if top_single_lineage else 0
    single_families_total = sum(single.values())
    max_single_families = max(single.values(), default=0)
    top_lineage_support = int(support.get(top_single_lineage, 0)) if top_single_lineage else 0
    top_lineage_observable = int(observable.get(top_single_lineage, 0)) if top_single_lineage else 0
    top_single_share_of_external = (top_single_families / external) if external else None
    top_lineage_support_fraction = (
        (top_lineage_support / top_lineage_observable) if top_lineage_observable else None
    )
    observable_lineages_count = sum(1 for v in observable.values() if v > 0)
    competing_single_lineages = [
        x for x in all_lineages[1:] if support.get(x, 0) >= min_single and support.get(x, 0) >= cutoff * external
    ]

    def _status_for(target_call: str) -> str:
        if call in ("insufficient", "ambiguous"):
            return "inconclusive"
        return "selected_candidate" if call == target_call else "not_selected"

    two_unmet: list[str] = []
    if n < min_n:
        two_unmet.append(f"usable_families={n}<min_classified={min_n}")
    if observable_lineages_count == 0:
        two_unmet.append("no_non_target_lineage_observed")
    if ext_frac is None or ext_frac < cutoff:
        two_unmet.append(f"external_fraction={_fmt_ratio(ext_frac)}<ext_ratio_cutoff={cutoff:g}")
    if top_pair_families < min_pair:
        two_unmet.append(f"top_pair_families={top_pair_families}<min_pair={min_pair}")
    if total_pair_families == 0 or top_pair_families * 2 <= total_pair_families:
        two_unmet.append(f"top_pair_not_strict_majority({top_pair_families}/{total_pair_families})")
    if external == 0 or top_pair_families < cutoff * external:
        two_unmet.append(
            f"top_pair_share_of_external={_fmt_ratio(top_pair_share_of_external)}<ext_ratio_cutoff={cutoff:g}"
        )

    one_unmet: list[str] = []
    if n < min_n:
        one_unmet.append(f"usable_families={n}<min_classified={min_n}")
    if observable_lineages_count == 0:
        one_unmet.append("no_non_target_lineage_observed")
    if ext_frac is None or ext_frac < cutoff:
        one_unmet.append(f"external_fraction={_fmt_ratio(ext_frac)}<ext_ratio_cutoff={cutoff:g}")
    if top_pair_families >= min_pair:
        one_unmet.append(f"recurrent_pair_present(top_pair_families={top_pair_families}>=min_pair={min_pair})")
    if top_single_families < min_single:
        one_unmet.append(f"top_single_families={top_single_families}<min_single_parent={min_single}")
    if external == 0 or top_single_families * 2 <= external:
        one_unmet.append(f"top_single_not_strict_majority_of_external({top_single_families}/{external})")
    if observable_lineages_count < 2:
        one_unmet.append(f"observable_lineages={observable_lineages_count}<2")
    if competing_single_lineages:
        one_unmet.append(f"competing_single_lineages={','.join(competing_single_lineages)}")

    zero_unmet: list[str] = []
    if n < min_n:
        zero_unmet.append(f"usable_families={n}<min_classified={min_n}")
    if observable_lineages_count == 0:
        zero_unmet.append("no_non_target_lineage_observed")
    if ext_frac is not None and ext_frac >= cutoff and external > 0:
        zero_unmet.append(f"external_fraction={_fmt_ratio(ext_frac)}>=ext_ratio_cutoff={cutoff:g}")
    if top_pair_families >= min_pair:
        zero_unmet.append(f"recurrent_pair_signal(top_pair_families={top_pair_families}>=min_pair={min_pair})")
    if max_single_families >= min_single:
        zero_unmet.append(f"recurrent_single_signal(max_single={max_single_families}>=min_single_parent={min_single})")

    return {
        "sampling_scope": SAMPLING_SCOPE_WITHIN_SAMPLED,
        "formal_origin_model": FORMAL_ORIGIN_MODEL_PENDING,
        "formal_origin_model_note": FORMAL_ORIGIN_MODEL_NOTE,
        "denominators": {
            "usable_families": n,
            "external_families": external,
            "direct_sister_families": direct,
            "ambiguous_families": ambiguous,
            "total_pair_families": total_pair_families,
            "total_single_families": single_families_total,
            "observable_lineages_count": observable_lineages_count,
        },
        "thresholds": {
            "min_classified": min_n,
            "min_pair": min_pair,
            "min_single_parent": min_single,
            "ext_ratio_cutoff": cutoff,
        },
        "hypotheses": {
            "two_extant_parents": {
                "label": POLYPLOID_TWO_PARENTS,
                "status": _status_for("two"),
                "candidate_parents": top_pair_parents,
                "supporting_evidence": {
                    "top_pair_families": top_pair_families,
                    "total_pair_families": total_pair_families,
                    "top_pair_share_of_pairs": top_pair_share_of_pairs,
                    "external_families": external,
                    "top_pair_share_of_external": top_pair_share_of_external,
                    "usable_families": n,
                    "external_fraction": ext_frac,
                },
                "counter_evidence": {
                    "competing_pair_families": competing_pair_families,
                    "single_families": single_families_total,
                    "direct_sister_families": direct,
                    "ambiguous_families": ambiguous,
                    "unmet_criteria": two_unmet,
                },
                "thresholds_used": {
                    "min_classified": min_n,
                    "min_pair": min_pair,
                    "ext_ratio_cutoff": cutoff,
                    "pair_strict_majority": ">0.5",
                },
                "interpretation_note": "Candidate two-extant-parent allopolyploidy within sampled taxa only.",
            },
            "one_extant_parent": {
                "label": POLYPLOID_ONE_PARENT,
                "status": _status_for("one"),
                "candidate_parents": [top_single_lineage] if top_single_lineage and top_single_families > 0 else [],
                "supporting_evidence": {
                    "top_single_lineage": top_single_lineage,
                    "top_single_families": top_single_families,
                    "external_families": external,
                    "top_single_share_of_external": top_single_share_of_external,
                    "top_lineage_support": top_lineage_support,
                    "top_lineage_observable": top_lineage_observable,
                    "top_lineage_support_fraction": top_lineage_support_fraction,
                    "usable_families": n,
                    "external_fraction": ext_frac,
                    "observable_lineages_count": observable_lineages_count,
                },
                "counter_evidence": {
                    "total_pair_families": total_pair_families,
                    "competing_single_lineages": competing_single_lineages,
                    "direct_sister_families": direct,
                    "ambiguous_families": ambiguous,
                    "unmet_criteria": one_unmet,
                },
                "thresholds_used": {
                    "min_classified": min_n,
                    "min_single_parent": min_single,
                    "ext_ratio_cutoff": cutoff,
                    "single_strict_majority_of_external": ">0.5",
                    "min_observable_lineages": 2,
                },
                "interpretation_note": "Candidate one-extant-parent allopolyploidy within sampled taxa only.",
            },
            "zero_extant_parents": {
                "label": POLYPLOID_ZERO_PARENTS,
                "status": _status_for("zero"),
                "candidate_parents": [],
                "supporting_evidence": {
                    "direct_sister_families": direct,
                    "usable_families": n,
                    "direct_sister_fraction": direct_frac,
                    "external_families": external,
                    "external_fraction": ext_frac,
                },
                "counter_evidence": {
                    "external_families": external,
                    "top_pair_families": top_pair_families,
                    "max_single_families": max_single_families,
                    "ambiguous_families": ambiguous,
                    "unmet_criteria": zero_unmet,
                },
                "thresholds_used": {
                    "min_classified": min_n,
                    "ext_ratio_cutoff": cutoff,
                    "max_pair_below_min_pair": min_pair,
                    "max_single_below_min_single": min_single,
                },
                "interpretation_note": ZERO_PARENT_INTERPRETATION_NOTE,
            },
        },
    }


def build_hyde_evidence(summary: dict[str, Any]) -> dict[str, Any]:
    """Explicitly separate primary-direction HyDe, not-run states, and ``diagnostics/`` sensitivity."""
    hyde_status = summary.get("hyde_status", "NOT_REQUESTED")
    hyde_requested = bool(summary.get("hyde_requested", False))
    hyde_attempted = bool(summary.get("hyde_attempted", False))
    call = summary.get("call", "unknown")
    stage2 = summary.get("stage2_hyde") or {}
    primary_arm = stage2.get("eligible_2copy") or {}
    pooled_rows = list(primary_arm.get("pooled") or ())
    target_row = next((x for x in pooled_rows if x.get("direction_role") == "target_H"), None)

    if not hyde_attempted:
        primary_state = "not_run"
        not_run_reason = "hyde_not_requested" if not hyde_requested else f"skipped_for_topology_call_{call}"
    elif hyde_status in _HYDE_PRIMARY_SIGNIFICANT_STATUSES:
        primary_state = "significant"
        not_run_reason = None
    elif hyde_status == "TARGET_H_VALID_NOT_SIGNIFICANT":
        primary_state = "not_significant"
        not_run_reason = None
    else:
        primary_state = "untestable_or_no_valid_estimate"
        not_run_reason = None

    replicated = None
    if hyde_status == "EXPLORATORY_REPLICATED_TARGET_H_SIGNAL":
        replicated = True
    elif hyde_status == "POOLED_SIGNAL_NOT_REPLICATED":
        replicated = False

    primary_direction = {
        "state": primary_state,
        "hyde_status": hyde_status,
        "not_run_reason": not_run_reason,
        "arm": "eligible_2copy" if hyde_attempted else None,
        "direction_role": "target_H",
        "P1": target_row.get("P1") if target_row else summary.get("P1"),
        "P2": target_row.get("P2") if target_row else summary.get("P2"),
        "Hybrid": target_row.get("Hybrid") if target_row else summary.get("target_id"),
        "valid": target_row.get("valid") if target_row else None,
        "status": target_row.get("status") if target_row else None,
        "Zscore": target_row.get("Zscore") if target_row else None,
        "P_tail": target_row.get("P_tail") if target_row else None,
        "log_p_tail": target_row.get("log_p_tail") if target_row else None,
        "Gamma": target_row.get("Gamma") if target_row else None,
        "replicated_across_batches": replicated,
    }

    diag_dir = summary.get("diagnostics_dir", "diagnostics")
    swap_rows = sorted(
        [
            {
                "direction_role": r.get("direction_role"),
                "P1": r.get("P1"),
                "P2": r.get("P2"),
                "Hybrid": r.get("Hybrid"),
                "status": r.get("status"),
                "valid": r.get("valid"),
                "Zscore": r.get("Zscore"),
                "P_tail": r.get("P_tail"),
                "Gamma": r.get("Gamma"),
            }
            for r in pooled_rows
            if r.get("direction_role") in ("swap_P1_as_H", "swap_P2_as_H")
        ],
        key=lambda item: str(item.get("direction_role") or ""),
    )

    secondary_arms: dict[str, Any] = {}
    for arm_name in ("external_sisters", "T1_only_diagnostic"):
        arm_data = stage2.get(arm_name)
        if not arm_data:
            continue
        arm_target = next((x for x in arm_data.get("pooled", ()) if x.get("direction_role") == "target_H"), None)
        secondary_arms[arm_name] = {
            "n_families": arm_data.get("n_families"),
            "status": arm_data.get("status"),
            "target_H_valid": arm_target.get("valid") if arm_target else None,
            "target_H_Zscore": arm_target.get("Zscore") if arm_target else None,
            "target_H_P_tail": arm_target.get("P_tail") if arm_target else None,
            "target_H_Gamma": arm_target.get("Gamma") if arm_target else None,
        }

    split_groups = int(summary.get("split_groups", 1) or 1)
    batch_rows = list(primary_arm.get("batch_summary") or ())
    target_id = summary.get("target_id")
    target_batch = next((x for x in batch_rows if x.get("Hybrid") == target_id), None)
    outgroup_sens = list(summary.get("outgroup_sensitivity") or ())
    threshold_sensitive = bool(summary.get("threshold_sensitive", False))

    return {
        "sampling_scope": SAMPLING_SCOPE_WITHIN_SAMPLED,
        "hyde_requested": hyde_requested,
        "hyde_attempted": hyde_attempted,
        "primary_direction": primary_direction,
        "sensitivity_diagnostics": {
            "diagnostics_dir": diag_dir,
            "direction_swap": {
                "file": f"{diag_dir}/hyde_stage2_results.tsv" if hyde_attempted else None,
                "results": swap_rows,
            },
            "secondary_arms": {
                "file": f"{diag_dir}/hyde_stage2_results.tsv" if hyde_attempted else None,
                "arms": secondary_arms,
            },
            "batch_replication": {
                "file": f"{diag_dir}/stage2_batch_summary.tsv" if (hyde_attempted and split_groups > 1) else None,
                "split_groups": split_groups,
                "target_H_batch": target_batch,
            },
            "outgroup_sensitivity": {
                "file": f"{diag_dir}/outgroup_sensitivity.tsv" if outgroup_sens else None,
                "n_comparisons": len(outgroup_sens),
            },
            "threshold_sensitivity": {
                "file": f"{diag_dir}/threshold_sensitivity.tsv",
                "threshold_sensitive": threshold_sensitive,
            },
        },
    }


def _format_hypothesis_line(hyp_key: str, hyp: dict[str, Any]) -> str:
    ev = hyp["supporting_evidence"]
    ce = hyp["counter_evidence"]
    parents_text = ",".join(hyp["candidate_parents"]) if hyp["candidate_parents"] else "NA"
    unmet = ",".join(ce["unmet_criteria"]) if ce["unmet_criteria"] else "none"
    if hyp_key == "two_extant_parents":
        return (
            f"status={hyp['status']}; label={hyp['label']}; parents={parents_text}; "
            f"top_pair={ev['top_pair_families']}/{ev['total_pair_families']} "
            f"(share_of_pairs={_fmt_ratio(ev['top_pair_share_of_pairs'])}, "
            f"share_of_external={ev['top_pair_families']}/{ev['external_families']}={_fmt_ratio(ev['top_pair_share_of_external'])}); "
            f"external={ev['external_families']}/{ev['usable_families']}({_fmt_ratio(ev['external_fraction'])}); "
            f"counter(competing_pairs={ce['competing_pair_families']},single={ce['single_families']},"
            f"direct={ce['direct_sister_families']},ambiguous={ce['ambiguous_families']}); "
            f"unmet={unmet}"
        )
    if hyp_key == "one_extant_parent":
        return (
            f"status={hyp['status']}; label={hyp['label']}; parents={parents_text}; "
            f"top_single={ev['top_single_families']}/{ev['external_families']} "
            f"(share_of_external={_fmt_ratio(ev['top_single_share_of_external'])}); "
            f"top_lineage_support={ev['top_lineage_support']}/{ev['top_lineage_observable']} "
            f"({_fmt_ratio(ev['top_lineage_support_fraction'])}); "
            f"observable_lineages={ev['observable_lineages_count']}; "
            f"external={ev['external_families']}/{ev['usable_families']}({_fmt_ratio(ev['external_fraction'])}); "
            f"counter(pairs={ce['total_pair_families']},competing_single={','.join(ce['competing_single_lineages']) or 'none'},"
            f"direct={ce['direct_sister_families']},ambiguous={ce['ambiguous_families']}); "
            f"unmet={unmet}"
        )
    return (
        f"status={hyp['status']}; label={hyp['label']}; parents=NA; "
        f"direct_sisters={ev['direct_sister_families']}/{ev['usable_families']} "
        f"({_fmt_ratio(ev['direct_sister_fraction'])}); "
        f"external={ev['external_families']}/{ev['usable_families']}({_fmt_ratio(ev['external_fraction'])}); "
        f"counter(external={ce['external_families']},top_pair={ce['top_pair_families']},"
        f"max_single={ce['max_single_families']},ambiguous={ce['ambiguous_families']}); "
        f"unmet={unmet}; note={hyp['interpretation_note']}"
    )


def _format_hyde_primary_line(hyde_ev: dict[str, Any]) -> str:
    p = hyde_ev["primary_direction"]
    if p["state"] == "not_run":
        return f"state=not_run; hyde_status={p['hyde_status']}; reason={p['not_run_reason']}"
    return (
        f"state={p['state']}; hyde_status={p['hyde_status']}; arm={p['arm']}; role={p['direction_role']}; "
        f"triple={p['P1']},{p['P2']}->{p['Hybrid']}; valid={p['valid']}; "
        f"Z={_fmt_ratio(p['Zscore'])}; P_tail={_fmt_ratio(p['P_tail'])}; "
        f"log_p_tail={_fmt_ratio(p['log_p_tail'])}; Gamma={_fmt_ratio(p['Gamma'])}; "
        f"replicated_across_batches={p['replicated_across_batches']}"
    )


def _format_hyde_sensitivity_line(hyde_ev: dict[str, Any]) -> str:
    sens = hyde_ev["sensitivity_diagnostics"]
    diag_dir = sens["diagnostics_dir"]
    swaps = sens["direction_swap"]["results"]
    if swaps:
        swap_text = ",".join(f"{r['direction_role']}:{r['status']}" for r in swaps)
    else:
        swap_text = "not_run"
    batch_info = sens["batch_replication"]
    batch_row = batch_info.get("target_H_batch")
    if batch_row is not None:
        batch_text = (
            f"{batch_row.get('nominal_groups')}/{batch_row.get('groups')}"
            f"(p_adj={_fmt_ratio(batch_row.get('p_adjusted'))})"
        )
    else:
        batch_text = "not_run"
    out_cnt = sens["outgroup_sensitivity"]["n_comparisons"]
    out_text = f"{out_cnt}_rows({sens['outgroup_sensitivity']['file']})" if out_cnt else "not_run"
    thresh_text = f"sensitive={sens['threshold_sensitivity']['threshold_sensitive']}({sens['threshold_sensitivity']['file']})"
    return (
        f"diagnostics_dir={diag_dir}; direction_swap={swap_text}; "
        f"batch_replication={batch_text}; outgroup_sensitivity={out_text}; "
        f"threshold_sensitivity={thresh_text}"
    )


def build_polyploid_type_lines(
    summary: dict[str, Any],
    result: dict[str, Any],
    params: dict[str, Any],
    target_id: str,
    valid_ids: set[str],
) -> tuple[str, list[str], list[str]]:
    """Build and validate ``Polyploid_type.txt`` key-value lines."""
    label, reasons = determine_polyploid_type(result, params)
    validate_species_clade_id(target_id, valid_ids, "Polyploid_type.txt.target", allow_na=False)
    validate_species_clade_id(summary.get("mrca_node"), valid_ids, "Polyploid_type.txt.mrca_node", allow_na=False)
    p1 = validate_species_clade_id(summary.get("P1"), valid_ids, "Polyploid_type.txt.P1", allow_na=True)
    p2 = validate_species_clade_id(summary.get("P2"), valid_ids, "Polyploid_type.txt.P2", allow_na=True)

    comparison = summary.get("hypothesis_comparison") or build_hypothesis_comparison(result, params)
    hyde_ev = summary.get("hyde_evidence") or build_hyde_evidence(summary)
    th = comparison["thresholds"]
    hyps = comparison["hypotheses"]

    lines = [
        f"polyploid_type\t{label}",
        f"target\t{target_id}",
        f"mrca_node\t{summary['mrca_node']}",
        f"parent_count\t{'NA' if result['parent_count'] is None else result['parent_count']}",
        f"P1\t{p1 or 'NA'}",
        f"P2\t{p2 or 'NA'}",
        f"call\t{result['call']}",
        f"usable_families\t{result['usable_families']}",
        f"external_families\t{result['external_families']}",
        f"direct_sister_families\t{result['direct_sister_families']}",
        f"ambiguous_families\t{result.get('ambiguous_families', 0)}",
        f"reason\t{'; '.join(reasons)}",
        f"hyde_status\t{summary['hyde_status']}",
        f"evidence_level\t{summary['evidence_level']}",
        f"summary\t{summary['message']}",
        f"cautions\t{' | '.join(summary['cautions'])}",
        f"sampling_scope\t{SAMPLING_SCOPE_WITHIN_SAMPLED}",
        f"formal_origin_model\t{FORMAL_ORIGIN_MODEL_PENDING}",
        f"formal_origin_model_note\t{FORMAL_ORIGIN_MODEL_NOTE}",
        f"zero_parent_note\t{ZERO_PARENT_INTERPRETATION_NOTE}",
        (
            "thresholds\t"
            f"min_classified={th['min_classified']}; min_pair={th['min_pair']}; "
            f"min_single_parent={th['min_single_parent']}; ext_ratio_cutoff={th['ext_ratio_cutoff']:g}"
        ),
        f"hypothesis_two_extant_parents\t{_format_hypothesis_line('two_extant_parents', hyps['two_extant_parents'])}",
        f"hypothesis_one_extant_parent\t{_format_hypothesis_line('one_extant_parent', hyps['one_extant_parent'])}",
        f"hypothesis_zero_extant_parents\t{_format_hypothesis_line('zero_extant_parents', hyps['zero_extant_parents'])}",
        f"hyde_primary_direction\t{_format_hyde_primary_line(hyde_ev)}",
        f"hyde_sensitivity_diagnostics\t{_format_hyde_sensitivity_line(hyde_ev)}",
    ]
    return label, reasons, lines


def build_per_unit_topologies_rows(
    rows: Sequence[dict[str, Any]],
    valid_ids: set[str],
) -> list[dict[str, Any]]:
    """Sort and validate all unit rows for ``per_unit_topologies.tsv`` without mutating inputs."""
    ordered: list[dict[str, Any]] = []
    for r in sorted(rows, key=lambda r: (r["og_id"], r["unit_idx"], r["unit_id"])):
        copy_r = dict(r)
        raw_ug = copy_r.get("unit_genes")
        if isinstance(raw_ug, (list, tuple, set)):
            copy_r["unit_genes"] = ",".join(sorted(str(g) for g in raw_ug))
        ordered.append(copy_r)
    validate_table_species_columns(
        ordered,
        valid_ids,
        [("sister1", True), ("sister2", True)],
        "per_unit_topologies.tsv",
    )
    for idx, row in enumerate(ordered, 1):
        unit_sp = row.get("unit_species") or ""
        for sp in (tok for tok in unit_sp.split(",") if tok):
            validate_species_clade_id(
                sp,
                valid_ids,
                f"per_unit_topologies.tsv[row {idx}].unit_species",
                allow_na=False,
            )
    return ordered


def build_gd_gene_pairs_rows(
    rows: Sequence[dict[str, Any]],
    valid_ids: set[str],
) -> list[dict[str, Any]]:
    """Build and validate strict 9-column rows for ``gd.gene_pairs.txt``."""
    usable_rows = [
        r
        for r in rows
        if r["status"] == "usable"
        and r.get("status") not in EXCLUDED_LT2_STATUSES
        and len(r.get("sides") or ()) == 2
    ]
    usable_rows.sort(key=lambda r: (r["og_id"], r["unit_idx"], r["unit_id"]))
    out_rows: list[dict[str, Any]] = []
    for r in usable_rows:
        s1, s2 = r["sides"][0], r["sides"][1]
        out_rows.append(
            dict(
                tree_ID=r["og_id"],
                gd_id=r["unit_id"],
                TopologyID=r["topo_class"],
                targetGene1=",".join(sorted(s1["genes"])),
                Gene1_sister=s1.get("sister_node_id") or s1["sister_id"],
                sister1_support=s1["sister_support"],
                targetGene2=",".join(sorted(s2["genes"])),
                Gene2_sister=s2.get("sister_node_id") or s2["sister_id"],
                sister2_support=s2["sister_support"],
            )
        )
    validate_table_species_columns(
        out_rows,
        valid_ids,
        [("Gene1_sister", False), ("Gene2_sister", False)],
        "gd.gene_pairs.txt",
    )
    return out_rows


def build_and_validate_public_tables(
    *,
    rows: Sequence[dict[str, Any]],
    voters: Sequence[dict[str, Any]],
    counts: dict[str, int],
    ogcounts: dict[str, int],
    groups: dict[str, set[str]],
    result: dict[str, Any],
    summary: dict[str, Any],
    params: dict[str, Any],
    target_id: str,
    valid_ids: set[str],
    per_unit_extra_rows: Sequence[dict[str, Any]] = (),
    extra_validations: Sequence[tuple[Sequence[dict[str, Any]], Sequence[tuple[str, bool]], str]] = (),
) -> PublicTablesBundle:
    """Build and validate all public tables in memory before any file is written.

    Raises ``InputError`` on any invalid species/clade ID or forbidden status token,
    guaranteeing zero partial files on failure.
    """
    validate_species_clade_id(target_id, valid_ids, "target", allow_na=False)
    validate_species_clade_id(summary.get("mrca_node"), valid_ids, "mrca_node", allow_na=False)
    validate_species_clade_id(summary.get("outgroup"), valid_ids, "outgroup", allow_na=True)
    validate_species_clade_id(summary.get("P1"), valid_ids, "P1", allow_na=True)
    validate_species_clade_id(summary.get("P2"), valid_ids, "P2", allow_na=True)

    topo_rows = build_topo_summary_rows(rows, counts, ogcounts, target_id, summary.get("P1"), summary.get("P2"))
    spm_rows = build_sister_pair_matrix_rows(voters, groups, result, valid_ids)
    label, reasons, pt_lines = build_polyploid_type_lines(summary, result, params, target_id, valid_ids)
    per_unit_rows = build_per_unit_topologies_rows([*rows, *per_unit_extra_rows], valid_ids)
    gd_rows = build_gd_gene_pairs_rows(rows, valid_ids)

    for extra_rows, column_specs, table_name in extra_validations:
        validate_table_species_columns(extra_rows, valid_ids, column_specs, table_name)

    return PublicTablesBundle(
        topo_summary_rows=topo_rows,
        sister_pair_matrix_rows=spm_rows,
        polyploid_label=label,
        polyploid_reasons=reasons,
        polyploid_type_lines=pt_lines,
        per_unit_rows=per_unit_rows,
        gd_gene_pairs_rows=gd_rows,
    )


def write_public_tables(out_dir: Path | str, bundle: PublicTablesBundle) -> None:
    """Write all five pre-validated public tables to ``out_dir``."""
    base = Path(out_dir)
    write_tsv(base / "topo_summary.tsv", TOPO_SUMMARY_FIELDS, bundle.topo_summary_rows)
    write_tsv(base / "sister_pair_matrix.tsv", SISTER_PAIR_MATRIX_FIELDS, bundle.sister_pair_matrix_rows)
    (base / "Polyploid_type.txt").write_text("\n".join(bundle.polyploid_type_lines) + "\n", encoding="utf-8")
    write_tsv(base / "per_unit_topologies.tsv", PER_UNIT_TOPOLOGIES_FIELDS, bundle.per_unit_rows)
    write_tsv(base / "gd.gene_pairs.txt", GD_GENE_PAIRS_FIELDS, bundle.gd_gene_pairs_rows)


def write_topo_summary(path, rows, counts, ogcounts, target_id, p1, p2):
    """Write default public ``topo_summary.tsv`` with unit, OG, and representative OG counts."""
    out_rows = build_topo_summary_rows(rows, counts, ogcounts, target_id, p1, p2)
    write_tsv(path, TOPO_SUMMARY_FIELDS, out_rows)
    return out_rows


def write_sister_pair_matrix(path, voters, groups, result, target_id, valid_ids):
    """Write consolidated ``sister_pair_matrix.tsv`` with ``row_kind=pair`` and ``candidate`` rows."""
    del target_id  # Retained in signature for compatibility; pair rows are validated against valid_ids.
    out_rows = build_sister_pair_matrix_rows(voters, groups, result, valid_ids)
    write_tsv(path, SISTER_PAIR_MATRIX_FIELDS, out_rows)
    return out_rows


def write_polyploid_type(path, summary, result, params, target_id, valid_ids):
    """Write ``Polyploid_type.txt`` with one of the three labels or ``NONE_DETERMINED`` + reasons."""
    label, reasons, lines = build_polyploid_type_lines(summary, result, params, target_id, valid_ids)
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")
    return label, reasons


def write_per_unit_topologies(path, rows, valid_ids):
    """Write ``per_unit_topologies.tsv`` with unique columns and validated real species/clade IDs."""
    ordered = build_per_unit_topologies_rows(rows, valid_ids)
    write_tsv(path, PER_UNIT_TOPOLOGIES_FIELDS, ordered)
    return ordered


def write_gd_gene_pairs(path, rows, valid_ids):
    """Write strict 9-column ``gd.gene_pairs.txt`` with stably joined target genes and real sister IDs."""
    out_rows = build_gd_gene_pairs_rows(rows, valid_ids)
    write_tsv(path, GD_GENE_PAIRS_FIELDS, out_rows)
    return out_rows
