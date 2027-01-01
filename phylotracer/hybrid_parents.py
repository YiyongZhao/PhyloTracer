"""Target-first sister discovery. One deterministic vote per family; no GD prerequisite."""

from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from itertools import islice
from pathlib import Path
import csv
import json
import logging
import math
import shutil

from phylotracer import read_phylo_tree
from phylotracer.input_checks import (
    InputError,
    RunError,
    read_gene_to_species,
    read_two_column_map,
    read_two_columns,
    skip_if_unrooted,
)
from phylotracer import hybrid_prescreen as hp
from phylotracer.hybrid_public_tables import (
    EXCLUDED_LT2_STATUSES,
    FORMAL_ORIGIN_MODEL_NOTE,
    FORMAL_ORIGIN_MODEL_PENDING,
    GD_GENE_PAIRS_FIELDS,
    PER_UNIT_TOPOLOGIES_FIELDS,
    POLYPLOID_NONE_DETERMINED,
    POLYPLOID_ONE_PARENT,
    POLYPLOID_TWO_PARENTS,
    POLYPLOID_ZERO_PARENTS,
    PublicTablesBundle,
    SAMPLING_SCOPE_WITHIN_SAMPLED,
    SISTER_PAIR_MATRIX_FIELDS,
    TOPO_SUMMARY_FIELDS,
    ZERO_PARENT_INTERPRETATION_NOTE,
    _STATUS_ONLY_TOKENS,
    build_and_validate_public_tables,
    build_gd_gene_pairs_rows,
    build_hyde_evidence,
    build_hypothesis_comparison,
    build_per_unit_topologies_rows,
    build_polyploid_type_lines,
    build_sister_pair_matrix_rows,
    build_topo_summary_rows,
    determine_polyploid_type,
    ensure_numbered_species_tree,
    resolve_species_clade_id,
    valid_species_tree_ids,
    validate_species_clade_id,
    validate_table_species_columns,
    write_gd_gene_pairs,
    write_per_unit_topologies,
    write_polyploid_type,
    write_public_tables,
    write_sister_pair_matrix,
    write_topo_summary,
    write_tsv as table,
)

log = logging.getLogger(__name__)

_TOPOLOGY_DIAGNOSTIC_FILES = (
    "family_qc.tsv",
    "parent_candidates.tsv",
    "parent_pairs.tsv",
    "copy_classification.tsv",
    "threshold_sensitivity.tsv",
)
_HYDE_DIAGNOSTIC_FILES = (
    "unit_selection.tsv",
    "hyde_candidate_families.tsv",
    "alignment_qc.tsv",
    "hyde_stage2_results.tsv",
    "hyde_stage2_site_patterns.tsv",
    "site_pattern_bootstrap.tsv",
    "stage2_family_assignments.tsv",
    "stage2_batch_summary.tsv",
    "paired_outgroup_genes.tsv",
    "outgroup_sensitivity.tsv",
)


def parse_list(value, option):
    if not value:
        return []
    items = [x.strip() for x in value.split(",")]
    if not all(items) or len(set(items)) != len(items):
        raise InputError(f"{option} requires distinct nonempty species names")
    return items


def design(args, tree, mapping):
    ensure_numbered_species_tree(tree)
    leaves = set(tree.get_leaf_names())
    if len(args.mrca_node) != 1:
        raise InputError("Provide exactly one --mrca_node SP1,SP2")
    pair = parse_list(args.mrca_node[0], "--mrca_node")
    if len(pair) != 2 or not set(pair) <= leaves:
        raise InputError("--mrca_node requires two distinct species in the species tree")
    node = tree.get_common_ancestor(*pair)
    scope = set(node.get_leaf_names())
    target = set(parse_list(args.target_species, "--target_species"))
    if not target or not target < scope or not target <= set(mapping.values()):
        raise InputError("--target_species must be mapped and strictly inside the focal MRCA")
    hp._check_monophyletic(node, target, "--target_species")
    target_id = resolve_species_clade_id(tree, target)
    if len(target) > 1 and args.copy_mode != "two_clades":
        raise InputError("A multi-species --target_species requires --copy_mode two_clades")
    out = args.outgroup_species
    others = parse_list(args.compare_outgroups, "--compare_outgroups")
    if out and (out not in leaves - scope or out in others):
        raise InputError("--outgroup_species must be outside the MRCA and distinct from comparison outgroups")
    if set(others) - (leaves - scope):
        raise InputError("--compare_outgroups must be outside the MRCA")
    if args.hyde and target_id in {out, *others}:
        raise InputError("The target clade ID collides with an outgroup. Rename the species labels.")
    if args.hyde and not set([out, *others]) <= set(mapping.values()):
        raise InputError("Every --outgroup_species and --compare_outgroups species must occur in --input_imap")
    if args.hyde and not out:
        raise InputError("--hyde requires --outgroup_species outside the MRCA")
    labels = (
        read_two_column_map(args.lineage_map, "--lineage_map", "species<TAB>lineage", "species", "lineage")
        if args.lineage_map
        else {}
    )
    if set(labels) - leaves:
        raise InputError("--lineage_map contains species absent from the species tree")
    raw_groups = defaultdict(set)
    for sp in sorted(scope - target):
        name = labels.get(sp, sp)
        if (
            name in target
            or name == "+".join(sorted(target))
            or name == target_id
            or name in {out, "H", "none", "outer", "mixed", "unresolved", "polytomy", "NA"}
            or name in others
            or any(c in name for c in ",|\t\n ")
        ):
            raise InputError(f"Ambiguous or reserved lineage name {name!r}. Use unique labels in --lineage_map.")
        raw_groups[name].add(sp)
    groups = {}
    for members in raw_groups.values():
        hp._check_monophyletic(node, members, "--lineage_map")
        clade_id = resolve_species_clade_id(tree, members)
        if clade_id == target_id or clade_id in {out, *others}:
            raise InputError(f"Species-tree clade ID {clade_id!r} collides with target or outgroup.")
        groups[clade_id] = members
    return node, scope, target, groups, others


def vote_summary(rows, names, min_n, min_pair, min_single, cutoff):
    """One representative per OG. Ambiguity and unobservability are distinct from no support."""
    usable = [r for r in rows if r["status"] == "usable" and r["present"]]
    n = len(usable)
    external = sum(r["relation"] != "direct_H" for r in usable)
    ext = external / n if n else None
    relations = Counter(r["relation"] for r in usable)
    support = Counter()
    pairs = Counter()
    present = Counter()
    one = Counter()
    for r in usable:
        present.update(r["present"])
        hits = sorted(set(r["hits"]))
        support.update(hits)
        if len(hits) == 2:
            pairs[tuple(hits)] += 1
        elif len(hits) == 1 and r["relation"] == "single":
            one[hits[0]] += 1
    evidence = sorted(names, key=lambda x: (-support[x], x))

    def result(call, why, parents=()):
        return dict(
            call=call,
            reason=why,
            parents=list(parents),
            parent_count=len(parents) if call in ("zero", "one", "two") else None,
            usable_families=n,
            external_families=external,
            external_fraction=ext,
            direct_sister_families=relations["direct_H"],
            ambiguous_families=sum(relations[k] for k in ("unresolved", "mixed_lineages", "same_lineage")),
            relation_counts=dict(relations),
            support=dict(support),
            single=dict(one),
            observable=dict(present),
            pairs=[
                dict(parent1=a, parent2=b, families=k)
                for (a, b), k in sorted(pairs.items(), key=lambda kv: (-kv[1], kv[0]))
            ],
        )

    if n < min_n or not present:
        return result("insufficient", "too_few_families_or_no_non_target_observed")
    if ext < cutoff and (max(pairs.values(), default=0) >= min_pair or max(one.values(), default=0) >= min_single):
        return result("ambiguous", "low_external_fraction_but_recurrent_signal")
    if ext < cutoff or external == 0:
        return result("zero", "direct_sisters_dominate")
    # Require a majority of resolved distinct pairs and a minimum share of external OGs.
    # The fraction floor scales with data volume; it is an exploratory setting, not a p-value.
    winners = [p for p, k in pairs.items() if k >= min_pair and k * 2 > sum(pairs.values()) and k >= cutoff * external]
    if len(winners) == 1:
        pair = sorted(winners[0], key=lambda x: (-support[x], x))
        return result("two", "recurrent_distinct_sister_pair", pair)
    if pairs and max(pairs.values()) >= min_pair:
        return result("ambiguous", "competing_or_weak_pairs")
    if evidence and one[evidence[0]] >= min_single and one[evidence[0]] * 2 > external:
        top = evidence[0]
        if len(present) < 2:
            return result("insufficient", "no_alternative_lineage_observable")
        if any(support[x] >= min_single and support[x] >= cutoff * external for x in evidence[1:]):
            return result("ambiguous", "multiple_single_sister_signals")
        return result("one", "dominant_single_sister", [top])
    return result("ambiguous", "insufficient_or_conflicting_external_support")


def read_trees(families, threads):
    def load(item):
        og, path = item
        tree = read_phylo_tree(path)
        return og, path, tree, hp._tree_support_metadata(tree, path)

    it = iter(sorted(families.items()))
    if threads == 1:
        yield from map(load, it)
        return
    with ThreadPoolExecutor(max_workers=threads) as pool:
        while batch := list(islice(it, threads * 3)):
            yield from pool.map(load, batch)


def _resolve_sister_node_id(sister_id, sps, tree):
    """Resolve a sister species set to a real species-tree leaf or LCA internal node ID.

    Returns ``None`` (so ``build_gd_gene_pairs_rows`` fails closed instead of writing ``NA``)
    when the species set is empty, when ``tree`` is missing for multi-species sets, or when
    the species-tree LCA internal node is unnumbered.
    """
    if sister_id is not None:
        return sister_id
    if not sps:
        return None
    if len(sps) == 1:
        return next(iter(sps))
    if tree is None:
        return None
    mrca = tree.get_common_ancestor(*sorted(sps))
    return mrca.name or None


def discover(args, families, mapping, scope, target, groups, extra, labels, tree=None, excluded_lt2_records=None):
    by_sp = {sp: name for name, sps in groups.items() for sp in sps}
    stats = Counter()
    complexity = Counter()
    records = []
    seen = {}
    for og, path, tr, (scale, source, numeric) in read_trees(families, args.threads):
        stats["trees"] += 1
        if skip_if_unrooted(tr, og, path, "Hybrid_Tracer"):
            stats["unrooted"] += 1
            continue
        leaves = {leaf.name: leaf for leaf in tr}
        for gene in leaves:
            if gene in seen and seen[gene] != og:
                raise InputError(f"Gene {gene} repeated across families {seen[gene]} and {og}. Use distinct IDs.")
            seen[gene] = og
        outs = {
            sp: sorted(g for g in leaves if mapping[g] == sp)
            for sp in ([args.outgroup_species] if args.outgroup_species else []) + extra
        }
        og_out = outs.get(args.outgroup_species, [])
        stats["trees_with_requested_outgroup"] += int(bool(og_out))
        units = hp.maximal_pure_clades(tr, scope, mapping, allow_root=True)
        for idx, u in enumerate(units, 1):
            stats["focal_units"] += 1
            genes = sorted(u.get_leaf_names())
            sp = {mapping[g] for g in genes}
            hs = [leaves[g] for g in genes if mapping[g] in target]
            if len(hs) < 2:
                complexity[f"{len(hs)}_target_genes"] += 1
                if excluded_lt2_records is not None:
                    lt2_status = "zero_target_genes" if len(hs) == 0 else "single_target_gene"
                    lt2_topo = "Excluded_zero_target_genes" if len(hs) == 0 else "Excluded_single_target_gene"
                    excluded_lt2_records.append(
                        dict(
                            og_id=og,
                            unit_id=hp._node_stable_id(u),
                            unit_idx=idx,
                            family_vote=False,
                            status=lt2_status,
                            relation="excluded",
                            topo_class=lt2_topo,
                            topology_note=f"excluded_{lt2_status}",
                            observed_topology_newick=hp._canonical_observed_newick(u) + ";",
                            copy1_genes=hs[0].name if len(hs) == 1 else None,
                            copy2_genes=None,
                            copy1_support=None,
                            copy2_support=None,
                            sister1=None,
                            sister2=None,
                            sister1_status="unresolved",
                            sister2_status="unresolved",
                            sister1_genes=None,
                            sister2_genes=None,
                            lca_support=None,
                            sister1_support=None,
                            sister2_support=None,
                            nested_mid_support=None,
                            parent_clade_support=None,
                            raw_target_gene_count=len(hs),
                            target_clade_count=len(hs),
                            copy_complexity=f"{len(hs)}_target_genes",
                            unit_species=",".join(sorted(sp)),
                            support_source=source,
                            n_outgroup_genes=len(og_out),
                            tandem_status="unknown",
                            subgenome_status="unknown",
                            unit_genes=genes,
                        )
                    )
                continue
            pure = hp.maximal_pure_clades(u, target, mapping, allow_root=True)
            cp = hs if args.copy_mode == "strict_2_genes" else pure
            if len(cp) == 1 and len(cp[0].children) == 2:
                cp = cp[0].children
            kind = "strict_2_genes"
            reason = ""
            relation = "unresolved"
            if len(pure) == 1 and len(hs) > 2 and len(target) == 1:
                kind = "multi_gene_pure_H_clade"
                reason = "multi_gene_H_clade"
            elif len(cp) != 2:
                kind = "complex_copy_number"
                reason = "not_two_copies"
            elif len(hs) > 2:
                kind = "two_clades_with_within_lineage_dup"
            if len(target) > 1 and len(cp) == 2 and not reason:
                represented = [{mapping[g] for g in c.get_leaf_names()} for c in cp]
                if any(members != target for members in represented):
                    reason = "target_clade_not_replicated"
                    kind = "unresolved_target_clade"
                elif len(pure) == 1:
                    kind = "replicated_sister_clades"
                else:
                    kind = "replicated_target_clades"
            complexity[kind] += 1
            uid = hp._node_stable_id(u)
            present = {by_sp[x] for x in sp - target}
            base = dict(
                og_id=og,
                unit_id=uid,
                unit_idx=idx,
                raw_target_gene_count=len(hs),
                target_clade_count=len(pure),
                copy_complexity=kind,
                unit_species=",".join(sorted(sp)),
                support_source=source,
                present=present,
                unit_genes=genes,
                n_unit_species=len(sp),
                n_unit_leaves=len(genes),
                hits=[],
                sides=[],
                out_genes=og_out,
                n_outgroup_genes=len(og_out),
                relation=relation,
                topology_note="",
                observed_topology_newick=hp._canonical_observed_newick(u) + ";",
                status=reason or "usable",
                lca_support=None,
                nested_mid_support=None,
                parent_clade_support=None,
                copy1_genes=None,
                copy2_genes=None,
                copy1_support=None,
                copy2_support=None,
                sister1=None,
                sister2=None,
                sister1_status="unresolved",
                sister2_status="unresolved",
                sister1_genes=None,
                sister2_genes=None,
                sister1_support=None,
                sister2_support=None,
                tandem_status="unknown",
                subgenome_status="unknown",
                family_genes=tuple(leaves),
            )
            records.append(base)
            if reason:
                continue
            a, b = sorted(cp, key=lambda c: sorted(c.get_leaf_names()))
            lca = u.get_common_ancestor(a, b)
            passed, val = hp._eval_node_support(lca, args.sister_support, scale, numeric)
            base["lca_support"] = val
            if len(lca.children) != 2:
                reason = "polytomy_at_LCA"
            elif not passed:
                reason = "low_LCA_support"
            sides = []
            for c in [a, b]:
                ok, cv = hp._eval_node_support(c, args.copy_support, scale, numeric)
                good, sv = hp._eval_node_support(c.up, args.sister_support, scale, numeric)
                if not ok:
                    reason = reason or "low_copy_support"
                siblings = c.get_sisters()
                sib = sorted(g for n in siblings for g in n.get_leaf_names())
                sps = {mapping[g] for g in sib}
                if len(siblings) != 1:
                    reason = reason or "polytomy_at_sister"
                if not good:
                    reason = reason or "low_sister_support"
                if sps <= target:
                    label = "H"
                    if len(sps) == 1:
                        sister_id = next(iter(sps))
                        sister_status = "direct_target"
                    elif tree is not None:
                        mrca_sps = tree.get_common_ancestor(*sorted(sps))
                        if set(mrca_sps.get_leaf_names()) == sps and mrca_sps.name:
                            sister_id = mrca_sps.name
                            sister_status = "direct_target"
                        else:
                            sister_id = None
                            sister_status = "unresolved"
                    else:
                        sister_id = None
                        sister_status = "unresolved"
                elif target & sps:
                    label = "outer"
                    sister_id = None
                    sister_status = "outer"
                else:
                    tags = {by_sp[x] for x in sps}
                    if len(tags) == 1:
                        label = next(iter(tags))
                        sister_id = label
                        sister_status = "resolved"
                    else:
                        label = "mixed"
                        sister_id = None
                        sister_status = "mixed"
                if len(siblings) != 1:
                    sister_id = None
                    sister_status = "unresolved"
                sister_node_id = _resolve_sister_node_id(sister_id, sps, tree)
                sides.append(
                    dict(
                        genes=sorted(c.get_leaf_names()),
                        copy_support=cv,
                        sister=label,
                        sister_id=sister_id,
                        sister_node_id=sister_node_id,
                        sister_status=sister_status,
                        sister_genes=sib,
                        sister_support=sv,
                    )
                )
            base["sides"] = sides
            if labels:
                sets = [{labels.get(g) for g in side["genes"]} for side in sides]
                base["subgenome_status"] = (
                    "partial_or_mixed"
                    if any(None in z or len(z) != 1 for z in sets)
                    else "same"
                    if sets[0] == sets[1]
                    else "different"
                )
            tags = [s["sister"] for s in sides]
            hits = [t for t in tags if t in groups]
            if "mixed" in tags:
                relation = "mixed_lineages"
            elif tags == ["H", "H"]:
                relation = "direct_H"
            elif len(hits) == 2:
                relation = "pair" if hits[0] != hits[1] else "same_lineage"
            elif len(hits) == 1:
                relation = "single"
            else:
                relation = "unresolved"
            base.update(status=reason or "usable", relation=relation, hits=hits if not reason else [])
            if not reason and args.hyde and og_out:
                base["distances"] = {
                    s: {g: u.get_distance(leaves[g], topology_only=True) for g in gs} for s, gs in outs.items()
                }
            base["tree_path"] = path
    return records, stats, complexity


def choose(rows):
    pool = defaultdict(list)
    for r in rows:
        if r["status"] == "usable" and r.get("status") not in EXCLUDED_LT2_STATUSES and r["present"]:
            pool[r["og_id"]].append(r)
    for og in sorted(pool):
        yield min(pool[og], key=lambda r: (-r["n_unit_species"], -r["n_unit_leaves"], r["unit_id"]))


def interpret(stage, groups):
    primary = stage["arms"]["eligible_2copy"]
    if not primary.get("n_families"):
        return "NO_USABLE_ALIGNMENTS"
    row = next((x for x in primary.get("pooled", ()) if x.get("direction_role") == "target_H"), None)
    if stage.get("n_valid_tests") == 0:
        return "NO_VALID_HYDE_ESTIMATES"
    if not row or not row.get("valid") or not 0 < (row.get("Gamma") or 0) < 1:
        return "TARGET_H_UNTESTABLE"
    if not math.isfinite(row.get("Zscore") or 0) or row.get("Zscore") is None or abs(row["Zscore"]) == 99999.9:
        return "TARGET_H_UNTESTABLE"
    tail = row.get("P_tail")
    log_tail = row.get("log_p_tail")
    if tail is not None and not 0 <= tail <= 1:
        return "TARGET_H_UNTESTABLE"
    if log_tail is not None and (not math.isfinite(log_tail) or log_tail > 0):
        return "TARGET_H_UNTESTABLE"
    if tail is None and log_tail is None:
        return "TARGET_H_UNTESTABLE"
    if primary.get("n_resample_units", 0) < 2:
        return "INSUFFICIENT_INDEPENDENT_UNITS"
    significant = log_tail < math.log(0.05) if log_tail is not None else tail < 0.05
    if row["Zscore"] <= 0 or not significant:
        return "TARGET_H_VALID_NOT_SIGNIFICANT"
    if groups == 1:
        return "EXPLORATORY_POOLED_TARGET_H_SIGNAL"
    adjusted = [x.get("p_adjusted") for x in primary.get("batch_summary", ()) if x.get("Hybrid") == row.get("Hybrid")]
    if not adjusted or adjusted[0] is None:
        return "POOLED_SIGNAL_REPLICATION_UNTESTABLE"
    return "EXPLORATORY_REPLICATED_TARGET_H_SIGNAL" if adjusted[0] < 0.05 else "POOLED_SIGNAL_NOT_REPLICATED"


def detect_shared_wgd_candidate(voters, groups, target, sptree, result, min_pair: int = 20):
    """Detect when both target copies predominantly sister the same single external lineage.

    This pattern is expected when the single target species shares a whole-genome duplication
    (WGD) with a closely related polyploid (e.g., tetraploid TTUR and hexaploid TAES sharing
    an AABB event). Returns an advisory dict suggesting testing their shared MRCA as a joint
    target clade, or ``None`` when no dominant same-lineage sister signal is present.
    Never modifies the primary parent call or thresholds.
    """
    if len(target) != 1 or not voters:
        return None
    target_sp = next(iter(target))
    same_counts = Counter(
        r["hits"][0]
        for r in voters
        if r.get("relation") == "same_lineage" and r.get("hits") and r["hits"][0] in groups
    )
    if not same_counts:
        return None

    partner_lineage, same_n = min(same_counts.items(), key=lambda kv: (-kv[1], kv[0]))
    usable_n = len(voters)
    external_n = sum(1 for r in voters if r.get("relation") in ("pair", "same_lineage", "single"))
    top_pair_n = max((int(p.get("families", 0)) for p in (result.get("pairs") or ())), default=0)

    same_frac = same_n / usable_n if usable_n else 0.0
    ext_frac = same_n / external_n if external_n else 0.0
    min_floor = max(int(min_pair), 10)
    dominant = (
        same_n >= min_floor
        and (
            same_frac >= 0.50
            or (ext_frac >= 0.50 and same_n >= max(2 * top_pair_n, min_floor))
        )
    )
    if not dominant:
        return None

    partner_members = sorted(groups[partner_lineage])
    combined = sorted(set(target) | set(partner_members))
    mrca_node_name = None
    monophyletic = False
    if sptree is not None and len(combined) >= 2:
        try:
            mrca = sptree.get_common_ancestor(*combined)
            mrca_node_name = mrca.name or None
            monophyletic = set(mrca.get_leaf_names()) == set(combined)
        except Exception:
            mrca_node_name = None
            monophyletic = False

    suggested_target = ",".join(combined) if monophyletic else None
    pct = 100.0 * same_frac
    if monophyletic and suggested_target:
        mrca_label = mrca_node_name or "shared MRCA"
        message = (
            f"SHARED_WGD_CANDIDATE | {same_n}/{usable_n} ({pct:.1f}%) voting families place both copies of "
            f"{target_sp} as direct sisters to {partner_lineage}. This pattern is consistent with a shared WGD "
            f"with {partner_lineage}; consider re-running at their shared MRCA ({mrca_label}) as a joint target "
            f"clade (--target_species {suggested_target} --copy_mode two_clades) to trace parental lineages."
        )
    else:
        message = (
            f"SHARED_WGD_CANDIDATE | {same_n}/{usable_n} ({pct:.1f}%) voting families place both copies of "
            f"{target_sp} as direct sisters to {partner_lineage}. This pattern is consistent with a shared WGD "
            f"or close paralogy with {partner_lineage}; inspect gene trees and consider clade-level or pruned-taxon "
            f"parental tracing."
        )
    return {
        "detected": True,
        "target_species": target_sp,
        "partner_lineage": partner_lineage,
        "partner_members": partner_members,
        "same_lineage_families": same_n,
        "usable_families": usable_n,
        "external_families": external_n,
        "same_lineage_fraction": same_frac,
        "external_same_lineage_fraction": ext_frac,
        "top_distinct_pair_families": top_pair_n,
        "mrca_node": mrca_node_name,
        "monophyletic_in_species_tree": monophyletic,
        "suggested_target_species": suggested_target,
        "suggested_copy_mode": "two_clades" if monophyletic else None,
        "message": message,
    }


def describe(result):
    parents = result["parents"]
    call = result["call"]
    if call == "two":
        return (
            f"Allopolyploidy candidate with two extant parental lineages "
            f"({parents[0]} and {parents[1]}) within sampled taxa"
        )
    if call == "one":
        return (
            f"Polyploidy candidate with one extant parental lineage "
            f"({parents[0]}) within sampled taxa"
        )
    if call == "zero":
        return (
            "No confident extant parental lineage detected within sampled taxa "
            "(either allopolyploidy with unsampled/extinct parents or autopolyploidy)"
        )
    if call == "insufficient":
        return "Insufficient evidence within sampled taxa to determine the number of extant parental lineages"
    return "Conflicting or insufficient parental evidence within sampled taxa; manual review required"


def annotate(rows, args, mapping, target, groups, result, outgroups):
    """Describe topology relative to the discovered parents without pruning alternative species."""
    parents = result["parents"]
    p1 = parents[0] if parents else None
    p2 = parents[1] if len(parents) > 1 else None
    candidates = []
    counts = Counter()
    ogcounts = Counter()
    alt = {}
    last = None
    for r in rows:
        og = r["og_id"]
        sides = r["sides"]
        topo = "Other_complex"
        status = r["status"]
        if status != "usable":
            topo = {
                "multi_gene_H_clade": "Multi_gene_H_clade",
                "low_LCA_support": "Filtered_low_LCA_support",
                "low_copy_support": "Filtered_low_copy_support",
                "low_sister_support": "Filtered_low_sister_support",
                "polytomy_at_LCA": "Other_polytomy_at_LCA",
                "polytomy_at_sister": "Other_polytomy_at_sister",
            }.get(status, "Excluded_copy_structure")
        elif r["relation"] == "direct_H":
            topo = "T4"
        elif p1:
            if last != og:
                tr = read_phylo_tree(r["tree_path"])
                scale, _, numeric = hp._tree_support_metadata(tr, r["tree_path"])
                last = og
                leaves = {lf.name: lf for lf in tr}

            def ancestor(genes, _leaves=leaves, _tree=tr):
                ns = [_leaves[g] for g in genes]
                return ns[0] if len(ns) == 1 else _tree.get_common_ancestor(*ns)

            u = ancestor(r["unit_genes"])
            cp = [ancestor(s["genes"]) for s in sides]
            cls = hp.classify_two_copy_unit(
                u, *cp, target, p1, groups[p1], p2, groups.get(p2, set()), mapping, args.sister_support, scale, numeric
            )
            topo = cls["topo_class"]
            r["nested_mid_support"] = cls["nested_mid_support"]
            r["parent_clade_support"] = cls["parent_clade_support"]
            if cls["filter_reason"]:
                r["topology_note"] = cls["filter_reason"]
            if list(cls["copy1_genes"]) != sides[0]["genes"]:
                sides.reverse()
        if status == "usable" and not r["present"]:
            r["topology_note"] = "no_comparison_lineage_no_vote"
        r["topo_class"] = topo
        counts[topo] += 1
        if r["family_vote"]:
            ogcounts[topo] += 1
        for i, side in enumerate(sides, 1):
            r[f"copy{i}_genes"] = ",".join(side["genes"])
            r[f"copy{i}_support"] = side["copy_support"]
            r[f"sister{i}"] = side["sister_id"]
            r[f"sister{i}_status"] = side["sister_status"]
            r[f"sister{i}_genes"] = ",".join(side["sister_genes"])
            r[f"sister{i}_support"] = side["sister_support"]
        # Primary arm eligibility uses the two-copy QC above, not the inferred
        # topology class. Only secondary arms require a resolved T class.
        if not (
            p2
            and args.hyde
            and status == "usable"
            and r["out_genes"]
            and {p1, p2} <= r["present"]
        ):
            continue
        rec = {
            k: r[k]
            for k in (
                "og_id",
                "unit_id",
                "unit_idx",
                "topo_class",
                "n_unit_species",
                "n_unit_leaves",
                "out_genes",
                "family_genes",
            )
        }
        rec.update(
            c1_genes=sides[0]["genes"],
            c2_genes=sides[1]["genes"],
            out_dist_map=r["distances"][args.outgroup_species],
            alt_dist=r["distances"],
        )
        for i, label in enumerate(parents, 1):
            gs = [g for g in r["unit_genes"] if mapping[g] in groups[label]]
            rec[f"p{i}_genes"] = gs
            rec[f"p{i}_preferred_genes"] = sorted(
                g for side in sides if side["sister"] != "outer" for g in side["sister_genes"] if g in gs
            )
        alt[og] = {sp: sorted(r["distances"][sp]) for sp in outgroups}
        candidates.append(rec)
    return counts, ogcounts, candidates, alt


def write_hyde_outputs(out_path, filtered_path, hyde_rows, leaf_ids):
    """Write ``hyde_out.txt`` and ``hyde_out.filtered.txt`` after validating real species-tree leaf IDs."""
    _, filtered = hp.write_hyde_public_tables(out_path, filtered_path, hyde_rows, leaf_ids)
    return filtered


def mirror_legacy_diagnostics(diag_dir: Path, *, hyde_attempted: bool = False) -> None:
    """Expose legacy diagnostic paths in output root and ``hyde/`` when ``--keep_diagnostics`` is set."""
    for name in _TOPOLOGY_DIAGNOSTIC_FILES:
        src = diag_dir / name
        if src.exists():
            shutil.copy2(src, Path(name))
    if hyde_attempted:
        hyde_dir = Path("hyde")
        hyde_dir.mkdir(exist_ok=True)
        for name in _HYDE_DIAGNOSTIC_FILES:
            src = diag_dir / name
            if src.exists():
                shutil.copy2(src, hyde_dir / name)


def run(args, tree, families):
    ensure_numbered_species_tree(tree)
    valid_ids = valid_species_tree_ids(tree)
    leaf_ids = set(tree.get_leaf_names())
    mapping = read_gene_to_species(args.input_imap, warn_repeats=False)
    node, scope, target, groups, others = design(args, tree, mapping)

    def optional(key):
        f = getattr(args, key)
        return read_two_column_map(f, "--" + key, "gene<TAB>label", "gene", "label") if f else {}

    labels = optional("subgenome_labels")
    blocks = optional("gene_blocks")
    if labels and not any(mapping.get(g) in target for g in labels):
        raise InputError("--subgenome_labels has no target genes")
    if blocks and not set(blocks).intersection(mapping):
        raise InputError("--gene_blocks has no mapped genes")
    if args.hyde and not args.input_Seq_GF_list:
        raise InputError("--hyde requires --input_Seq_GF_list")
    if args.hyde and any(any(ch.isspace() for ch in g) for g in mapping):
        raise InputError(
            "HyDe uses the first FASTA token. Use unique whitespace-free gene IDs in --input_imap and FASTA."
        )
    excluded_lt2_rows = []
    rows, stats, complexity = discover(
        args,
        families,
        mapping,
        scope,
        target,
        groups,
        others,
        labels,
        tree=tree,
        excluded_lt2_records=excluded_lt2_rows,
    )
    voters = list(choose(rows))
    keys = {(r["og_id"], r["unit_id"]) for r in voters}
    for r in rows:
        r["family_vote"] = (r["og_id"], r["unit_id"]) in keys
    params = dict(
        min_n=args.min_classified,
        min_pair=args.min_pair,
        min_single=args.min_single_parent,
        cutoff=args.ext_ratio_cutoff,
    )
    result = vote_summary(voters, groups, **params)
    parents = result["parents"]
    h = resolve_species_clade_id(tree, target)
    validate_species_clade_id(h, valid_ids, "target", allow_na=False)
    validate_species_clade_id(node.name, valid_ids, "mrca_node", allow_na=False)
    validate_species_clade_id(args.outgroup_species, valid_ids, "outgroup", allow_na=True)
    for idx, parent_id in enumerate(parents, 1):
        validate_species_clade_id(parent_id, valid_ids, f"P{idx}", allow_na=False)

    counts, ogcounts, candidates, alt = annotate(rows, args, mapping, target, groups, result, others)
    stats["no_comparator_units"] = sum(r["status"] == "usable" and not r["present"] for r in rows)
    stats["families_without_vote"] = len(families) - len(voters)
    stats["unlabelled_votes"] = sum(r["support_source"] == "unlabeled_tree_default" for r in voters)
    if stats["unlabelled_votes"]:
        log.warning("%s votes from completely unlabeled trees. Node support unknown.", stats["unlabelled_votes"])

    keep_diagnostics = bool(getattr(args, "keep_diagnostics", False))
    diag_dir = Path("diagnostics")

    polyploid_type, polyploid_reasons = determine_polyploid_type(result, params)
    hypothesis_comparison = build_hypothesis_comparison(result, params)
    shared_wgd_advisory = detect_shared_wgd_candidate(
        voters, groups, target, tree, result, min_pair=args.min_pair
    )
    summary = dict(
        algorithm_version=hp.ALGORITHM_VERSION,
        target_id=h,
        target_species=sorted(target),
        mrca_node=node.name,
        scope=sorted(scope),
        lineages={k: sorted(v) for k, v in groups.items()},
        copy_mode=args.copy_mode,
        sister_support=args.sister_support,
        copy_support=args.copy_support,
        outgroup=args.outgroup_species,
        thresholds=params,
        topology_counts=dict(counts),
        og_topology_counts=dict(ogcounts),
        P1=parents[0] if parents else None,
        P2=parents[1] if len(parents) > 1 else None,
        **result,
        polyploid_type=polyploid_type,
        polyploid_reasons=polyploid_reasons,
        shared_wgd_advisory=shared_wgd_advisory,
        sampling_scope=SAMPLING_SCOPE_WITHIN_SAMPLED,
        formal_origin_model=FORMAL_ORIGIN_MODEL_PENDING,
        formal_origin_model_note=FORMAL_ORIGIN_MODEL_NOTE,
        zero_parent_note=ZERO_PARENT_INTERPRETATION_NOTE,
        hypothesis_comparison=hypothesis_comparison,
        evidence_level="exploratory_uncalibrated_sister_topology",
        message=describe(result),
        hyde_requested=args.hyde,
        hyde_attempted=False,
        hyde_completed=False,
        hyde_status="NOT_REQUESTED" if not args.hyde else "SKIPPED_" + result["call"].upper(),
        hyde_evidence=None,
        stage2_hyde=None,
        counts=dict(stats),
        copy_complexity=dict(complexity),
        seed=args.seed,
        split_groups=args.split_groups,
        n_boot=args.n_boot,
        keep_diagnostics=keep_diagnostics,
        diagnostics_dir="diagnostics",
        hyde_out=None,
        hyde_filtered_out=None,
    )
    log.info("%s. %s", summary["message"], result["reason"])

    candidate_diag_rows = [
        dict(
            lineage=l,
            members=",".join(sorted(groups[l])),
            observable_ogs=(n := result["observable"].get(l, 0)),
            supporting_ogs=(a := result["support"].get(l, 0)),
            single_ogs=result["single"].get(l, 0),
            support_per_observable=a / n if n else None,
            selected=l in parents,
        )
        for l in sorted(groups, key=lambda name: (-result["support"].get(name, 0), name))
    ]
    grid = []
    for floor in sorted({max(1, args.min_pair // 2), args.min_pair, args.min_pair * 2}):
        for frac in sorted({args.ext_ratio_cutoff / 2, args.ext_ratio_cutoff, min(1, args.ext_ratio_cutoff * 2)}):
            par = {**params, "min_pair": floor, "cutoff": frac}
            d = vote_summary(voters, groups, **par)
            grid.append(dict(**par, call=d["call"], parents=",".join(d["parents"]), reason=d["reason"]))
    summary["threshold_sensitive"] = any(
        (x["call"], x["parents"]) != (result["call"], ",".join(parents)) for x in grid
    )
    summary["cautions"] = [
        "Exploratory topology only. ILS, shared ancient WGD with differential loss and tandem duplication can mimic these calls.",
        "Candidate call applies within sampled taxa only. No extant parent detected != autopolyploidy; ploidy and historical origin require independent evidence.",
    ]
    if summary["threshold_sensitive"]:
        summary["cautions"].append("THRESHOLD_SENSITIVE | Candidate count or identity changes in diagnostics/threshold_sensitivity.tsv.")
    if stats["unlabelled_votes"]:
        summary["cautions"].append(f"UNKNOWN_SUPPORT | {stats['unlabelled_votes']} votes have no measured node supports.")
    if shared_wgd_advisory is not None:
        summary["cautions"].append(shared_wgd_advisory["message"])
        log.warning("%s", shared_wgd_advisory["message"])
    summary["hyde_evidence"] = build_hyde_evidence(summary)

    hybrid_result_row = [{**summary, "target": h, "parents": ",".join(parents)}]

    # Build and validate all public tables + species-ID diagnostic tables in memory before writing any file.
    public_bundle = build_and_validate_public_tables(
        rows=rows,
        voters=voters,
        counts=counts,
        ogcounts=ogcounts,
        groups=groups,
        result=result,
        summary=summary,
        params=params,
        target_id=h,
        valid_ids=valid_ids,
        per_unit_extra_rows=excluded_lt2_rows,
        extra_validations=(
            (candidate_diag_rows, [("lineage", False)], "parent_candidates.tsv"),
            (result["pairs"], [("parent1", False), ("parent2", False)], "parent_pairs.tsv"),
            (hybrid_result_row, [("target", False)], "hybrid_results.tsv"),
        ),
    )

    if args.hyde and len(parents) == 2:
        hp.validate_hyde_species_ids(
            [{"Outgroup": args.outgroup_species, "P1": parents[0], "Hybrid": h, "P2": parents[1]}],
            leaf_ids,
            "hyde_out.txt",
        )

    diag_dir.mkdir(exist_ok=True)
    table(diag_dir / "family_qc.tsv", "metric count", [dict(metric=k, count=v) for k, v in sorted(stats.items())])
    table(
        diag_dir / "parent_candidates.tsv",
        "lineage members observable_ogs supporting_ogs single_ogs support_per_observable selected",
        candidate_diag_rows,
    )
    table(diag_dir / "parent_pairs.tsv", "parent1 parent2 families", result["pairs"])
    table(
        diag_dir / "copy_classification.tsv",
        "class_name units",
        [dict(class_name=k, units=v) for k, v in sorted(complexity.items())],
    )
    table(diag_dir / "threshold_sensitivity.tsv", "min_n min_pair min_single cutoff call parents reason", grid)

    if args.hyde and len(parents) == 2:
        summary["cautions"].append("HyDe reuses parental and outgroup sites. Swapped directions test other hybrids.")
        summary["hyde_attempted"] = True
        seqs = {
            k: v
            for _, k, v in read_two_columns(
                args.input_Seq_GF_list, "--input_Seq_GF_list", "family<TAB>alignment", path_column=True
            )
        }
        selected, selection = hp._select_representative_units(candidates)
        table(
            diag_dir / "unit_selection.tsv",
            "og_id unit_id unit_idx topo_class n_unit_species n_unit_leaves rank_within_og selected_for_stage2 selection_rule exclusion_reason",
            selection,
        )
        table(
            diag_dir / "hyde_candidate_families.tsv",
            "og_id unit_id topo_class selected_for_stage2 c1_genes c2_genes p1_genes p2_genes out_genes",
            [
                {**r, **{k: ",".join(r[k]) for k in ("c1_genes", "c2_genes", "p1_genes", "p2_genes", "out_genes")}}
                for r in candidates
            ],
        )
        try:
            stage = hp._run_stage2_hyde(
                selected,
                seqs,
                args.outgroup_species,
                parents[0],
                h,
                parents[1],
                diag_dir,
                alignment_dir=Path("alignments"),
                split_groups=args.split_groups,
                seed=args.seed,
                n_boot=args.n_boot,
                gene_blocks=blocks,
                compare_outgroups=others,
                outgroup_genes_by_og=alt,
            )
        except InputError as exc:
            raise RunError(str(exc)) from exc
        filtered_hyde = write_hyde_outputs(
            Path("hyde_out.txt"),
            Path("hyde_out.filtered.txt"),
            stage["hyde_rows"],
            leaf_ids,
        )
        summary.update(
            stage2_hyde=stage["arms"],
            hyde_status=interpret(stage, args.split_groups),
            n_valid_tests=stage["n_valid_tests"],
            n_invalid_tests=stage["n_invalid_tests"],
            hyde_completed=stage["arms"]["eligible_2copy"]["status"] == "valid",
            hyde_filtered_hits=len(filtered_hyde),
            hyde_out="hyde_out.txt",
            hyde_filtered_out="hyde_out.filtered.txt",
            outgroup_sensitivity=stage["outgroup_sensitivity"],
        )

    summary["final_interpretation"] = summary["hyde_status"]
    if summary["stage2_hyde"]:
        arm = summary["stage2_hyde"]["eligible_2copy"]
        summary["target_h_status"] = (
            "TARGET_H_VALID_SIGNIFICANT"
            if summary["hyde_status"]
            in {
                "EXPLORATORY_POOLED_TARGET_H_SIGNAL",
                "EXPLORATORY_REPLICATED_TARGET_H_SIGNAL",
                "POOLED_SIGNAL_NOT_REPLICATED",
                "POOLED_SIGNAL_REPLICATION_UNTESTABLE",
            }
            else summary["hyde_status"]
        )
        summary["site_pattern_distortion_warning"] = arm["site_pattern_distortion_warning"]

    summary["hyde_evidence"] = build_hyde_evidence(summary)
    if summary["hyde_attempted"]:
        _, _, public_bundle.polyploid_type_lines = build_polyploid_type_lines(
            summary, result, params, h, valid_ids
        )

    write_public_tables(Path("."), public_bundle)

    if keep_diagnostics:
        mirror_legacy_diagnostics(diag_dir, hyde_attempted=summary["hyde_attempted"])

    summary = hp._sanitize_json(summary)
    Path("hybrid_decision.json").write_text(
        json.dumps(summary, ensure_ascii=False, allow_nan=False, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    hybrid_result_row = [{**summary, "target": h, "parents": ",".join(parents)}]
    validate_table_species_columns(hybrid_result_row, valid_ids, [("target", False)], "hybrid_results.tsv")
    table(
        "hybrid_results.tsv",
        "target call parent_count parents threshold_sensitive usable_families direct_sister_families ambiguous_families external_families external_fraction reason hyde_requested hyde_attempted hyde_completed hyde_status evidence_level message hyde_out hyde_filtered_out diagnostics_dir",
        hybrid_result_row,
    )
    hyde_primary = summary["hyde_evidence"]["primary_direction"]
    text = [
        f"{h} | {summary['message']}",
        f"Polyploid_type | {summary['polyploid_type']} | {'; '.join(summary['polyploid_reasons'])}",
        f"Sampling_scope | {summary['sampling_scope']} | Formal_origin_model | {summary['formal_origin_model']}",
        *summary["cautions"],
        f"MRCA {node.name} | {', '.join(sorted(scope))}",
        f"Voting families {result['usable_families']} | direct copies {result['direct_sister_families']} | external {result['external_families']} | {result['reason']}",
        f"HyDe {summary['hyde_status']} | primary_direction={hyde_primary['state']}",
        "Sensitivity diagnostics | see diagnostics/ (threshold_sensitivity.tsv, direction swap, batch summary, outgroup sensitivity)",
    ]
    for name, arm in (summary["stage2_hyde"] or {}).items():
        text.append(f"{name} | {arm['n_families']} families | target {arm['status']}")
        if arm["site_pattern_distortion_warning"]:
            text.append(
                "  SITE_PATTERN_DISTORTION_WARNING | Y > max(X, Zp). Check outgroup, paralogy and rate heterogeneity."
            )
        if args.split_groups > 1:
            for test in arm["batch_summary"]:
                if test["Hybrid"] == h:
                    text.append(
                        f"  Target replication | {test['nominal_groups']}/{test['groups']} nominal groups | adjusted P={hp._fmt_opt_float(test['p_adjusted'])}"
                    )
        for row in arm["pooled"]:
            msg = f"  {row['P1']} x {row['P2']} -> {row['Hybrid']} | {row['status']}"
            if row["valid"]:
                msg += f" | Z={row['Zscore']:.5g} P_tail={row['P_tail']:.5g} log_p_tail={row['log_p_tail']:.6g} gamma={row['Gamma']:.5g}"
            text.append(msg)
    Path("hybrid_summary.txt").write_text("\n".join(text) + "\n", encoding="utf-8")
    log.info("HyDe %s", summary["hyde_status"])
    from phylotracer.hybrid_prescreen_viz import plot_prescreen_summary

    plot_prescreen_summary(Path("."), summary)
    return summary
