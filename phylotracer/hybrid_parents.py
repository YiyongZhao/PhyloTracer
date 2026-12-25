"""Target-first sister discovery. One deterministic vote per family; no GD prerequisite."""

from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from itertools import islice
from pathlib import Path
import csv
import json
import logging
import math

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

log = logging.getLogger(__name__)


def table(path, fields, rows):
    with Path(path).open("x", encoding="utf-8", newline="") as out:
        w = csv.DictWriter(out, fieldnames=fields.split(), delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for row in rows:
            w.writerow({k: "NA" if v is None else v for k, v in row.items()})


def parse_list(value, option):
    if not value:
        return []
    items = [x.strip() for x in value.split(",")]
    if not all(items) or len(set(items)) != len(items):
        raise InputError(f"{option} requires distinct nonempty species names")
    return items


def design(args, tree, mapping):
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
    if len(target) > 1 and args.copy_mode != "two_clades":
        raise InputError("A multi-species --target_species requires --copy_mode two_clades")
    out = args.outgroup_species
    others = parse_list(args.compare_outgroups, "--compare_outgroups")
    if out and (out not in leaves - scope or out in others):
        raise InputError("--outgroup_species must be outside the MRCA and distinct from comparison outgroups")
    if set(others) - (leaves - scope):
        raise InputError("--compare_outgroups must be outside the MRCA")
    if args.hyde and "+".join(sorted(target)) in {out, *others}:
        raise InputError("The composite target label collides with an outgroup. Rename the species labels.")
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
    groups = defaultdict(set)
    for sp in sorted(scope - target):
        name = labels.get(sp, sp)
        if (
            name in target
            or name == "+".join(sorted(target))
            or name in {out, "H", "none", "outer", "mixed", "NA"}
            or name in others
            or any(c in name for c in ",|\t\n ")
        ):
            raise InputError(f"Ambiguous or reserved lineage name {name!r}. Use unique labels in --lineage_map.")
        groups[name].add(sp)
    for members in groups.values():
        hp._check_monophyletic(node, members, "--lineage_map")
    return node, scope, target, dict(groups), others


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


def discover(args, families, mapping, scope, target, groups, extra, labels):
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
                observed_topology_newick=hp._canonical_observed_newick(u) + ";",
                status=reason or "usable",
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
                elif target & sps:
                    label = "outer"
                else:
                    tags = {by_sp[x] for x in sps}
                    label = next(iter(tags)) if len(tags) == 1 else "mixed"
                sides.append(
                    dict(
                        genes=sorted(c.get_leaf_names()),
                        copy_support=cv,
                        sister=label,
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
        if r["status"] == "usable" and r["present"]:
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


def describe(result):
    parents = result["parents"]
    call = result["call"]
    if call == "two":
        return f"有两个现存杂交亲本为{parents[0]}和{parents[1]}的异源多倍化事件（拓扑候选）"
    if call == "one":
        return f"有一个现存杂交亲本为{parents[0]}的多倍化事件（拓扑候选）"
    if call == "zero":
        return "没有现存杂交亲本的多倍化事件（在当前取样中未检出可信亲本）"
    if call == "insufficient":
        return "证据不足，不能判断现存亲本数量"
    return "亲本证据存在冲突或支持不足，需复核"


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
            r[f"sister{i}"] = side["sister"]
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


def run(args, tree, families):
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
    rows, stats, complexity = discover(args, families, mapping, scope, target, groups, others, labels)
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
    h = "+".join(sorted(target))
    counts, ogcounts, candidates, alt = annotate(rows, args, mapping, target, groups, result, others)
    stats["no_comparator_units"] = sum(r["status"] == "usable" and not r["present"] for r in rows)
    stats["families_without_vote"] = len(families) - len(voters)
    stats["unlabelled_votes"] = sum(r["support_source"] == "unlabeled_tree_default" for r in voters)
    if stats["unlabelled_votes"]:
        log.warning("%s votes from completely unlabeled trees. Node support unknown.", stats["unlabelled_votes"])
    table("family_qc.tsv", "metric count", [dict(metric=k, count=v) for k, v in sorted(stats.items())])
    summary = dict(
        algorithm_version=hp.ALGORITHM_VERSION,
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
        evidence_level="exploratory_uncalibrated_sister_topology",
        message=describe(result),
        hyde_requested=args.hyde,
        hyde_attempted=False,
        hyde_completed=False,
        hyde_status="NOT_REQUESTED" if not args.hyde else "SKIPPED_" + result["call"].upper(),
        stage2_hyde=None,
        counts=dict(stats),
        copy_complexity=dict(complexity),
        seed=args.seed,
        split_groups=args.split_groups,
        n_boot=args.n_boot,
    )
    log.info("%s. %s", summary["message"], result["reason"])
    table(
        "parent_candidates.tsv",
        "lineage members observable_ogs supporting_ogs single_ogs support_per_observable selected",
        [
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
        ],
    )
    table("parent_pairs.tsv", "parent1 parent2 families", result["pairs"])
    table(
        "per_unit_topologies.tsv",
        "og_id unit_id unit_idx family_vote status relation topo_class topology_note observed_topology_newick copy1_genes copy2_genes copy1_support copy2_support sister1 sister2 sister1_genes sister2_genes lca_support sister1_support sister2_support nested_mid_support parent_clade_support raw_target_gene_count target_clade_count copy_complexity unit_species support_source n_outgroup_genes tandem_status subgenome_status",
        rows,
    )
    templates = hp.topology_descriptions(h, summary["P1"] or "P1", summary["P2"])
    table(
        "topo_summary.tsv",
        "topology count representative_ogs template biological_interpretation alternative_explanations evidence_level",
        [
            dict(topology=t, count=counts[t], representative_ogs=ogcounts[t], **templates.get(t, {}))
            for t in dict.fromkeys([*hp._TOPO_ORDER, *sorted(counts)])
        ],
    )
    matrix = Counter(tuple(sorted((r["sister1"], r["sister2"]))) for r in voters)
    table(
        "sister_pair_matrix.tsv",
        "sister_a sister_b count",
        [dict(sister_a=a, sister_b=b, count=n) for (a, b), n in sorted(matrix.items(), key=lambda x: (-x[1], x[0]))],
    )
    table(
        "copy_classification.tsv",
        "class_name units",
        [dict(class_name=k, units=v) for k, v in sorted(complexity.items())],
    )
    grid = []
    for floor in sorted({max(1, args.min_pair // 2), args.min_pair, args.min_pair * 2}):
        for frac in sorted({args.ext_ratio_cutoff / 2, args.ext_ratio_cutoff, min(1, args.ext_ratio_cutoff * 2)}):
            par = {**params, "min_pair": floor, "cutoff": frac}
            d = vote_summary(voters, groups, **par)
            grid.append(dict(**par, call=d["call"], parents=",".join(d["parents"]), reason=d["reason"]))
    table("threshold_sensitivity.tsv", "min_n min_pair min_single cutoff call parents reason", grid)
    summary["threshold_sensitive"] = any(
        (x["call"], x["parents"]) != (result["call"], ",".join(parents)) for x in grid
    )
    summary["cautions"] = [
        "Exploratory topology only. ILS, shared ancient WGD with differential loss and tandem duplication can mimic these calls.",
        "Parent counts apply only to sampled relatives. Ploidy and historical origin require independent evidence.",
    ]
    if summary["threshold_sensitive"]:
        summary["cautions"].append("THRESHOLD_SENSITIVE | Candidate count or identity changes in threshold_sensitivity.tsv.")
    if stats["unlabelled_votes"]:
        summary["cautions"].append(f"UNKNOWN_SUPPORT | {stats['unlabelled_votes']} votes have no measured node supports.")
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
        folder = Path("hyde")
        folder.mkdir()
        table(
            folder / "unit_selection.tsv",
            "og_id unit_id unit_idx topo_class n_unit_species n_unit_leaves rank_within_og selected_for_stage2 selection_rule exclusion_reason",
            selection,
        )
        table(
            folder / "hyde_candidate_families.tsv",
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
                folder,
                split_groups=args.split_groups,
                seed=args.seed,
                n_boot=args.n_boot,
                gene_blocks=blocks,
                compare_outgroups=others,
                outgroup_genes_by_og=alt,
            )
        except InputError as exc:
            raise RunError(str(exc)) from exc
        summary.update(
            stage2_hyde=stage["arms"],
            hyde_status=interpret(stage, args.split_groups),
            n_valid_tests=stage["n_valid_tests"],
            n_invalid_tests=stage["n_invalid_tests"],
            hyde_completed=stage["arms"]["eligible_2copy"]["status"] == "valid",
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

    summary = hp._sanitize_json(summary)
    Path("hybrid_decision.json").write_text(
        json.dumps(summary, ensure_ascii=False, allow_nan=False, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    table(
        "hybrid_results.tsv",
        "target call parent_count parents threshold_sensitive usable_families direct_sister_families ambiguous_families external_families external_fraction reason hyde_requested hyde_attempted hyde_completed hyde_status evidence_level message",
        [{**summary, "target": h, "parents": ",".join(parents)}],
    )
    text = [
        f"{h} | {summary['message']}",
        *summary["cautions"],
        f"MRCA {node.name} | {', '.join(sorted(scope))}",
        f"Voting families {result['usable_families']} | direct copies {result['direct_sister_families']} | external {result['external_families']} | {result['reason']}",
        "HyDe " + summary["hyde_status"],
    ]
    for name, arm in (summary["stage2_hyde"] or {}).items():
        text.append(f"{name} | {arm['n_families']} families | target {arm['status']}")
        if arm["site_pattern_distortion_warning"]:
            text.append(
                "  SITE_PATTERN_DISTORTION_WARNING | Y > max(X, Zp). Check outgroup, paralogy and rate heterogeneity."
            )
        if args.split_groups > 1:
            for test in arm['batch_summary']:
                if test['Hybrid'] == h:
                    text.append(f"  Target replication | {test['nominal_groups']}/{test['groups']} nominal groups | adjusted P={hp._fmt_opt_float(test['p_adjusted'])}")
        for row in arm["pooled"]:
            msg = f"  {row['P1']} x {row['P2']} -> {row['Hybrid']} | {row['status']}"
            if row["valid"]:
                msg += f" | Z={row['Zscore']:.5g} P_tail={row['P_tail']:.5g} log_p_tail={row['log_p_tail']:.6g} gamma={row['Gamma']:.5g}"
            text.append(msg)
    Path("hybrid_summary.txt").write_text("\n".join(text) + "\n", encoding="utf-8")
    log.info("HyDe %s", summary["hyde_status"])
    if args.visualize:
        from phylotracer.hybrid_prescreen_viz import plot_prescreen_summary

        plot_prescreen_summary(Path("."), summary)
    return summary
