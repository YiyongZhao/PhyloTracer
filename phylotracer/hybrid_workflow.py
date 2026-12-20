"""Opt-in focal Hybrid_Tracer workflow. Tests are conditional on the sampled relatives."""

from __future__ import annotations

import csv
import hashlib
import logging
import math
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from itertools import product
from pathlib import Path

import numpy as np
from Bio import SeqIO

from phylotracer import cross_run, gd_diagnostics
from phylotracer import Hybrid_Event as event
from phylotracer import Hybrid_Tracer as tracer
from phylotracer import read_phylo_tree
from phylotracer.input_checks import InputError, read_two_column_map, record_skipped_tree

log = logging.getLogger(__name__)


def focal_design(tree, target, requested, mapping, vouchers):
    node = tree & target
    leaves = set(node.get_leaf_names())
    if mapping:
        labels = read_two_column_map(mapping, "--lineage_map", "species<TAB>lineage", "species", "lineage")
    elif len(leaves) == 3:
        labels = {s: s for s in sorted(leaves)}
    else:
        raise InputError("Select three species or supply --lineage_map for three focal clades")
    if set(labels) != leaves or len(set(labels.values())) != 3:
        raise InputError("--lineage_map must assign every focal species to exactly one of three lineages")
    groups = []
    for name in sorted(set(labels.values())):
        members = sorted(s for s in labels if labels[s] == name)
        if len(members) > 1 and set(tree.get_common_ancestor(*members).get_leaf_names()) != set(members):
            raise InputError(f"--lineage_map: {name} is not monophyletic")
        groups.append(members)
    if leaves - vouchers.keys():
        raise InputError("Some focal species are missing from --input_imap")
    outside = (set(tree.get_leaf_names()) - leaves) & vouchers.keys()
    if requested:
        if requested not in outside:
            raise InputError("--outgroup_species must be mapped and outside the target clade")
        out = requested
    elif outside:
        out = min(outside, key=lambda s: (node.get_distance(tree & s, topology_only=True), s))
    else:
        raise InputError("No mapped outgroup outside the focal clade")
    trios = sorted(tuple(sorted(t)) for t in product(*groups))
    return trios, labels, out


def directions(trio):
    for h in trio:
        p1, p2 = (s for s in trio if s != h)
        yield p1, h, p2


def read_alignment(path, family, genes):
    seqs = {}
    try:
        with open(path) as handle:
            for record in SeqIO.parse(handle, "fasta"):
                seq = str(record.seq).upper()
                if record.id in seqs or not seq or set(seq) - set("ACGTRYSWKMBDHVN?-"):
                    raise InputError(f"{family}: duplicate ID or invalid DNA sequence {record.id}")
                seqs[record.id] = seq
    except (OSError, ValueError) as exc:
        raise InputError(f"{family}: cannot read DNA alignment {path}: {exc}") from exc
    if not seqs or len(set(map(len, seqs.values()))) != 1:
        raise InputError(f"{family}: expected a nonempty equal-length FASTA alignment")
    missing = set(genes) - seqs.keys()
    if missing:
        raise InputError(f"{family}: tree genes missing from alignment: {sorted(missing)[:5]}")
    return seqs


def complete_sites(seqs):
    bases = np.frombuffer("".join(seqs).encode("ascii"), dtype="S1").reshape(4, -1)
    keep = np.isin(bases, np.array(list("ACGT"), dtype="S1")).all(axis=0)
    return tuple(row.tobytes().decode("ascii") for row in bases[:, keep])


@dataclass
class Design:
    tree: object
    target: str
    trios: list
    out: str
    rename: dict
    vouchers: dict
    gene2sp: dict
    settings: dict
    labels: dict


def extract_family(job, design):
    family, path, aln = job
    tree = read_phylo_tree(path)
    counts = Counter()
    genes = tree.get_leaf_names()
    seqs = read_alignment(aln, family, genes)
    if len(tree.children) != 2:
        return genes, [], [], {}, counts, {}, [], "unrooted_gene_tree"
    if any(len(n.children) > 2 for n in tree.traverse()):
        return genes, [], [], {}, counts, {}, [], "polytomy_in_gene_tree"
    if any(len(n.children) == 1 for n in tree.traverse()):
        return genes, [], [], {}, counts, {}, [], "unary_node_in_gene_tree"
    # The copy-number selection must not see the GD calls or the HyDe tests.
    quintets = {}
    for trio in design.trios:
        for p1, h, p2 in directions(trio):
            quintets[p1, h, p2] = event.family_quintets(
                tree, design.gene2sp, h, p1, p2, design.out, max_copies=4)
    audit, fragments, identities, splits = [], [], {}, []
    for i, trio, ids, reason in tracer.focal_quartets(
            tree, design.tree, design.target, design.trios, design.out,
            design.rename, design.vouchers, design.settings, seqs, counts, family, identities,
            splits, design.labels):
        length = 0
        if reason == "used":
            rows = complete_sites([seqs[g] for g in ids])
            length = len(rows[0])
            if length:
                fragments.append((trio, rows))
            else:
                reason = "no_complete_sites"
        audit.append((family, i, *list(ids or ("",)*4), length, reason))
    return genes, fragments, audit, quintets, counts, identities, splits, None


def _init_worker(design):
    global _worker_design
    _worker_design = design


def _extract(job):
    return extract_family(job, _worker_design)


def extract_all(jobs, design, threads):
    if threads == 1:
        for job in jobs:
            yield extract_family(job, design)
    else:
        with ProcessPoolExecutor(min(threads, len(jobs)), initializer=_init_worker,
                                 initargs=(design,)) as pool:
            # Bound the number of queued results, keeping the global family order.
            step = 4 * threads
            for start in range(0, len(jobs), step):
                yield from pool.map(_extract, jobs[start:start+step])


def family_units(genes_by_family, blocks):
    """Join families connected by linkage blocks, rejecting duplicate evidence."""
    parent = {f: f for f in genes_by_family}

    def root(x):
        while x != parent[x]:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    owners = {}
    seen = {}
    matched = False
    for fam, genes in genes_by_family.items():
        for gene in genes:
            previous = seen.setdefault(gene, fam)
            if previous != fam:
                raise InputError(f"Gene {gene} is repeated across families {previous} and {fam}")
            if gene in blocks:
                matched = True
                key = blocks[gene]
            else:
                continue
            a, b = root(fam), root(owners.setdefault(key, fam))
            parent[max(a, b)] = min(a, b)
    if blocks and not matched:
        raise InputError("--gene_blocks has no gene IDs from the retained trees")
    return {f: root(f) for f in genes_by_family}


def partition(weights, units, k, seed):
    sizes = defaultdict(int)
    for f, w in weights.items():
        if w:
            sizes[units[f]] += w

    def order(u):
        return -sizes[u], hashlib.sha256(f"{seed}:{u}".encode()).digest()

    loads = [0] * k
    group = {}
    for u in sorted(sizes, key=order):
        i = min(range(k), key=loads.__getitem__)
        loads[i] += sizes[u]
        group[u] = i + 1
    return {f: group.get(u) for f, u in units.items()}


def valid(t):
    return (t is not None and math.isfinite(t["Zscore"]) and 0 <= t["Pvalue"] <= 1
            and tracer.hyde_result_shape_ok(t))


def tail_probability(t):
    """Recover a rounded zero only for a valid, positive HyDe Z score."""
    if not valid(t):
        return None
    if t["Pvalue"] == 0 and t["Zscore"] > 0:
        return .5 * math.erfc(t["Zscore"] / math.sqrt(2))
    return t["Pvalue"]


def combine(tests):
    """Bonferroni partial conjunction for a pre-specified strict majority."""
    k = len(tests)
    r = k // 2 + 1
    good = [t for t in tests if valid(t)]
    ps = sorted(tail_probability(t) if valid(t) and t["Zscore"] > 0 else 1.0 for t in tests)
    gamma = [t["Gamma"] for t in good]
    quartiles = np.percentile(gamma, [25, 50, 75]) if gamma else None
    return dict(groups=k, valid_groups=len(good), nominal_groups=sum(p < .05 for p in ps),
                gamma_median=quartiles[1] if gamma else None,
                gamma_iqr=quartiles[2]-quartiles[0] if len(gamma) > 1 else None,
                p_rep=min(1., (k-r+1)*ps[r-1]) if len(good) >= r else None)


def holm(rows):
    """Keep all planned directions in the multiplicity correction."""
    bound = 0.
    ordered = sorted(rows, key=lambda x: x["p_rep"] if x["p_rep"] is not None else 1.)
    for i, row in enumerate(ordered):
        p = row["p_rep"]
        if p is None:
            row["p_adjusted"] = None
        else:
            bound = max(bound, min(1., (len(rows)-i)*p))
            row["p_adjusted"] = bound


def table(path, fields, rows):
    path = Path(path)
    path.parent.mkdir(exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(fields.split() if isinstance(fields, str) else fields)
        writer.writerows(rows)


def hyde_groups(trios, fragments, assignment, k, threads):
    buckets = defaultdict(list)
    for f in sorted(fragments):
        for trio, rows in fragments[f]:
            buckets[trio, assignment[f]].append(rows)
    # Limit simultaneous concatenations. All batches share one assignment
    # and a single final Holm correction across the planned directions.
    results, sizes = {}, {}
    keys = list(buckets)
    width = max(1, threads)
    pool = ProcessPoolExecutor(min(width, len(keys))) if width > 1 and len(keys) > 1 else None
    try:
        for i in range(0, len(keys), width):
            batch = keys[i:i+width]
            joined = [tuple("".join(col) for col in zip(*buckets.pop(key))) for key in batch]
            sizes.update((key, len(rows[0])) for key, rows in zip(batch, joined))
            mapper = pool.map if pool else map
            results.update(zip(batch, mapper(tracer.test_focal_group, joined)))
    finally:
        if pool:
            pool.shutdown()
    raw, rows, tests = [], [], {}
    for trio in trios:
        for i, direction in enumerate(directions(trio)):
            series = []
            for j in range(1, k+1):
                key = trio, j
                t = results[key][i] if key in results else None
                series.append(t)
                raw.append((*direction, j, sizes.get(key, 0),
                            "valid" if valid(t) else "invalid" if t else "no_sites",
                            *((t["Zscore"], t["Pvalue"], t["Gamma"]) if t else (None,)*3), tail_probability(t)))
            tests[direction] = series
            rows.append(dict(zip(("P1", "Hybrid", "P2"), direction), **combine(series)))
    holm(rows)
    table("hyde/hyde_group_results.tsv", "P1 Hybrid P2 group sites status Zscore Pvalue Gamma P_tail", raw)
    table("hyde/hyde_combined.tsv", rows[0].keys(), (r.values() for r in rows))
    return rows, tests


def member_sensitivity(rows, labels):
    """Recompute Holm for retained trios with the original family partition fixed."""
    sizes = Counter(labels.values())
    for omitted in sorted(s for s in labels if sizes[labels[s]] > 1):
        retained = [r.copy() for r in rows if omitted not in (r["P1"], r["Hybrid"], r["P2"])]
        holm(retained)
        for label in sorted(sizes):
            selected = [r for r in retained if labels[r["Hybrid"]] == label and r["p_adjusted"] is not None]
            hits = [r for r in selected if r["p_adjusted"] <= .05]
            yield (omitted, labels[omitted], label, sizes[label] - int(labels[omitted] == label),
                   _names_of_hybrids(selected), _names_of_hybrids(hits), len(hits))


def _names_of_hybrids(rows):
    import json
    return json.dumps(sorted({r["Hybrid"] for r in rows}), ensure_ascii=False, separators=(",", ":"))


def interpret(row):
    p = row["p_adjusted"]
    allo = row["origin"] == "allopolyploid_P1xP2"
    if p is None:
        return "origin_only_hyde_untestable" if allo else "hyde_untestable"
    if p > .05:
        return "origin_only" if allo else "no_repeated_signal"
    return {"allopolyploid_P1xP2": "concordant_candidate",
            "one_parent_unsampled": "signal_unresolved_parent",
            "no_hybrid_specific_event": "signal_shared_duplication_model",
            "autopolyploid": "signal_origin_conflict"}.get(row["origin"], "signal_only")


def run_integrated(args, tree, renamed_tree, target, requested, trees, alignments, rename, vouchers):
    trios, labels, out = focal_design(tree, target, requested, args.lineage_map, vouchers)
    threads = args.threads or 1
    seed = args.seed if args.seed is not None else 1
    n_boot = args.n_boot or 500
    k = args.split_groups
    log.info("Integrated analysis of %s with %d trios, outgroup %s and %d groups. "
             "Up to %d group tests and %d model fits across %d families.",
             target, len(trios), out, k, 3*k*len(trios), 3*len(event.hypothesis_list(False))*len(trios), len(trees))
    inverse = {v: s for s, v in vouchers.items()}
    gene2sp = {g: inverse[v.split("_")[0]] for g, v in rename.items()}
    settings = dict(gd_support=args.gd_support, clade_support=args.subclade_support,
                    dup_species_num=args.dup_species_num, dup_species_percent=args.dup_species_proportion,
                    max_topology_distance=args.deepvar)
    design = Design(renamed_tree, target, trios, out, rename, vouchers, gene2sp, settings, labels)
    blocks = event._read_blocks(args.gene_blocks) if args.gene_blocks else {}
    jobs = [(f, trees[f], alignments[f]) for f in sorted(trees)]
    genes, parts, audit, available = {}, {}, [], defaultdict(dict)
    status = []
    event_ids = {}
    counts = Counter()
    Path("details").mkdir(exist_ok=True)
    with open("details/gd_diagnostics.tsv", "w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(gd_diagnostics.FIELDS.split())
        for (f, path, _), result in zip(jobs, extract_all(jobs, design, threads)):
            leaves, fragments, records, quintets, tally, identities, splits, skipped = result
            event_ids[f] = identities
            counts.update(tally)
            if skipped:
                record_skipped_tree(f, path, "Hybrid_Tracer", skipped, category=skipped)
                continue
            genes[f] = leaves
            parts[f] = fragments
            audit.extend(records)
            writer.writerows(gd_diagnostics.diagnostic_rows(splits, records))
            for direction, (q, reason) in quintets.items():
                status.append((*direction, f, len(q), reason or "used"))
                if q:
                    available[direction][f] = q
    units = family_units(genes, blocks)
    tracer.write_filter_counts(counts, target)
    weights = {f: sum(len(r[0]) for _, r in fragments) for f, fragments in parts.items()}
    assignment = partition(weights, units, k, seed)
    with open("duplication_ids.jsonl", "w", encoding="utf-8") as stream:
        for family, ids in event_ids.items():
            for i, identity in ids.items():
                cross_run.write_event(stream, family, i, target, identity, group=assignment.get(family))
    table("details/family_groups.tsv", "family unit group quartet_sites",
          ((f, units[f], assignment[f], weights[f]) for f in genes))
    table("details/gd_assignments.tsv", "family gd gene1 gene2 gene3 outgroup_gene sites status", audit)
    table("event/family_support.tsv", "P1 Hybrid P2 family quintets status", status)
    rows, tests = hyde_groups(trios, parts, assignment, k, threads)
    table("details/member_sensitivity.tsv",
          "omitted omitted_lineage H_lineage remaining_members testable_members signal_members signal_trios",
          member_sensitivity(rows, labels))
    models, diagnostics = [], []
    for row in rows:
        direction = row["P1"], row["Hybrid"], row["P2"]
        result = event.focal_origin(available[direction], units, n_boot=n_boot, seed=seed, threads=threads)
        for name, support in result["support"].items():
            diagnostics.append((*direction, name, *result["diagnostics"][name], result["tied_resamples"]))
            models.append((*direction, name, event.CLASSES[event.base_of(name)], support,
                           name in result["confidence_set"], result["cll"][name]))
        row.update(outgroup=out, H_lineage=labels[direction[1]], P1_lineage=labels[direction[0]],
                   P2_lineage=labels[direction[2]], origin=result["call"],
                   event_families=result["n_families"], event_units=result["n_units"])
        row["interpretation"] = interpret(row)
    table("event/fit_diagnostics.tsv", "P1 Hybrid P2 model converged failed total_iterations tied_resamples", diagnostics)
    table("event/origin_models.tsv", "P1 Hybrid P2 model class support in_support_set composite_log_likelihood", models)
    table("hybrid_results.tsv", rows[0].keys(), (row.values() for row in rows))
    report(rows, target, out, seed, k, n_boot, settings)
    if args.visualize and any(valid(t) for series in tests.values() for t in series):
        from phylotracer.Hybrid_Visualizer import plot_integrated
        plot_integrated(rows, tests, tree & target)
    elif args.visualize:
        log.warning("No valid HyDe tests. Skipping visualization.")


def report(rows, target, out, seed, k, n_boot, settings):
    summary = []
    for label in sorted({r["H_lineage"] for r in rows}):
        subset = [r for r in rows if r["H_lineage"] == label]
        sampled = {r["Hybrid"] for r in subset}
        seen = {r["Hybrid"] for r in subset if r["p_adjusted"] is not None}
        hits = [r for r in subset if r["p_adjusted"] is not None and r["p_adjusted"] <= .05]
        summary.append((label, len(sampled), len(seen), len({r["Hybrid"] for r in hits}), len(subset),
                        len(hits), sum(r["interpretation"] == "concordant_candidate" for r in subset)))
    table("details/lineage_coverage.tsv",
          "lineage species testable_species signal_species trios signal_trios concordant_trios", summary)
    signals = [r for r in rows if r["p_adjusted"] is not None and r["p_adjusted"] <= .05]
    candidates = sorted({r["H_lineage"] for r in signals})
    with open("hybrid_summary.txt", "w", encoding="utf-8") as fh:
        print("Hybrid_Tracer | exploratory focal analysis", file=fh)
        print(f"Node {target} | fixed outgroup {out} | groups {k} | seed {seed} | bootstrap {n_boot}", file=fh)
        print("GD settings", settings, file=fh)
        print("Testable directions", sum(r["p_adjusted"] is not None for r in rows), "of", len(rows), file=fh)
        if len(candidates) > 1:
            print("Ambiguous signals across focal lineages", ", ".join(candidates), file=fh)
        elif candidates:
            print("Signal within sampled lineage", candidates[0], file=fh)
        else:
            print("No supported HyDe direction. Check testability and origin-only results.", file=fh)
        print("H | candidate relatives | median gamma | Holm P | origin model | interpretation", file=fh)
        for row in rows:
            print("{Hybrid} | {P1} x {P2} | {gamma_median} | {p_adjusted} | {origin} | {interpretation}"
                  .format(**row), file=fh)
        print("Missing estimates mean insufficient data. Species combinations share families.", file=fh)
        print("Signals do not establish historical parents, ancestral events or ploidy. "
              "Shared duplication and differential loss can mimic hybridization.", file=fh)
