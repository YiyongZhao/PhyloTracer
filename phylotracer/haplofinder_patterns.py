"""Separate projection-chain membership from topology and directed votes."""

from collections import defaultdict
from pathlib import Path

from Bio import SeqIO
from phylotracer import HaploFinder as hf
from phylotracer.haplofinder_local import WINDOW, filter_scan
from phylotracer.haplofinder_panel import Positions, analyze, NA
from phylotracer.input_checks import InputError


def legacy_spans(families, idx, raw, links, min_pairs, minimum):
    """M5 projection, copy and flank rules on the panel's raw S/D pairs."""
    gb = idx.genomes[idx.target].genes
    refs = set(raw)
    for ref in sorted(refs):
        ga = idx.genomes[ref].genes
        roles = idx.roles[ref]
        projections = hf.confident_projection_pairs(roles)
        owner = {tuple(k.split(":")): {idx.owner[k.split(":")[1]]} for k in raw[ref]}
        excluded = set()
        for pair in owner:
            resident = idx.primary[gb[pair[1]][0]]
            available = refs.intersection(families[idx.owner[pair[1]]].tips)
            if len(resident) != 1 or not resident <= available or len(available) < 2:
                excluded.add(pair)
        # Positions validated links globally. A reference may have no additional anchors.
        local = [(a, b) for a, b in links if (a in ga and b in gb) or (b in ga and a in gb)]
        scan, barriers = filter_scan(
            raw[ref],
            ga,
            gb,
            projections,
            excluded,
            owner,
            local,
            min_pairs,
            None,
            roles,
            idx.owner,
            require_extra=False,
        )
        blocks = hf.find_gene_conversion(scan, ga, gb, projections, min_pairs=min_pairs)
        data = [r[:3] for r in hf.find_gene_pair_info(blocks, scan, ga, gb, "panel")]
        zones = hf.find_conversion_zones_with_ids_to_file(
            data, ga, gb, projection_map=roles, min_run=minimum, barriers=barriers
        )
        signals = defaultdict(set)
        for hit in zones:
            role = roles[hit["contig1"], hit["contig2"]]
            expected = "blue" if role == "primary" else "red"
            if hit["color"] == expected:
                signals[hit["zone_id"], role].add(hit["gene2"])
        for (_, role), genes in signals.items():
            yield ref, role, genes


def site_check(a, b, x):
    """Descriptive donor and resident matches at informative nucleotide sites."""
    donor = resident = run = best = 0
    if not len(a) == len(b) == len(x):
        raise InputError("Alignment sequences have unequal lengths")
    for d, r, base in zip(a, b, x):
        if not {d, r, base} <= set("ACGT"):
            run = 0
        elif d != r:
            if base == d:
                donor += 1
                run += 1
                best = max(best, run)
            else:
                resident += int(base == r)
                run = 0
    return donor, resident, best


def annotate(rows, path):
    """A manifest maps family names to aligned nucleotide FASTAs."""
    todo = defaultdict(list)
    for r in rows:
        if "_anchor" in r:
            todo[r["Family"]].append(r)
            r["Sequence"] = "not_available"
    seen = set()
    try:
        with Path(path).open() as f:
            for line in f:
                if not line.strip() or line.startswith("#"):
                    continue
                fields = line.rstrip("\r\n").split("\t")
                if len(fields) != 2 or not all(fields) or fields[0] in seen:
                    raise InputError("Expected unique family and aligned FASTA path")
                family, filename = fields
                seen.add(family)
                if family not in todo:
                    continue
                seq = SeqIO.to_dict(SeqIO.parse(str(Path(path).parent / filename), "fasta"))
                if (
                    not seq
                    or len({len(s) for s in seq.values()}) != 1
                    or any(not s or set(str(s.seq).upper()) - set("ACGTRYSWKMBDHVN-?.") for s in seq.values())
                ):
                    raise InputError(f"Invalid aligned DNA for {family}")
                for r in todo[family]:
                    keys = [r["_anchor"], r["_resident"], r["Gene"]]
                    if all(g in seq for g in keys):
                        d, b, run = site_check(*(str(seq[g].seq).upper() for g in keys))
                        r.update(Sequence="checked", Donor_sites=d, Resident_sites=b, Max_donor_run=run)
    except (ValueError, OSError) as e:
        raise InputError(str(e)) from e


def paired(families, idx, threshold):
    """Emit each reciprocal pair once. Bit order: reference A, B, target a, b."""
    from phylotracer.haplofinder_local import MIN_ANCHORS

    for x, fid in sorted(idx.owner.items()):
        t, c = idx.chrom[x]
        if t != idx.target or len(idx.primary[c]) != 1:
            continue
        (a,) = idx.primary[c]
        for b in sorted(idx.roles):
            if b <= a:
                continue
            y, ny, _ = idx.choose(x, b, True)
            if not y:
                continue
            back, nx, _ = idx.choose(y, a, True)
            if back != x:
                continue
            scores = [nx, ny]
            refs = []
            for ref in (a, b):
                u, i, _ = idx.choose(x, ref)
                v, j, _ = idx.choose(y, ref)
                if not u or u != v:
                    break
                refs.append(u)
                scores.extend((i, j))
            if len(refs) != 2 or min(scores) < MIN_ANCHORS:
                continue
            masks = families[fid].induced(refs + [x, y])
            shape = tuple(sorted(masks))
            support = min(masks.values()) if len(masks) == 2 and None not in masks.values() else None
            state = {
                (5, 10): "Normal",
                (6, 9): "Crossed",
                (12, 13): "Like_first",
                (12, 14): "Like_second",
            }.get(shape, "Other")
            if support is None or support < threshold:
                state = "Weak"
            yield a, b, x, y, state, support, min(scores)


def runs(points, normal, minimum):
    """Nearest compatible monotone run, bounded on both axes, allowing inversions."""
    from bisect import bisect_right

    stops = [sorted(pos) for pos in zip(*normal)]

    def clear(u, v):
        for axis, p, q in zip(stops, u, v):
            lo, hi = sorted((p, q))
            if bisect_right(axis, lo) != bisect_right(axis, hi):
                return False
        return True

    active = []
    groups = []
    for point in sorted(points):
        x, y = point[:2]
        active = [i for i in active if x - groups[i][-1][0] <= WINDOW]
        options = []
        for i in active:
            g = groups[i]
            u, v = g[-1][:2]
            if (
                x > u
                and 0 < abs(y - v) <= WINDOW
                and (len(g) == 1 or (v - g[-2][1]) * (y - v) > 0)
                and clear((u, v), (x, y))
            ):
                options.append((x - u + abs(y - v), i))
        if options:
            groups[min(options)[1]].append(point)
        else:
            active.append(len(groups))
            groups.append([point])
    for group in groups:
        if len({p[2] for p in group}) >= minimum:
            yield group


def reciprocal_runs(points, normal, minimum):
    """Scan both axes and retain nonoverlapping proposals, independent of axis names."""
    options = {}
    for reverse in (False, True):
        ordered = [(y, x, *rest) for x, y, *rest in points] if reverse else points
        stops = [(y, x) for x, y in normal] if reverse else normal
        for group in runs(ordered, stops, minimum):
            genes = tuple(sorted(g for p in group for g in p[3:]))
            options[genes] = len({p[2] for p in group})
    occupied = set()
    for genes in sorted(options, key=lambda g: (-options[g], -len(g), g)):
        if occupied.isdisjoint(genes):
            occupied.update(genes)
            yield set(genes)


def classify(
    families,
    genomes,
    target,
    roles,
    raw,
    links=(),
    minimum=5,
    min_pairs=10,
    alignments=None,
    pair_cut=50,
    gd_cut=50,
    kind="unknown",
):
    """One row per target. A chain, an oriented vote and a paired pattern are distinct."""
    idx = Positions(families, genomes, target, roles, links)
    rows = analyze(families, genomes, target, roles, pair_cut, gd_cut, kind, positions=idx)
    by = {r["Gene"]: r for r in rows}
    ranks = genomes[target].ranks
    cross, normal, partners = defaultdict(list), defaultdict(list), defaultdict(set)
    for a, b, x, y, state, sup, anchors in paired(families, idx, max(gd_cut, pair_cut)):
        if any(by[g].get("Reason") == "unplaced" for g in (x, y)):
            continue
        key = (a, b, by[x]["Chr"], by[y]["Chr"])
        for gene, mate in ((x, y), (y, x)):
            row = by[gene]
            row.setdefault("_pairs", []).append((a, b, state, mate, sup, anchors))
        if state == "Normal":
            normal[key].append((ranks[x], ranks[y]))
        if state == "Crossed":
            partners[x].add(y)
            partners[y].add(x)
            cross[key].append((ranks[x], ranks[y], idx.owner[x], x, y))
    for r in rows:
        if "_winner" in r:
            r["Winner"] = r["_winner"]
        if "_pairs" in r:
            pairs = sorted(r["_pairs"])
            r["Quartet"] = ";".join(f"{a}/{b}={s}" for a, b, s, *_ in pairs)
            r["Pair_evidence"] = ";".join(
                f"{g}:{round(v, 5) if v is not None else NA}:{n}" for _, _, _, g, v, n in pairs
            )
    assigned = set()
    events = []

    def event(genes, pattern, direction, source):
        assert not assigned.intersection(genes)
        assigned.update(genes)
        events.append((sorted(genes), pattern, direction, source))

    def conflict(g):
        return (
            len(partners[g]) != 1
            or "_anchor" in by[g]
            or by[g].get("Reason") == "conflicting_affinities"
            or by[g].get("_winner") not in (None, by[next(iter(partners[g]))].get("Recipient"))
            or by[g].get("Reason", "").startswith("ambiguous_copy:")
        )

    bad = {g for g in partners if conflict(g)}
    bad.update(g for g, ps in partners.items() if ps & bad)
    for g in partners:
        r = by[g]
        for col in ("_anchor", "_resident", "Donor", "Direction", "Support", "Counterpart"):
            r.pop(col, None)
        if g in bad:
            r.update(Status="Unresolved", Reason="competing_pairs", Confidence=NA, Pattern="Hint")
        else:
            (mate,) = partners[g]
            r.update(
                Status="Candidate",
                Evidence="Reciprocal",
                Reason="paired_affinity",
                Counterpart=mate,
                Confidence=NA,
                Pattern="Hint",
            )
    for key, points in sorted(cross.items()):
        clean = [p for p in points if p[3] not in bad and p[4] not in bad]
        for members in reciprocal_runs(clean, normal[key], minimum):
            event(members, "Crossed", "<->".join(key[:2]), "Paired")

    chains = defaultdict(list)
    for ref, role, genes in legacy_spans(families, idx, raw, links, min_pairs, minimum):
        ordered = sorted(genes, key=lambda g: (ranks[g], g))
        chains[ref].append((by[ordered[0]]["Chr"], ranks[ordered[0]], ordered, role))
    proposals = []
    for ref in sorted(chains):
        for i, (chrom, _, genes, role) in enumerate(sorted(chains[ref]), 1):
            gap = max((ranks[y] - ranks[x] - 1 for x, y in zip(genes, genes[1:])), default=0)
            span = f"{chrom}:{min(by[g]['Start'] for g in genes)}-{max(by[g]['End'] for g in genes)}"
            for g in genes:
                r = by[g]
                for k, v in [
                    ("Chain_ID", f"{ref}:{i:05d}"),
                    ("Chain_size", len(genes)),
                    ("Chain_role", role),
                    ("Chain_span", span),
                    ("Chain_max_gap", gap),
                ]:
                    r[k] = str(v) if k not in r else f"{r[k]};{v}"
            proposals.append(
                (-len({idx.owner[g] for g in genes}), -len(genes), chrom, ranks[genes[0]], genes)
            )
    # Prefer a complete chain to a nested projection, without using reference names.
    for *_, genes in sorted(proposals):
        # A second projection may corroborate the same hits, never count them twice.
        parts = [[]]
        for g in genes:
            r = by[g]
            if g in assigned or g in partners or r["Status"] == "Background":
                parts.append([])
            else:
                parts[-1].append(g)
        for part in parts:
            if len({idx.owner[g] for g in part}) < minimum:
                continue
            votes = [by[g] for g in part if "_anchor" in by[g]]
            names = {r["Direction"] for r in votes}
            if len(names) == 1 and len({r["Family"] for r in votes}) >= 2:
                event(part, "Replacement", names.pop(), "Chain")
            else:
                event(part, "Undirected", NA, "Chain")

    # Unchained votes must be independently collinear in target and donor.
    candidates, stops = defaultdict(list), defaultdict(list)
    for r in rows:
        g = r["Gene"]
        if r["Status"] == "Background":
            for donor in roles:
                if donor == r["Recipient"]:
                    continue
                h, score, _ = idx.choose(g, donor)
                if h and score >= 3:
                    stops[r["Chr"], donor, idx.chrom[h][1]].append((ranks[g], genomes[donor].ranks[h]))
        if "_anchor" not in r or g in assigned or "Chain_ID" in r:
            continue
        h = r["_anchor"]
        donor, c = idx.chrom[h]
        if min(idx.choose(g, p)[1] for p in (donor, r["Recipient"])) >= 3:
            candidates[r["Chr"], donor, c].append((ranks[g], genomes[donor].ranks[h], r["Family"], g))
    for key, points in sorted(candidates.items()):
        for group in runs(points, stops[key], minimum):
            event({p[3] for p in group}, "Replacement", by[group[0][3]]["Direction"], "Panel")
    for r in rows:
        if r["Gene"] in assigned:
            continue
        if "_anchor" in r and r["Confidence"] == "High":
            event([r["Gene"]], "Singleton", r["Direction"], "Unclustered")
        elif (
            r["Status"] in ("Candidate", "Hint")
            or "Chain_ID" in r
            or r.get("Reason") in ("weak_quartet", "discordant_quartet")
        ):
            r["Pattern"] = "Hint"
    order = {g: i for i, g in enumerate(by)}
    for i, (genes, pattern, direction, source) in enumerate(
        sorted(events, key=lambda e: min(order[g] for g in e[0])), 1
    ):
        members = [by[g] for g in genes]
        n = len({r["Family"] for r in members})
        votes = n if pattern == "Crossed" else len({r["Family"] for r in members if "_anchor" in r})
        for c in sorted({r["Chr"] for r in members}):
            arm = [r for r in members if r["Chr"] == c]
            lo = min(r["Start"] for r in arm)
            hi = max(r["End"] for r in arm)
            for r in arm:
                r.update(
                    Pattern=pattern,
                    Event_ID=f"E{i:06d}",
                    Event_direction=direction,
                    Source=source,
                    N_votes=votes,
                    N_genes=len(genes),
                    N_families=n,
                    Event_start=lo,
                    Event_end=hi,
                )
    if alignments:
        annotate(rows, alignments)
    return rows
