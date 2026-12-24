"""Position-only resolution of competing P–H links before the HaploFinder scan."""

from contextlib import nullcontext
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
import csv
from pathlib import Path

from phylotracer.HaploFinder import _chromosome_last_rank, _gene_ranks, CONV_MAX_GAP_GENES
from phylotracer.input_checks import InputError

WINDOW = CONV_MAX_GAP_GENES
MIN_ANCHORS = 3
MARGIN = 2


def _lis(points):
    """Strictly increasing chain length. Equal source positions never count twice."""
    tails = []
    for _, y in sorted(points, key=lambda t: (t[0], -t[1])):
        i = bisect_left(tails, y)
        if i == len(tails):
            tails.append(y)
        else:
            tails[i] = y
    return len(tails)


def _support(anchors, xs, x, y, excluded, last_x, last_y):
    """Count independent anchors around the focal pair in either orientation."""
    local = [
        (a - x, b - y)
        for a, b, fid in anchors[bisect_left(xs, x - WINDOW) : bisect_right(xs, x + WINDOW)]
        if fid not in excluded and a != x and b != y and abs(b - y) <= WINDOW
    ]
    best = 0
    for sign in (1, -1):
        left = _lis((a, b * sign) for a, b in local if a < 0 and b * sign < 0)
        right = _lis((a, b * sign) for a, b in local if a > 0 and b * sign > 0)
        near_start = x <= WINDOW and (y if sign == 1 else last_y - y) <= WINDOW
        near_end = last_x - x <= WINDOW and (last_y - y if sign == 1 else y) <= WINDOW
        if (left or near_start) and (right or near_end):
            best = max(best, left + right)
    return best


def _choices(by_gene, ranks, scores):
    """Compare alternatives within a block, allowing disjoint supported blocks.

    Distant alternatives still compete if only one of them has positional
    evidence. Separate copies with disjoint windows may both be real.
    """
    verdict = {}
    for pairs in by_gene.values():
        if len(pairs) == 1:
            verdict[pairs[0]] = "unique"
            continue
        groups = []
        previous = None
        for key in sorted(pairs, key=lambda k: ranks[k]):
            chrom, pos = ranks[key]
            if previous is None or chrom != previous[0] or pos - previous[1] > 2 * WINDOW:
                groups.append([])
            groups[-1].append(key)
            previous = ranks[key]
        strong = [g for g in groups if max(scores[k] for k in g) >= MIN_ANCHORS]
        if len(strong) < 2:
            groups = [pairs]
        for group in groups:
            top = sorted((scores[k] for k in group), reverse=True)
            winner = top[0] >= MIN_ANCHORS and (len(top) == 1 or top[0] - top[1] >= MARGIN)
            for key in group:
                verdict[key] = (
                    "ambiguous" if not winner else "supported" if scores[key] == top[0] else "alternative"
                )
    return verdict


def _anchors(pairs, extra, gene_families, ra, rb):
    """Make all decisions simultaneously from a fixed, colour-blind reference."""
    by_a, by_b = defaultdict(list), defaultdict(list)
    for key in pairs:
        a, b = key
        by_a[a].append(key)
        by_b[b].append(key)

    # Only unambiguous links may anchor another family. An external link
    # can be an anchor, never an extra vote for its own candidate.
    seeds = {k for k in pairs if len(by_a[k[0]]) == len(by_b[k[1]]) == 1}
    extra = {(a, b) for a, b in extra if len(gene_families[a]) == 1 and gene_families[a] == gene_families[b]}
    seeds.update(extra)
    ca, cb = Counter(a for a, b in seeds), Counter(b for a, b in seeds)
    source = {}
    for a, b in seeds:
        if ca[a] != 1 or cb[b] != 1:
            continue
        ids = gene_families[a] | gene_families[b]
        if len(ids) == 1 and gene_families[a] and gene_families[b]:
            source[a, b] = next(iter(ids))
    counts = Counter(source.values())
    anchors = sorted((ra[a], rb[b], f) for (a, b), f in source.items() if counts[f] == 1)
    return anchors, sum(k in extra and counts[f] == 1 for k, f in source.items())


def resolve(pairs, families, ga, gb, extra=(), roles=None, tip_ids=None, require_extra=True):
    """Resolve within projection roles. Keep independently supported distant loci."""
    ra, rb = _gene_ranks(ga), _gene_ranks(gb)
    la, lb = _chromosome_last_rank(ra, ga), _chromosome_last_rank(rb, gb)
    groups, links = defaultdict(list), defaultdict(set)
    gene_families = defaultdict(set)
    for (a, b), ids in families.items():
        gene_families[a].update(ids)
        gene_families[b].update(ids)
    by_a, by_b = defaultdict(list), defaultdict(list)
    x, y = {}, {}
    for a, b in pairs:
        chrom = ga[a][0], gb[b][0]
        role = (roles or {}).get(chrom)
        groups[chrom].append((a, b))
        by_a[a, role].append((a, b))
        by_b[b, role].append((a, b))
        x[a, b], y[a, b] = (chrom[0], ra[a]), (chrom[1], rb[b])
    for a, b in extra:
        if b in ga and a in gb:
            a, b = b, a
        if a in ra and b in rb:
            links[ga[a][0], gb[b][0]].add((a, b))
            for g in (a, b):
                if tip_ids and g in tip_ids:
                    gene_families[g].add(tip_ids[g])
    scores, usable = {}, 0
    for c, members in groups.items():
        anchors, count = _anchors(members, links[c], gene_families, ra, rb)
        usable += count
        xs = [r[0] for r in anchors]
        role = (roles or {}).get(c)
        for a, b in members:
            if len(by_a[a, role]) > 1 or len(by_b[b, role]) > 1:
                scores[a, b] = _support(
                    anchors, xs, ra[a], rb[b], gene_families[a] | gene_families[b], la[c[0]], lb[c[1]]
                )
    if require_extra and extra and not usable:
        raise InputError("--synteny: no usable same-family, unambiguous anchors on eligible projections")
    va, vb = _choices(by_a, y, scores), _choices(by_b, x, scores)
    verdict = {}
    for key in pairs:
        votes = va[key], vb[key]
        if "ambiguous" in votes:
            state = "ambiguous"
        elif "alternative" in votes:
            state = "alternative"
        elif "supported" in votes:
            state = "supported"
        else:
            state = "unique"
        verdict[key] = state, scores.get(key, ".")
    return verdict


def filter_scan(
    raw,
    ga,
    gb,
    projections,
    excluded,
    families,
    extra,
    minimum,
    directory,
    roles=None,
    tip_ids=None,
    require_extra=True,
):
    """Keep original evidence, remove rejected alternatives, block uncertain intervals."""
    selected = set(projections)
    eligible, status = set(), {}
    for pair in families:
        a, b = pair
        if pair in excluded:
            status[pair] = ("missing_parent", ".")
        elif a not in ga or b not in gb:
            status[pair] = ("no_position", ".")
        elif (ga[a][0], gb[b][0]) not in selected:
            status[pair] = ("not_projected", ".")
        else:
            eligible.add(pair)
    status.update(resolve(eligible, families, ga, gb, extra, roles, tip_ids, require_extra))
    accepted = {p for p, (s, _) in status.items() if s in ("unique", "supported")}
    totals = Counter((ga[a][0], gb[b][0]) for a, b in accepted)
    keep, barriers = {}, set()
    audit = (
        (Path(directory) / "haplofinder_pair_audit.tsv").open("w", newline="")
        if directory is not None
        else nullcontext()
    )
    with audit as file:
        write = csv.writer(file, delimiter="\t", lineterminator="\n").writerow if file else lambda _: None
        write(["gene_a", "gene_b", "family", "raw", "status", "anchors", "scan"])
        for a, b in sorted(status):
            state, score = status[a, b]
            colour = raw[f"{a}:{b}"]
            passed = (a, b) in accepted and totals[ga[a][0], gb[b][0]] >= minimum
            if passed:
                keep[f"{a}:{b}"] = colour
            elif state == "ambiguous":
                barriers.add((a, b))
            write([a, b, ",".join(sorted(families[a, b])), colour, state, score, int(passed)])
    return keep, barriers


def _crosses(axes, x, y):
    return any(bisect_left(axis, min(a, b)) < bisect_right(axis, max(a, b)) for axis, a, b in zip(axes, x, y))


def qualifying_fragments(points, members, axes, qualifies):
    """An unresolved rank on either axis separates adjacent signal pairs."""
    parts = []
    current = []
    for i in members:
        if current and _crosses(axes, points[current[-1]], points[i]):
            if qualifies(current):
                parts.append(current)
            current = []
        if not _crosses(axes, points[i], points[i]):
            current.append(i)
    if current and qualifies(current):
        parts.append(current)
    return parts


def boundary_core(points, members, axes, left, right, end_b, max_gap, qualifies, parts=None):
    """Return one independently supported core and its uncertain side, if any.

    Left and right refer to increasing reference rank, even on an inversion.
    A barrier touching a point makes that point unusable on either axis.
    """
    if parts is None:
        parts = qualifying_fragments(points, members, axes, qualifies)
    if len(parts) != 1:
        return None

    core = parts[0]
    uncertain = []
    for side, flank, idx in (("left", left, 0), ("right", right, -1)):
        edge = points[core[idx]]
        if flank is None:
            limit = (edge[0], end_b)
        else:
            limit = points[flank]
            if _crosses(axes, limit, limit):
                return None
        if any(abs(a - b) > max_gap for a, b in zip(edge, limit)):
            return None
        if core[idx] != members[idx] or _crosses(axes, edge, limit):
            uncertain.append(side)
    if len(uncertain) > 1:
        return None
    return core, uncertain[0] if uncertain else "none"
