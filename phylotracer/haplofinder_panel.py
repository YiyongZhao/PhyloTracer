"""Gene-level ancestry discordance. Keep chromosome origin and tree affinity separate."""

import csv
import logging
import math
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path

from ete3 import Tree
from ete3.parser.newick import NewickError

from phylotracer.HaploFinder import (
    DOT_STYLES,
    dot_legend_handle,
    _gene_ranks,
    _chromosome_last_rank,
    eligible_haplo_tree,
    infer_projection_color_map,
    read_gff,
    read_lens,
    check_orders_within_lens,
)
from phylotracer.haplofinder_local import MIN_ANCHORS, MARGIN, _support
from phylotracer.input_checks import InputError, read_gene_to_species

LOG = logging.getLogger(__name__)
NA = "."


CUTOFF = {"bootstrap": 70, "ufboot": 95, "posterior": 95, "fasttree": 95}
SUPPORT_SCALES = ("auto", "unit", "percent")


def _parse_float(label):
    text = (label or "").strip()
    if not text or "/" in text:
        return None
    try:
        v = float(text)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def _number(label):
    v = _parse_float(label)
    return v if v is not None and 0 <= v <= 100 else None


@dataclass
class Genome:
    genes: dict
    lens: list

    def __post_init__(self):
        self.ranks = _gene_ranks(self.genes)
        self.last = _chromosome_last_rank(self.ranks, self.genes)

    @classmethod
    def read(cls, gff, lengths):
        rows, genes = read_gff(str(gff))
        lens = read_lens(str(lengths))
        check_orders_within_lens(rows, lens, str(gff), str(lengths))
        return cls(genes, lens)


def read_panel(path, target):
    refs = {}
    with Path(path).open() as f:
        for i, line in enumerate(f, 1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 3 or not all(fields):
                raise InputError(f"{path} line {i} requires species, GFF and lens separated by tabs")
            ref, gff, lens = fields
            if ref in refs or ref == target:
                raise InputError(f"Repeated or target species in reference panel: {ref}")
            refs[ref] = Genome.read(Path(path).parent / gff, Path(path).parent / lens)
    if len(refs) < 2:
        raise InputError("A reference panel needs at least two different reference lineages")
    return dict(sorted(refs.items()))


@dataclass
class Family:
    # Paths run from a leaf's parent to the root, labels use a percentage scale.
    paths: dict
    support: dict
    raw: dict
    tips: dict
    label_counts: tuple = ()
    scale_cue: str = "none"

    def induced(self, names):
        """Internal clades defined by selected leaves. Ignore unary paths in the induced tree."""
        masks = defaultdict(int)
        for i, name in enumerate(names):
            for node in self.paths[name]:
                masks[node] |= 1 << i
        full = (1 << len(names)) - 1
        result = {}
        for node, mask in masks.items():
            if mask != full and mask & (mask - 1):
                # Descendant first for every path containing this subset.
                result.setdefault(mask, self.support.get(node))
        return result


def extract(tree, species, target, refs, pair_cut=50, gd_cut=50, kind="unknown", support_scale="auto"):
    """Extract original S/D relationships from one postorder pass, without resolving multifurcations."""
    if support_scale not in SUPPORT_SCALES:
        raise InputError(
            f"Invalid --panel_support_scale {support_scale!r}; expected one of: {', '.join(SUPPORT_SCALES)}"
        )
    leaves = [n.name for n in tree]
    if len(leaves) != len(set(leaves)):
        raise InputError("Repeated gene ID within a panel tree")
    missing_tips = {g for g in leaves if g not in species}
    if missing_tips:
        raise InputError(f"Unmapped tip in panel tree: {min(missing_tips)}")
    wanted = set(refs) | {target}
    tips = defaultdict(list)
    for gene in leaves:
        if species[gene] in wanted:
            tips[species[gene]].append(gene)
    nodes = list(tree.traverse("postorder"))
    internal = {n: i for i, n in enumerate(nodes) if not n.is_leaf()}
    non_root = [n for n in internal if not n.is_root()]
    labels = {}
    missing = compound = invalid = 0
    unit_out_of_range = []
    for n in non_root:
        text = (n.name or "").strip()
        if not text:
            missing += 1
            labels[n] = None
        elif "/" in text:
            compound += 1
            labels[n] = None
        else:
            v = _parse_float(text)
            if v is None:
                invalid += 1
                labels[n] = None
            elif support_scale == "unit" and not (0 <= v <= 1):
                unit_out_of_range.append(v)
                labels[n] = None
            elif not (0 <= v <= 100):
                invalid += 1
                labels[n] = None
            else:
                labels[n] = v
    if unit_out_of_range:
        sample = ", ".join(f"{v:g}" for v in sorted(set(unit_out_of_range))[:5])
        raise InputError(
            f"--panel_support_scale unit requires non-root internal branch supports in [0, 1], "
            f"but found value(s) outside [0, 1]: {sample}. "
            f"Verify branch support labels and specify --panel_support_scale percent or auto."
        )
    values = {v for v in labels.values() if v is not None}
    if not values:
        scale_cue = "none"
    elif any(v > 1 for v in values):
        scale_cue = "percent"
    elif values <= {0, 1}:
        scale_cue = "only_01"
    else:
        scale_cue = "unit_fraction"

    if support_scale == "unit":
        scale = 100
        ambiguous = False
    elif support_scale == "percent":
        scale = 1
        ambiguous = False
    else:
        scale = 1 if scale_cue == "percent" else 100
        ambiguous = kind in ("unknown", "bootstrap", "ufboot") and scale_cue == "only_01"

    def _scaled(v):
        return round(v * 100, 12) if scale == 100 else float(v)

    scores = {n: (_scaled(v) if v is not None and not ambiguous else None) for n, v in labels.items()}
    paths, raw, groups, used = {}, {}, {}, {}

    def good(n, cutoff):
        return n.is_leaf() or cutoff <= 0 or (scores.get(n) is not None and scores[n] >= cutoff)

    for node in nodes:
        if node.is_leaf():
            sp = species[node.name]
            groups[node] = {sp: [node.name]}
            if sp in wanted:
                paths[node.name] = tuple(internal[p] for p in node.iter_ancestors())
            used[node] = set()
            continue
        children = node.children
        group = defaultdict(list)
        covered = set()
        for child in children:
            covered.update(used.pop(child))
            for sp, genes in groups[child].items():
                group[sp].extend(genes)
        if len(children) == 2 and target in group:
            left, right = (groups[c] for c in children)
            dup = not left.keys().isdisjoint(right)
            for ref in group.keys() & set(refs):
                if not dup and len(group) == 2 and good(node, pair_cut):
                    colour = "red"
                elif (
                    dup
                    and ref not in covered
                    and good(node, gd_cut)
                    and all(good(c, gd_cut) for c in children)
                ):
                    covered.add(ref)
                    colour = "blue"
                else:
                    continue
                for one, other in ((left, right), (right, left)):
                    for a in one.get(ref, ()):
                        for b in other.get(target, ()):
                            raw[a, b] = colour
        for child in children:
            del groups[child]
        groups[node], used[node] = group, covered
    numeric = sum(v is not None for v in labels.values())
    valid = sum(v is not None for v in scores.values())
    quality = (valid, numeric - valid, missing, compound, invalid)
    return Family(paths, {internal[n]: v for n, v in scores.items()}, raw, dict(tips), quality, scale_cue)


def load_families(entries, species, target, refs, support_scale="auto", **settings):
    if support_scale not in SUPPORT_SCALES:
        raise InputError(
            f"Invalid --panel_support_scale {support_scale!r}; expected one of: {', '.join(SUPPORT_SCALES)}"
        )
    entry_list = []
    seen_fids = set()
    for fid, path in entries:
        if fid in seen_fids:
            raise InputError(f"Duplicate family: {fid}")
        seen_fids.add(fid)
        entry_list.append((fid, path))
    entry_list.sort(key=lambda item: item[0])

    families = {}
    seen = set()
    n_eligible = 0
    for fid, path in entry_list:
        try:
            tree = Tree(str(path), format=1)
        except (NewickError, OSError) as exc:
            raise InputError(f"Cannot read {fid}: {exc}") from exc
        if not eligible_haplo_tree(tree, fid, str(path)):
            continue
        n_eligible += 1
        try:
            f = extract(tree, species, target, refs, support_scale=support_scale, **settings)
        except InputError as exc:
            if support_scale == "unit" and "--panel_support_scale unit" in str(exc):
                raise InputError(f"{fid}: {exc}") from exc
            raise
        overlap = seen.intersection(f.paths)
        if overlap:
            raise InputError(f"Panel requires globally unique gene IDs: {min(overlap)}")
        seen.update(f.paths)
        if target in f.tips:
            families[fid] = f

    pair_cut = settings.get("pair_cut", 50)
    gd_cut = settings.get("gd_cut", 50)
    kind = settings.get("kind", "unknown")
    n_listed = len(entry_list)
    if not families:
        LOG.info(
            "Panel families: listed=%d, eligible=%d, target=0 (scale=%s, evidence=%s).",
            n_listed, n_eligible, support_scale, kind,
        )
        return families

    counts = [f.label_counts for f in families.values()]
    valid, ambiguous, missing, compound, invalid = map(sum, zip(*counts))
    n_target = len(families)
    usable_families = sum(row[0] > 0 for row in counts)
    ambiguous_families = sum(row[1] > 0 for row in counts)
    cue_counts = Counter(f.scale_cue for f in families.values())
    percent_trees = cue_counts["percent"]
    unit_fraction_trees = cue_counts["unit_fraction"]
    only_01_trees = cue_counts["only_01"]
    no_numeric_trees = cue_counts["none"]
    raw_pairs = sum(len(f.raw) for f in families.values())
    supported_raw_pairs = sum(
        len(f.raw) for f in families.values() if f.label_counts[0] > 0 and f.label_counts[1] == 0
    )

    LOG.info(
        "Panel families: listed=%d, eligible=%d, target=%d, usable_support=%d, ambiguous_01=%d "
        "(scale=%s, evidence=%s; cues: >1=%d, 0-1_decimal=%d, only_01=%d, no_numeric=%d). "
        "Non-root branches: usable=%d, ambiguous_01=%d, missing=%d, compound=%d, invalid=%d. "
        "Raw pairs=%d (supported_raw_pairs=%d).",
        n_listed, n_eligible, n_target, usable_families, ambiguous_families,
        support_scale, kind,
        percent_trees, unit_fraction_trees, only_01_trees, no_numeric_trees,
        valid, ambiguous, missing, compound, invalid, raw_pairs, supported_raw_pairs,
    )

    if support_scale == "auto":
        if sum(c > 0 for c in (percent_trees, unit_fraction_trees, only_01_trees)) >= 2:
            LOG.warning(
                "Panel support: mixed numeric scale cues across %d target families "
                "(>1=%d, 0-1_decimal=%d, only_01=%d, no_numeric=%d). "
                "Mixed cues alone do not imply different tree-building methods; "
                "inspect branch support labels and specify --panel_support_scale unit or percent if one scale applies.",
                n_target, percent_trees, unit_fraction_trees, only_01_trees, no_numeric_trees,
            )
        if ambiguous > 0:
            LOG.warning(
                "Panel support: %d/%d target families (%d non-root branches) had only 0/1 labels "
                "and were conservatively marked ambiguous under --panel_support_scale auto with "
                "--evidence_support %s. Verify labels and specify --panel_support_scale unit or percent if known.",
                ambiguous_families, n_target, ambiguous, kind,
            )

    has_positive_cutoff = gd_cut > 0 or pair_cut > 0
    if has_positive_cutoff:
        if valid == 0:
            raise InputError(
                f"No usable non-root branch support across {n_target} target families "
                f"(scale={support_scale}, evidence={kind}; "
                f"non-root branches: usable={valid}, ambiguous_01={ambiguous}, "
                f"missing={missing}, compound={compound}, invalid={invalid}; "
                f"raw_pairs={raw_pairs}, supported_raw_pairs={supported_raw_pairs}) "
                f"with positive thresholds (gd_support={gd_cut:g}, pair_support={pair_cut:g}). "
                f"Inspect branch support labels and specify --panel_support_scale unit or "
                f"--panel_support_scale percent after verifying the scale (or set both thresholds to 0)."
            )
        if ambiguous > 0 and supported_raw_pairs == 0:
            raise InputError(
                f"Ambiguous 0/1 branch support blocked {ambiguous_families}/{n_target} target families "
                f"({ambiguous} non-root branches) and yielded 0 supported raw pairs "
                f"(scale={support_scale}, evidence={kind}; "
                f"non-root branches: usable={valid}, ambiguous_01={ambiguous}, "
                f"missing={missing}, compound={compound}, invalid={invalid}; "
                f"raw_pairs={raw_pairs}, supported_raw_pairs={supported_raw_pairs}) "
                f"with positive thresholds (gd_support={gd_cut:g}, pair_support={pair_cut:g}). "
                f"Inspect branch support labels and specify --panel_support_scale unit or "
                f"--panel_support_scale percent after verifying the scale."
            )
    return families


def projections(families, genomes, target, minimum=5):
    """Whole chromosome identity, never inferred from the best topology of one locus."""
    refnames = sorted(set(genomes) - {target})
    by_gene = {g: p for p in refnames for g in genomes[p].genes}
    raw = {p: {} for p in refnames}
    for fid in sorted(families):
        family = families[fid]
        for (a, b), col in sorted(family.raw.items()):
            if a in by_gene and b in genomes[target].genes:
                raw[by_gene[a]][a + ":" + b] = col
    roles = {}
    for p in refnames:
        ga, gb = genomes[p], genomes[target]
        _, roles[p] = infer_projection_color_map(
            raw[p], ga.genes, gb.genes, ga.lens, gb.lens, min_shared_pairs=minimum
        )
    return roles, raw


class Positions:
    """Index unique within-chromosome family links, excluding the focal family from its own support."""

    def __init__(self, families, genomes, target, roles, links=()):
        self.genomes, self.target, self.roles = genomes, target, roles
        self.chrom = {g: (p, info[0]) for p, genome in genomes.items() for g, info in genome.genes.items()}
        self.owner = {}
        self.by_family = {}
        self.primary = defaultdict(set)
        self.ref_chrom = defaultdict(set)
        for p, projection in roles.items():
            for (a, b), role in projection.items():
                if role in ("primary", "homeologous"):
                    self.ref_chrom[b, p].add(a)
                if role == "primary":
                    self.primary[b].add(p)
        anchors = defaultdict(list)
        for fid, fam in families.items():
            group = defaultdict(list)
            for g in fam.paths:
                if g in self.chrom:
                    self.owner[g] = fid
                    group[self.chrom[g]].append(g)
            self.by_family[fid] = group
            for (p, c), hits in group.items():
                if p != target or len(hits) != 1:
                    continue
                x = genomes[p].ranks[hits[0]]
                for (q, d), alternatives in group.items():
                    if len(alternatives) != 1 or (p, c) == (q, d):
                        continue
                    if q != target and d not in self.ref_chrom[c, q]:
                        continue
                    anchors[c, q, d].append((x, genomes[q].ranks[alternatives[0]], fid))
        extra = defaultdict(set)
        for a, b in links:
            if a not in self.owner or self.owner[a] != self.owner.get(b):
                continue
            for g, h in [(a, b), (b, a)]:
                p, c = self.chrom[g]
                q, d = self.chrom[h]
                if p == target and (p, c) != (q, d):
                    extra[c, q, d, self.owner[g]].add((genomes[p].ranks[g], genomes[q].ranks[h]))
        if links and not extra:
            raise InputError("No same-family target links in the supplied synteny")
        for (c, q, d, fid), xy in extra.items():
            if len(xy) == 1:
                anchors[c, q, d].append((*next(iter(xy)), fid))
        self.index = {}
        self.cache = {}
        for k, points in anchors.items():
            ordered = sorted(set(points))
            self.index[k] = ordered, [a for a, _, _ in ordered]

    def support(self, gene, other):
        t, c = self.chrom[gene]
        p, d = self.chrom[other]
        points, xs = self.index.get((c, p, d), ([], []))
        ga, gb = self.genomes[t], self.genomes[p]
        return _support(
            points, xs, ga.ranks[gene], gb.ranks[other], {self.owner[gene]}, ga.last[c], gb.last[d]
        )

    def choose(self, gene, ref, counterpart=False):
        key = (gene, ref, counterpart)
        if key not in self.cache:
            self.cache[key] = self._choose(*key)
        return self.cache[key]

    def _choose(self, gene, ref, counterpart=False):
        """Require a unique reciprocal position-supported winner when paralogs compete."""
        t, c = self.chrom[gene]
        group = self.by_family[self.owner[gene]]
        q = t if counterpart else ref
        if counterpart:
            chromosomes = [
                d
                for p, d in group
                if p == t and self.primary[d] == {ref} and self.ref_chrom[d, ref] & self.ref_chrom[c, ref]
            ]
        else:
            chromosomes = self.ref_chrom[c, ref]
        pool = [g for d in chromosomes for g in group.get((q, d), ())]
        if not pool:
            return None, 0, False
        scored = sorted(((self.support(gene, g), g) for g in pool), reverse=True)
        best, match = scored[0]
        rivals = [self.support(g, match) for g in group[t, c] if g != gene]
        if len(scored) > 1:
            rivals.append(scored[1][0])
        if rivals and (best < MIN_ANCHORS or best - max(rivals) < MARGIN):
            return None, best, True
        return match, best, False


FIELDS = """Gene Chr Start End Family Recipient Status Donor Direction Evidence Confidence
Support Anchors Copies Raw Expected Counterpart Reason Event_ID Pattern N_genes N_families
Event_start Event_end""".split()


def assess_gene(gene, fam, idx, pair_cut, gd_cut, kind):
    target, chrom = idx.chrom[gene]
    resident = idx.primary[chrom]
    row = dict(Status="Unresolved", Reason="chromosome", Confidence=NA)
    if len(resident) != 1:
        return row
    (rec,) = resident
    row["Recipient"] = rec
    selected, colours, expected, scores = {}, {}, {}, {}
    ambiguous = []
    for p in sorted(set(idx.genomes) - {target}):
        g, count, tied = idx.choose(gene, p)
        if tied:
            ambiguous.append(p)
        if g:
            selected[p], scores[p] = g, count
            colours[p] = fam.raw.get((g, gene), NA)
            expected[p] = "red" if rec == p else "blue"
    for key, data in [("Copies", selected), ("Raw", colours), ("Expected", expected), ("Anchors", scores)]:
        row[key] = ";".join(f"{p}={v}" for p, v in data.items()) or NA
    if ambiguous:
        return dict(row, Reason="ambiguous_copy:" + ",".join(ambiguous))
    if not selected:
        return dict(row, Reason="no_position_matched_reference")
    alt = {p for p in selected if p != rec and colours[p] == "red"}
    blue = colours.get(rec) == "blue"

    def unknown(reason):
        return dict(row, Status="Hint", Reason=reason, Confidence="Low", Evidence="Pair")

    if len(alt) > 1 or (alt and colours.get(rec) == "red"):
        return dict(row, Reason="conflicting_affinities")
    if rec not in selected or len(selected) < 2:
        if blue or alt:
            return unknown("incomplete_contrast")
        return dict(row, Reason="incomplete_contrast")
    # Identify the closest *sampled* lineage by all induced rooted triplets.
    # For a gene and two refs i,j, masks 3 and 5 are the two possible affinities.
    wins, strengths = Counter(), defaultdict(list)
    for i, p in enumerate(selected):
        for q in list(selected)[i + 1 :]:
            masks = fam.induced([gene, selected[p], selected[q]])
            for mask, ref in ((3, p), (5, q)):
                val = masks.get(mask)
                if val is not None and val >= pair_cut:
                    wins[ref] += 1
                    strengths[ref].append(val)
    winners = [p for p in selected if wins[p] == len(selected) - 1]
    if not winners:
        return unknown("no_supported_winner") if blue or alt else dict(row, Reason="no_supported_winner")
    (winner,) = winners
    row["_winner"] = winner
    strength = min(strengths[winner])
    row["Support"] = round(strength, 5)
    if winner == rec:
        if alt or blue:
            return dict(row, Reason="conflicting_topologies")
        return dict(row, Status="Background", Evidence="Triplet", Reason=NA)
    if (alt and winner not in alt) or colours.get(rec) == "red":
        return dict(row, Reason="conflicting_topologies")
    other, n_anchor, tied = idx.choose(gene, winner, counterpart=True)
    if tied:
        return dict(row, Reason="ambiguous_counterpart")
    mode = "Partial"
    if other:
        row["Counterpart"] = other
        masks = fam.induced([selected[winner], selected[rec], other, gene])
        if set(masks) != {12, 13}:
            return dict(row, Reason="discordant_quartet")
        if any(v is None or v < gd_cut for v in masks.values()):
            return dict(row, Reason="weak_quartet")
        strength = min(strength, *masks.values())
        mode = "Quartet"
    if min(scores[rec], scores[winner], n_anchor if other else MIN_ANCHORS) < MIN_ANCHORS:
        return dict(row, Status="Hint", Evidence=mode, Confidence="Low", Reason="insufficient_anchors")
    # Do not name a lineage solely because the expected copy is absent.
    # A missing competitor in a higher polyploid limits specificity.
    complete = len(selected) == len(idx.genomes) - 1
    strong = (
        mode == "Quartet"
        and complete
        and strength >= CUTOFF.get(kind, math.inf)
        and min(scores[rec], scores[winner], n_anchor) >= MIN_ANCHORS
    )
    grade = "High" if strong else "Moderate" if complete else "Low"
    return dict(
        row,
        Status="Candidate",
        Donor=winner,
        Direction=f"{winner}_to_{rec}",
        Evidence=mode,
        Confidence=grade,
        Support=round(strength, 5),
        _resident=selected[rec],
        Reason=NA if complete else "other_reference_missing",
        _anchor=selected[winner],
    )


def analyze(
    families, genomes, target, roles, pair_cut=50, gd_cut=50, kind="unknown", links=(), positions=None
):
    idx = positions or Positions(families, genomes, target, roles, links)
    gb = genomes[target]
    order = {row[0]: i for i, row in enumerate(gb.lens)}
    rows = []
    for g in sorted(
        gb.genes, key=lambda x: (order.get(gb.genes[x][0], len(order)), gb.genes[x][0], gb.ranks[x])
    ):
        fid = idx.owner.get(g)
        c, lo, hi = gb.genes[g][:3]
        row = dict(Gene=g, Chr=c, Start=int(lo), End=int(hi), Family=fid or NA, Status="No_tree")
        if c not in order:
            row.update(Status="Unresolved" if fid is not None else "No_tree", Reason="unplaced")
        elif fid is not None:
            row.update(assess_gene(g, families[fid], idx, pair_cut, gd_cut, kind))
        rows.append(row)
    return rows


def write_table(rows, path):
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=FIELDS + EXTRA,
            restval=NA,
            extrasaction="ignore",
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)

    LOG.info("Panel: %d target genes, %s", len(rows), Counter(r.get("Pattern", NA) for r in rows))


EXTRA = """Chain_ID Chain_size Chain_span Chain_max_gap Chain_role Quartet Pair_evidence
Event_direction Source N_votes Winner Sequence Donor_sites Resident_sites Max_donor_run""".split()


def plot(rows, raw, genomes, target, output, size=None):
    """One panel per reference. Every coloured marker comes from a raw pair."""
    import matplotlib.pyplot as plt

    def layout(genome):
        centres, ends, coords = [], [0], {}
        for c, n, *_ in genome.lens:
            n = int(float(n))
            centres.append((ends[-1] + n / 2, c))
            ends.append(ends[-1] + n)
        offsets = {c: x for (_, c), x in zip(centres, ends)}
        for g, (c, *_) in genome.genes.items():
            if c in offsets:
                coords[g] = offsets[c] + genome.ranks[g] + 0.5
        return coords, centres, ends

    x, ticks, boundaries = layout(genomes[target])

    fig, axes = plt.subplots(
        len(raw) + 1,
        1,
        figsize=(13, 3.3 * len(raw) + 2),
        sharex=True,
        gridspec_kw={"height_ratios": [1] * len(raw) + [0.32]},
    )
    track = axes[-1]
    for ax, ref in zip(axes[:-1], sorted(raw)):
        y, labels, edges = layout(genomes[ref])
        for c in boundaries:
            ax.axvline(c, lw=0.4, color="#d7e0e6")
        for c in edges:
            ax.axhline(c, lw=0.4, color="#d7e0e6")
        for colour, style in DOT_STYLES.items():
            pairs = [k.split(":", 1) for k, v in raw[ref].items() if v == colour]
            pairs = [(a, b) for a, b in pairs if a in y and b in x]
            if pairs:
                ax.scatter(
                    [x[b] for a, b in pairs],
                    [y[a] for a, b in pairs],
                    c=colour,
                    # scatter uses area in points squared.
                    s=(size or 1.8) * style.diameter_scale ** 2,
                    alpha=style.alpha,
                    zorder=style.zorder,
                    lw=0,
                )
        y_fontsize = max(5.5, min(8.5, 115.0 / max(len(labels), 1)))
        ax.set_yticks([v for v, c in labels], [c for v, c in labels], fontsize=y_fontsize)
        ax.set_ylabel(ref, weight="bold", fontsize=10, labelpad=8)
        ax.set_ylim(edges[-1], 0)
        ax.set_xlim(0, boundaries[-1])
        ax.tick_params(length=0, pad=6)
        ax.spines[["top", "right", "left", "bottom"]].set_visible(False)

    for i, (start, end) in enumerate(zip(boundaries, boundaries[1:])):
        if not i % 2:
            track.axvspan(start, end, color="#eef3f6", lw=0)
    lanes = ["Undirected", "Replacement", "Crossed", "Singleton", "Hint"]
    for i, label in enumerate(lanes):
        track.axhline(i, color="#e6ecf0", lw=0.5, zorder=0)
        xs = [x[r["Gene"]] for r in rows if r.get("Pattern") == label and r["Gene"] in x]
        track.scatter(
            xs,
            [i] * len(xs),
            marker="|",
            color=["#7a8592", "#007461", "#7739a1", "#334561", "#a0a0a0"][i],
            s=64,
            zorder=2,
        )
    track.set_yticks(range(len(lanes)), lanes, fontsize=8)
    track.set_ylim(-0.6, len(lanes) - 0.4)
    x_fontsize = max(6.5, min(8.5, 190.0 / max(len(ticks), 1)))
    track.set_xticks(
        [v for v, c in ticks],
        [c for v, c in ticks],
        rotation=60,
        ha="right",
        rotation_mode="anchor",
        fontsize=x_fontsize,
    )
    track.tick_params(length=0, pad=6)
    track.spines[["top", "right", "left", "bottom"]].set_visible(False)
    track.set_xlabel(f"{target}    /    target gene order", labelpad=8)
    handles = [
        dot_legend_handle("red", "Speciation"),
        dot_legend_handle("blue", "Duplication"),
    ]
    fig.legend(
        handles=handles,
        ncol=len(handles),
        frameon=False,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.995),
        fontsize=9.5,
    )
    fig.tight_layout(rect=(0, 0.02, 1, 0.945), h_pad=1.4)
    from phylotracer.figure_io import save_matplotlib_figure

    save_matplotlib_figure(fig, output, dpi=300, bbox_inches="tight", pad_inches=0.12)
    plt.close(fig)


def _count_projected_pairs(raw, roles, genomes, target):
    mapped = 0
    projected = 0
    ambiguous_proj = 0
    gb = genomes[target].genes
    for ref, pairs in raw.items():
        mapped += len(pairs)
        ga = genomes[ref].genes
        ref_roles = roles[ref]
        for key in pairs:
            a, b = key.split(":", 1)
            role = ref_roles.get((ga[a][0], gb[b][0]))
            if role in ("primary", "homeologous"):
                projected += 1
            elif role == "ambiguous":
                ambiguous_proj += 1
    return mapped, projected, ambiguous_proj


def run_panel(args, entries, links=()):
    from phylotracer import read_phylo_tree

    target = args.species_b
    try:
        genomes = read_panel(args.reference_panel, target)
        refs = sorted(genomes)
        genomes[target] = Genome.read(args.species_b_gff, args.species_b_lens)
    except OSError as exc:
        raise InputError(str(exc)) from exc
    if not set(genomes).issubset(read_phylo_tree(args.input_sps_tree).get_leaf_names()):
        raise InputError("The target and panel references must occur in the species tree")
    species = read_gene_to_species(args.input_imap, warn_repeats=False)
    seen = set()
    for p, genome in genomes.items():
        if (
            not any(species.get(g) == p for g in genome.genes)
            or any(species.get(g, p) != p or ":" in g for g in genome.genes)
            or not seen.isdisjoint(genome.genes)
        ):
            raise InputError(f"Check unique gene IDs and species mapping for {p}")
        seen.update(genome.genes)
    settings = dict(pair_cut=args.pair_support, gd_cut=args.gd_support, kind=args.evidence_support)
    support_scale = getattr(args, "panel_support_scale", "auto")
    families = load_families(entries, species, target, refs, support_scale=support_scale, **settings)
    roles, raw = projections(families, genomes, target, args.min_shared_pairs)
    raw_tree_pairs = sum(len(f.raw) for f in families.values())
    mapped_pairs, projected_pairs, ambiguous_proj_pairs = _count_projected_pairs(raw, roles, genomes, target)
    LOG.info(
        "Panel pairs: raw_in_trees=%d, gff_mapped=%d, projected=%d (ambiguous_projection=%d).",
        raw_tree_pairs, mapped_pairs, projected_pairs, ambiguous_proj_pairs,
    )

    from phylotracer.haplofinder_patterns import classify

    if args.evidence_support == "unknown":
        LOG.warning("Support type unspecified. Isolated signals remain hints.")
    rows = classify(
        families,
        genomes,
        target,
        roles,
        raw,
        links=links,
        minimum=args.min_conv_run,
        min_pairs=args.min_conv_pairs,
        alignments=args.panel_alignments,
        **settings,
    )
    event_ids = defaultdict(set)
    for r in rows:
        eid = r.get("Event_ID", NA)
        pat = r.get("Pattern", NA)
        if eid != NA and pat != NA:
            event_ids[pat].add(eid)
    event_summary = {pat: len(eids) for pat, eids in sorted(event_ids.items())}
    total_events = sum(event_summary.values())
    if not families:
        LOG.info("Panel outcome: 0 eligible target families contain %s; all target genes are No_tree.", target)
    elif raw_tree_pairs == 0:
        if args.gd_support > 0 or args.pair_support > 0:
            LOG.info(
                "Panel outcome: 0 raw pairs met support thresholds (gd_support=%g, pair_support=%g) "
                "despite usable support labels (valid low support or no qualifying reference-target splits).",
                args.gd_support, args.pair_support,
            )
        else:
            LOG.info(
                "Panel outcome: 0 qualifying reference-target raw pairs were extracted with both support thresholds at 0."
            )
    elif mapped_pairs == 0:
        LOG.info(
            "Panel outcome: %d raw pairs in trees, but 0 mapped to genes in the reference/target GFF files "
            "(no projectable genes).",
            raw_tree_pairs,
        )
    elif projected_pairs == 0:
        LOG.info(
            "Panel outcome: %d GFF-mapped pairs found, but 0 fell on confident primary/homeologous chromosome "
            "projections (ambiguous_projection=%d; check --min_shared_pairs and lens/GFF chromosomes).",
            mapped_pairs, ambiguous_proj_pairs,
        )
    elif total_events == 0:
        LOG.info(
            "Panel outcome: %d projected pairs across %d target families yielded 0 called events "
            "(genuine zero-event result).",
            projected_pairs, len(families),
        )
    else:
        LOG.info("Panel events (distinct Event_ID by Pattern): total=%d, %s.", total_events, event_summary)
    out = Path(args.output_dir or ".")
    out.mkdir(parents=True, exist_ok=True)
    write_table(rows, out / "haplofinder_output.tsv")
    plot(rows, raw, genomes, target, out / "haplofinder_pairs_dotplot", args.size * 3600)
