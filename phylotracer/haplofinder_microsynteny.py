#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""HaploFinder microsynteny plot: one region of the hybrid (species_b) against one or two parents.

Tracks, top to bottom: parent 1 (species_a), the hybrid region, and optionally parent 2. Genes
are grey boxes at their positions in the gene position table. A link joins a hybrid gene and a
parent gene that HaploFinder paired from the gene trees, in the pair's raw gene-tree colour
(``Raw_pair_color`` of ``haplofinder_output.tsv``): red = speciation (orthologous) pair, blue =
pair across the two child copies of a gene duplication (paralogous). These are the pairs the
dotplot draws; the dotplot colours them by chromosome-pair projection (``Pair_color``), which
paints a whole chromosome pair one colour, so the raw colour is used here. Pairs of any other
colour are not drawn.

Parent region, unless given by the user: take the hybrid genes in the region and their red/blue
partners in the parent, choose the parent chromosome with the most partner genes, split the pairs
on it into collinear chains with ``HaploFinder.collinear_chains`` (consecutive pairs at most
``CONV_MAX_GAP_GENES`` genes apart on both genomes, the rule of the conversion-zone scan), and
take the span of the parent genes of the longest chain. No external synteny input is used.
"""

import logging
import os
import re
from collections import Counter, defaultdict
from typing import Dict, List, Optional, Tuple

import matplotlib
import numpy as np
from matplotlib.collections import LineCollection, PatchCollection
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

from phylotracer.HaploFinder import (
    CONV_MAX_GAP_GENES,
    _gene_ranks,
    collinear_chains,
    read_gff,
    read_haplofinder_pairs,
)
from phylotracer.input_checks import InputError

logger = logging.getLogger(__name__)

LINK_COLOURS = {"red": "#d7191c", "blue": "#2c7bb6"}
LINK_LABELS = {
    "red": "orthologous pair (speciation)",
    "blue": "paralogous pair (gene duplication)",
}
GENE_COLOUR = "#7f7f7f"
#: Above this many genes on a track, boxes and links overlap (a warning is logged).
DENSE_TRACK_GENES = 200

_UNITS = {"": 1, "bp": 1, "k": 1e3, "kb": 1e3, "m": 1e6, "mb": 1e6}
_REGION = re.compile(
    r"^(?P<chrom>.+):(?P<start>\d[\d,]*(?:\.\d+)?)(?P<s_unit>[A-Za-z]*)"
    r"-(?P<end>\d[\d,]*(?:\.\d+)?)(?P<e_unit>[A-Za-z]*)$"
)


def parse_region(text: str) -> Tuple[str, int, int]:
    """Parse ``CHR:START-END`` into (chromosome, start, end) in bp (1-based, inclusive).

    START and END are bp, or carry a k/kb/M/Mb suffix (any case); a suffix written only after
    END applies to both numbers: ``chr05:0.54-1.2Mb`` = ``chr05:540000-1200000``.
    """
    match = _REGION.match(str(text).strip())
    if not match:
        raise ValueError(
            f"{text!r} is not CHR:START-END (for example chr05:540000-1200000 or chr05:0.54-1.2Mb)"
        )
    s_unit, e_unit = match["s_unit"].lower(), match["e_unit"].lower()
    for unit in (s_unit, e_unit):
        if unit not in _UNITS:
            raise ValueError(f"{text!r}: unknown unit {unit!r} (use bp, k, kb, M or Mb)")
    s_unit = s_unit or e_unit
    start = int(round(float(match["start"].replace(",", "")) * _UNITS[s_unit]))
    end = int(round(float(match["end"].replace(",", "")) * _UNITS[e_unit]))
    if start >= end:
        raise ValueError(f"{text!r}: START ({start} bp) must be smaller than END ({end} bp)")
    return match["chrom"], start, end


def _gene_table(dict_gff: dict) -> Dict[str, Tuple[str, int, int]]:
    """gene -> (chromosome, start, end); genes without integer coordinates are left out."""
    table = {}
    for gene, info in dict_gff.items():
        try:
            table[gene] = (info[0], int(info[1]), int(info[2]))
        except (TypeError, ValueError, IndexError):
            continue
    return table


def genes_in_region(table: dict, chrom: str, start: int, end: int) -> List[str]:
    """Genes lying entirely inside chrom:start-end, in position order."""
    rows = sorted(
        (s, e, gene) for gene, (c, s, e) in table.items()
        if c == chrom and s >= start and e <= end
    )
    return [gene for _, _, gene in rows]


def check_region(option: str, text: str, gff_path: str, species: str) -> Tuple[str, int, int]:
    """Parse a region option and check that its chromosome is in the gene table."""
    try:
        chrom, start, end = parse_region(text)
    except ValueError as exc:
        raise InputError(f"{option} {exc}") from None
    _, dict_gff = read_gff(gff_path)
    chromosomes = {info[0] for info in dict_gff.values() if info}
    if chrom not in chromosomes:
        shown = ", ".join(sorted(chromosomes)[:10])
        raise InputError(
            f"{option} {text}: chromosome {chrom!r} is not in the {species} gene table {gff_path} "
            f"(its chromosomes include {shown})"
        )
    return chrom, start, end


def species_in_imap(imap_path: str) -> set:
    """Species names (second column) of a gene-to-species map."""
    names = set()
    with open(imap_path, encoding="utf-8") as handle:
        for line in handle:
            parts = line.strip().split()
            if len(parts) >= 2 and not parts[0].startswith("#"):
                names.add(parts[1])
    return names


def link_pairs(pair_lines: list, parent_table: dict, hybrid_table: dict) -> Dict[Tuple[str, str], str]:
    """(parent gene, hybrid gene) -> 'red'/'blue' from HaploFinder pair lines (parent first).

    The colour is the one ``read_haplofinder_pairs`` gives the pair, i.e. the colour the dotplot
    starts from (the last line wins if a pair occurs twice).
    """
    colours = read_haplofinder_pairs(pair_lines)
    pairs = {}
    for line in pair_lines:
        parts = line.strip().split("\t")
        if len(parts) < 3:
            continue
        parent_gene, hybrid_gene = parts[0], parts[1]
        colour = colours.get(f"{parent_gene}:{hybrid_gene}")
        if colour in LINK_COLOURS and parent_gene in parent_table and hybrid_gene in hybrid_table:
            pairs[(parent_gene, hybrid_gene)] = colour
    return pairs


def _natural_key(name: str):
    return [int(p) if p.isdigit() else p for p in re.split(r"(\d+)", name)]


def choose_parent_region(
    region_genes: List[str],
    pairs: Dict[Tuple[str, str], str],
    parent_dict_gff: dict,
    hybrid_dict_gff: dict,
    max_gap: int = CONV_MAX_GAP_GENES,
) -> Optional[Tuple[str, int, int, str]]:
    """Parent region for the hybrid genes ``region_genes``: (chromosome, start, end, how).

    The parent chromosome with the most partner genes (ties: first in natural chromosome order);
    on it the longest collinear chain of the region's pairs (most distinct parent genes, then most
    pairs, then first in parent order); the region spans that chain's parent genes. None when no
    gene of the region has a partner.
    """
    parent_table = _gene_table(parent_dict_gff)
    region_set = set(region_genes)
    partners = sorted(
        (pg, hg) for (pg, hg) in pairs if hg in region_set and pg in parent_table
    )
    if not partners:
        return None
    genes_by_chr = defaultdict(set)
    for pg, _ in partners:
        genes_by_chr[parent_table[pg][0]].add(pg)
    chrom = max(sorted(genes_by_chr, key=_natural_key), key=lambda c: len(genes_by_chr[c]))
    on_chr = [(pg, hg) for pg, hg in partners if parent_table[pg][0] == chrom]
    ranks_p = _gene_ranks(parent_dict_gff)
    ranks_h = _gene_ranks(hybrid_dict_gff)
    points = [(ranks_p[pg], ranks_h[hg]) for pg, hg in on_chr]
    chains = collinear_chains(points, max_gap)
    best = max(chains, key=lambda chain: (len({on_chr[i][0] for i in chain}), len(chain)))
    chain_genes = {on_chr[i][0] for i in best}
    start = min(parent_table[g][1] for g in chain_genes)
    end = max(parent_table[g][2] for g in chain_genes)
    n_partner_genes = len({pg for pg, _ in partners})
    how = (
        f"auto: {chrom} has {len(genes_by_chr[chrom])} of {n_partner_genes} partner genes; "
        f"longest collinear chain {len(chain_genes)} genes (max gap {max_gap} genes)"
    )
    return chrom, start, end, how


def _orientation(links: List[Tuple[float, float]]) -> str:
    """'reversed' if parent positions fall as hybrid positions rise, else 'forward'."""
    if len(links) < 2:
        return "forward"
    x = np.array([a for a, _ in links], dtype=float)
    y = np.array([b for _, b in links], dtype=float)
    if x.std() == 0 or y.std() == 0:
        return "forward"
    return "reversed" if np.corrcoef(x, y)[0, 1] < 0 else "forward"


def _format_mb(start: int, end: int, reverse: bool) -> str:
    span = end - start
    digits = 2 if span >= 100_000 else 3 if span >= 10_000 else 4
    a, b = f"{start / 1e6:.{digits}f}", f"{end / 1e6:.{digits}f}"
    return f"{b}-{a} Mb" if reverse else f"{a}-{b} Mb"


def build_figure(tracks: List[dict], links: List[dict]) -> Figure:
    """Draw the tracks (top to bottom) and links; return the figure.

    track: name, chrom, start, end, reverse, genes [(gene, start, end)]
    link: top / bottom track index, top_gene / bottom_gene, colour
    Artists carry gids: ``track_<i>``, ``genes_<i>``, ``label_name_<i>``, ``label_region_<i>``,
    ``links_<top>_<bottom>_<colour>``.
    """
    n = len(tracks)
    fig = Figure(figsize=(7.0, 0.9 * n))
    ax = fig.add_axes([0.25, 0.0, 0.72, 1.0])
    ax.set_xlim(0, 1)
    ax.set_ylim(-0.25, n - 0.75)
    ax.set_axis_off()
    box_h = 0.14
    min_w = 0.0015
    xpos = []
    for i, tr in enumerate(tracks):
        y = n - 1 - i
        span = float(tr["end"] - tr["start"])

        def to_x(pos, tr=tr, span=span):
            x = (pos - tr["start"]) / span
            return 1.0 - x if tr["reverse"] else x

        centres = {}
        boxes = []
        for gene, s, e in tr["genes"]:
            x0, x1 = sorted((to_x(s), to_x(e)))
            mid = (x0 + x1) / 2
            w = max(x1 - x0, min_w)
            centres[gene] = mid
            boxes.append(Rectangle((mid - w / 2, y - box_h / 2), w, box_h))
        xpos.append(centres)
        ax.add_line(Line2D([0, 1], [y, y], color="#bdbdbd", linewidth=0.8, zorder=1, gid=f"track_{i}"))
        genes = PatchCollection(boxes, facecolor=GENE_COLOUR, edgecolor="none", zorder=3, gid=f"genes_{i}")
        ax.add_collection(genes)
        ax.text(-0.02, y + 0.04, tr["name"].replace("_", " "), style="italic", fontsize=10,
                ha="right", va="bottom", gid=f"label_name_{i}")
        ax.text(-0.02, y - 0.04, f"{tr['chrom']}: {_format_mb(tr['start'], tr['end'], tr['reverse'])}",
                fontsize=8, ha="right", va="top", gid=f"label_region_{i}")
        if len(tr["genes"]) > DENSE_TRACK_GENES:
            logger.warning(
                "Microsynteny: %d genes on the %s track; gene boxes and links overlap above about %d "
                "genes. A smaller region reads better.", len(tr["genes"]), tr["name"], DENSE_TRACK_GENES,
            )
    width = 0.5 if len(links) <= DENSE_TRACK_GENES else 0.25
    segments = defaultdict(list)
    for link in links:
        top, bottom = link["top"], link["bottom"]
        y_top, y_bottom = n - 1 - top, n - 1 - bottom
        segments[(top, bottom, link["colour"])].append([
            (xpos[top][link["top_gene"]], y_top - box_h / 2),
            (xpos[bottom][link["bottom_gene"]], y_bottom + box_h / 2),
        ])
    for (top, bottom, colour), segs in sorted(segments.items()):
        ax.add_collection(LineCollection(
            segs, colors=LINK_COLOURS[colour], linewidths=width, alpha=0.75, zorder=2,
            gid=f"links_{top}_{bottom}_{colour}",
        ))
    handles = [Line2D([], [], color=LINK_COLOURS[c], linewidth=1.5, label=LINK_LABELS[c]) for c in ("red", "blue")]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=2, frameon=False, fontsize=8)
    return fig


def precheck(region: str, hybrid: str, hybrid_gff: str, parents: List[dict]):
    """Check the region options before the gene trees are read.

    Returns (chromosome, start, end, hybrid gene dict, genes in the region). Raises InputError
    for a malformed region, a chromosome not in the gene table or a region without genes.
    """
    chrom, start, end = check_region("--micro_region", region, hybrid_gff, hybrid)
    _, hybrid_dict = read_gff(hybrid_gff)
    region_genes = genes_in_region(_gene_table(hybrid_dict), chrom, start, end)
    if not region_genes:
        raise InputError(f"--micro_region {region}: no {hybrid} gene lies entirely inside the region")
    for k, parent in enumerate(parents):
        if parent.get("region"):
            option = "--micro_parent_region" if k == 0 else "--micro_parent2_region"
            check_region(option, parent["region"], parent["gff"], parent["name"])
    return chrom, start, end, hybrid_dict, region_genes


def _safe(name: str) -> str:
    return re.sub(r"[^\w.-]", "_", name)


def microsynteny_main(
    region: str,
    hybrid: str,
    hybrid_gff: str,
    parents: List[dict],
    output_dir: str = ".",
    max_gap: int = CONV_MAX_GAP_GENES,
) -> Tuple[str, str]:
    """Write ``microsynteny_<chr>_<start>_<end>.pdf`` and ``.tsv``; return their paths.

    ``parents``: one or two dicts with ``name``, ``gff``, ``pair_lines`` (HaploFinder pair lines
    with the parent gene first and the hybrid gene second) and ``region`` (``CHR:START-END`` or
    None for the automatic choice). The first parent is drawn above the hybrid, the second below.
    """
    chrom, start, end, hybrid_dict, region_genes = precheck(region, hybrid, hybrid_gff, parents)
    hybrid_table = _gene_table(hybrid_dict)
    region_set = set(region_genes)

    parent_tracks, parent_links = [], []
    for k, parent in enumerate(parents):
        option = "--micro_parent_region" if k == 0 else "--micro_parent2_region"
        _, parent_dict = read_gff(parent["gff"])
        parent_table = _gene_table(parent_dict)
        pairs = link_pairs(parent["pair_lines"], parent_table, hybrid_table)
        if parent.get("region"):
            p_chrom, p_start, p_end = check_region(option, parent["region"], parent["gff"], parent["name"])
            how = "user"
        else:
            chosen = choose_parent_region(region_genes, pairs, parent_dict, hybrid_dict, max_gap)
            if chosen is None:
                raise InputError(
                    f"--micro_region {region}: none of its {len(region_genes)} {hybrid} genes has a red or "
                    f"blue pair with {parent['name']} in the gene trees; choose another region or give {option}"
                )
            p_chrom, p_start, p_end, how = chosen
        p_genes = genes_in_region(parent_table, p_chrom, p_start, p_end)
        p_set = set(p_genes)
        links = sorted(
            (hg, pg, colour) for (pg, hg), colour in pairs.items() if hg in region_set and pg in p_set
        )
        if not links:
            logger.warning("Microsynteny: no red or blue link between the %s region and %s %s:%d-%d",
                           hybrid, parent["name"], p_chrom, p_start, p_end)
        mids_h = {g: sum(hybrid_table[g][1:]) / 2 for g in region_genes}
        mids_p = {g: sum(parent_table[g][1:]) / 2 for g in p_genes}
        orientation = _orientation([(mids_h[hg], mids_p[pg]) for hg, pg, _ in links])
        parent_tracks.append(dict(
            name=parent["name"], chrom=p_chrom, start=p_start, end=p_end, reverse=orientation == "reversed",
            genes=[(g,) + parent_table[g][1:] for g in p_genes], how=how, orientation=orientation,
            table=parent_table,
        ))
        parent_links.append(links)
        counts = Counter(c for _, _, c in links)
        logger.info("Microsynteny %s region %s:%d-%d (%s): %d genes, links red=%d blue=%d",
                    parent["name"], p_chrom, p_start, p_end, how, len(p_genes), counts["red"], counts["blue"])

    hybrid_track = dict(name=hybrid, chrom=chrom, start=start, end=end, reverse=False,
                        genes=[(g,) + hybrid_table[g][1:] for g in region_genes], how="user",
                        orientation="forward")
    tracks = [parent_tracks[0], hybrid_track] + parent_tracks[1:]
    links = [dict(top=0, bottom=1, top_gene=pg, bottom_gene=hg, colour=c) for hg, pg, c in parent_links[0]]
    if len(parents) > 1:
        links += [dict(top=1, bottom=2, top_gene=hg, bottom_gene=pg, colour=c) for hg, pg, c in parent_links[1]]

    stem = os.path.join(output_dir, f"microsynteny_{_safe(chrom)}_{start}_{end}")
    fig = build_figure(tracks, links)
    with matplotlib.rc_context({"pdf.fonttype": 42}):
        # tight bounding box: long chromosome names in the labels stay on the page
        fig.savefig(stem + ".pdf", metadata={"CreationDate": None}, bbox_inches="tight", pad_inches=0.05)

    with open(stem + ".tsv", "w", encoding="utf-8") as fh:
        fh.write("# HaploFinder microsynteny: every link drawn in " + os.path.basename(stem) + ".pdf\n")
        fh.write("# colour = raw gene-tree pair colour (Raw_pair_color of haplofinder_output.tsv): "
                 "red = speciation (orthologous) pair, blue = pair across a gene duplication (paralogous)\n")
        fh.write("# region\ttrack\tspecies\tchromosome\tstart\tend\tn_genes\torientation\tchosen_by\n")
        roles = ["parent1", "hybrid"] + (["parent2"] if len(parents) > 1 else [])
        for role, tr in zip(roles, tracks):
            fh.write(f"# region\t{role}\t{tr['name']}\t{tr['chrom']}\t{tr['start']}\t{tr['end']}\t"
                     f"{len(tr['genes'])}\t{tr['orientation']}\t{tr['how']}\n")
        fh.write("hybrid_gene\thybrid_chr\thybrid_start\thybrid_end\tparent\tparent_gene\t"
                 "parent_chr\tparent_start\tparent_end\tcolour\n")
        for tr, plinks in zip(parent_tracks, parent_links):
            for hg, pg, colour in plinks:
                hc, hs, he = hybrid_table[hg]
                pc, ps, pe = tr["table"][pg]
                fh.write(f"{hg}\t{hc}\t{hs}\t{he}\t{tr['name']}\t{pg}\t{pc}\t{ps}\t{pe}\t{colour}\n")
    logger.info("Wrote %s.pdf and %s.tsv", stem, stem)
    return stem + ".pdf", stem + ".tsv"
