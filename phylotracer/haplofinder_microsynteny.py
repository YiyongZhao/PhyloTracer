#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""HaploFinder microsynteny plot: one region of the hybrid (species_b) against one or two parents.

Tracks, top to bottom: parent 1 (species_a), the hybrid region, and optionally parent 2. Genes
are outlined boxes coloured by the strand as drawn, at their positions in the gene position table
(``--micro_scale bp``) or in equal-width columns shared by all tracks and aligned on the hybrid
(``gene``, ``gene_columns``). Links are filled ribbons between the two gene boxes
(manuscript Methods: "gene pairs from the same or opposite child clades of duplication nodes"):

* grey  = syntenic gene pair from the ``--micro_synteny`` file(s) (complete synteny of the shown
  regions as far as the file has it), drawn underneath;
* red   = GD ortholog;
* blue  = GD paralog.

Per-pair rule (``classify_gd_pairs``), for a parent gene p and a hybrid gene h of one gene tree, with
L = their lowest common ancestor and a *qualifying GD* = a duplication node found by HaploFinder's
``collect_duplication_nodes_legacy`` (node and both children supported at ``--gd_support``) whose two
children BOTH contain the hybrid and whose species all lie in the species-tree clade of the LCA of the
hybrid and the target parents (species_a, ``--micro_parent2`` and ``--parental_sps`` if given), i.e. a GD
that maps at or below that species-tree node. Older duplications shared with species outside that clade
(for example earlier whole-genome duplications) do not qualify, so red/blue show the hybrid's own
polyploidy GD:

* blue if L is a qualifying GD (p and h in opposite child clades of it);
* red if L is a speciation node supported at ``--pair_support`` that lies below a qualifying GD
  (p and h in the same child clade of it);
* otherwise no colour: L is a duplication without the hybrid on both sides (for example a
  parent-lineage duplication), an older duplication outside the parents' clade, an unsupported node,
  or a speciation node outside every qualifying GD (for example a 1:1 family). Such pairs are grey if the synteny file pairs them.

Nested GDs need no special rule: every pair is decided at its own LCA, so a parent-lineage
duplication inside the subgenome GD leaves the subgenome links of the outer GD intact. A pair
that is coloured in more than one gene tree takes the majority colour over those trees; a tie
leaves it uncoloured (independent of the order of ``--input_GF_list``); such conflicts are counted
in the TSV summary.

Parent region, unless given by the user: the region's hybrid genes and their partners in the
parent (syntenic partners when a synteny file pairs any of them with this parent, otherwise the
red/blue GD partners), the parent chromosome with the most partner genes, the longest collinear
chain of those pairs (``HaploFinder.collinear_chains``, at most ``CONV_MAX_GAP_GENES`` genes
between consecutive pairs on both genomes), and the span of that chain's parent genes.
"""

import logging
import os
import re
from bisect import bisect_left
from collections import Counter, defaultdict
from typing import Dict, List, Optional, Tuple

import matplotlib
import numpy as np
from matplotlib.collections import PatchCollection, PolyCollection
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

from phylotracer import (
    SpeciesTreeLookup,
    annotate_gene_tree,
    gene_id_transfer,
    get_species_set,
    read_and_return_dict,
    read_phylo_tree,
    rename_input_tre,
)
from phylotracer.HaploFinder import (
    CONV_MAX_GAP_GENES,
    _build_tree_species_cache,
    _gene_ranks,
    _supported,
    collect_duplication_nodes_legacy,
    collinear_chains,
    eligible_haplo_tree,
    infer_support_scale,
    read_gff,
    resolve_polytomy_marking_new_nodes,
)
from phylotracer.input_checks import InputError, check_readable_file
from phylotracer.Ortho_Retriever import _iter_synteny_pairs

logger = logging.getLogger(__name__)

LINK_COLOURS = {"grey": "#bdbdbd", "red": "#d7191c", "blue": "#2c7bb6"}
LINK_LABELS = {
    "grey": "syntenic pair",
    "red": "GD ortholog (same child clade)",
    "blue": "GD paralog (opposite child clades)",
}
LINK_ALPHA = {"grey": 0.7, "red": 0.75, "blue": 0.75}
GENE_COLOUR = "#7f7f7f"
#: Gene box colours by strand in the gene position table (unknown strand: GENE_COLOUR).
STRAND_COLOURS = {"+": "#4d4d4d", "-": "#a6a6a6"}
STRAND_LABELS = {"+": "gene, + strand", "-": "gene, \u2212 strand"}
#: Strand colours give the direction as drawn: on a reversed track (drawn right to left) + and - swap,
#: and the legend says so when a track is reversed.
STRAND_LABELS_REVERSED = {"+": "gene \u2192 (+ strand; \u2212 on reversed track)",
                          "-": "gene \u2190 (\u2212 strand; + on reversed track)"}
#: Gene box outline: colour, width (pt); boxes narrower than the third value (pt) get none, so that
#: very dense tracks keep their strand colours.
GENE_EDGE = ("#404040", 0.3, 1.0)
MIN_BOX_WIDTH = 0.0015  # bp scale: narrowest gene box, in track widths
SLOT_FILL = 0.7  # gene scale: fraction of a column filled by a gene box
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


def check_region(option: str, text: str, gff_path: str, species: str,
                 _dict_gff: Optional[dict] = None) -> Tuple[str, int, int]:
    """Parse a region option and check that its chromosome is in the gene table."""
    try:
        chrom, start, end = parse_region(text)
    except ValueError as exc:
        raise InputError(f"{option} {exc}") from None
    dict_gff = _dict_gff if _dict_gff is not None else read_gff(gff_path)[1]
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
    with open(imap_path, encoding="utf-8-sig") as handle:
        for line in handle:
            parts = line.strip().split()
            if len(parts) >= 2 and not parts[0].startswith("#"):
                names.add(parts[1])
    return names


def qualifying_gd_nodes(tree, parent_code: str, hybrid_code: str, gd_support: float, clade=None,
                        _tree_cache: Optional[dict] = None, _scale: Optional[float] = None) -> list:
    """Supported duplication nodes holding the parent whose two children both contain the hybrid and,
    with ``clade`` (set of species codes), whose species all lie in that species-tree clade."""
    dups = collect_duplication_nodes_legacy(
        tree, parent_code, hybrid_code, support_value=gd_support,
        _tree_cache=_tree_cache, _scale=_scale,
    )
    if _tree_cache is not None:
        prefix_sp = _tree_cache["prefix_sp"]
        return [
            node for node in dups
            if all(hybrid_code in prefix_sp[child] for child in node.children)
            and (clade is None or prefix_sp[node] <= clade)
        ]
    return [
        node for node in dups
        if all(hybrid_code in get_species_set(child) for child in node.get_children())
        and (clade is None or get_species_set(node) <= clade)
    ]


def classify_gd_pairs(tree, parent_code: str, hybrid_code: str, gd_support: float,
                      pair_support: float, clade=None) -> Dict[Tuple[str, str], str]:
    """(parent leaf, hybrid leaf) -> 'red' / 'blue' by the per-pair LCA rule (module docstring).

    ``tree``: renamed, annotated gene tree (as in ``process_gd_result``). Pairs without colour are
    left out. Each pair is decided at its LCA node, i.e. at the node where the two genes fall into
    different children.
    """
    scale = infer_support_scale(tree)
    tree_cache = _build_tree_species_cache(tree, parent_code, hybrid_code)
    qualifying = {
        id(node) for node in qualifying_gd_nodes(
            tree, parent_code, hybrid_code, gd_support, clade,
            _tree_cache=tree_cache, _scale=scale,
        )
    }
    if tree_cache is not None:
        duplications = {id(node) for node, is_dup in tree_cache["events_bfs"] if is_dup}
    else:
        duplications = set()
        for event in tree.get_descendant_evol_events():
            if event.etype == "D":
                duplications.add(id(tree.get_common_ancestor(list(set(event.in_seqs) | set(event.out_seqs)))))
    below_gd = {}
    for node in tree.traverse("preorder"):
        below_gd[id(node)] = not node.is_root() and (below_gd[id(node.up)] or id(node.up) in qualifying)
    leaves = {}  # node -> (parent leaves, hybrid leaves)
    pairs = {}
    for node in tree.traverse("postorder"):
        if node.is_leaf():
            code = node.name.split("_")[0]
            leaves[id(node)] = ([node.name] if code == parent_code else [],
                                [node.name] if code == hybrid_code else [])
            continue
        children = [leaves[id(child)] for child in node.get_children()]
        leaves[id(node)] = ([p for ps, _ in children for p in ps], [h for _, hs in children for h in hs])
        if id(node) in qualifying:
            colour = "blue"
        elif id(node) not in duplications and below_gd[id(node)] and _supported(node, pair_support, scale):
            colour = "red"
        else:
            continue
        for i, (parent_leaves, _) in enumerate(children):
            for j, (_, hybrid_leaves) in enumerate(children):
                if i != j:
                    for p in parent_leaves:
                        for h in hybrid_leaves:
                            pairs[(p, h)] = colour
    return pairs


_LEAF_NAME = re.compile(r"[(,]\s*([^:(),;\s]+)")


def gd_link_pairs(gf: str, imap: str, sptree: str, parent: str, hybrid: str, gd_support: float,
                  pair_support: float = 50, hybrid_genes=None, target_parents=None, eligible_tree_ids=None):
    """Red/blue (parent gene, hybrid gene) pairs from all gene trees of ``gf``.

    Returns ``(pairs, conflicts)``: pairs = {(parent gene, hybrid gene): 'red' | 'blue'};
    conflicts = {pair: 'majority' | 'tie'} for pairs coloured differently in different trees (the
    majority colour is used; a tie leaves the pair out). The result does not depend on the order
    of the trees. Trees are read, resolved, renamed and reconciled as in ``process_gd_result``.
    With ``hybrid_genes``, only trees holding one of these genes are reconciled and only their
    pairs are returned. ``target_parents`` (default: ``[parent]``): parent species whose species-tree
    LCA with the hybrid bounds the qualifying GD nodes. Pass the structurally validated
    family IDs from process_gd_result to avoid reading and reporting rejected trees twice.
    Without that set, validate each candidate here.
    """
    gene2new, new2gene, _, taxa2voucher = gene_id_transfer(imap)
    parent_code, hybrid_code = taxa2voucher[parent], taxa2voucher[hybrid]
    renamed_sptree = rename_input_tre(read_phylo_tree(sptree), taxa2voucher)
    sp_lookup = SpeciesTreeLookup(renamed_sptree)
    codes = [taxa2voucher[s] for s in [hybrid] + list(target_parents or [parent])]
    clade = set(renamed_sptree.get_common_ancestor(codes).get_leaf_names())
    wanted = set(hybrid_genes) if hybrid_genes is not None else None
    votes: Dict[Tuple[str, str], Counter] = defaultdict(Counter)
    for tree_id, tree_path in read_and_return_dict(gf).items():
        if eligible_tree_ids is not None and tree_id not in eligible_tree_ids:
            continue
        if wanted is not None:
            with open(tree_path, encoding="utf-8") as handle:
                if not wanted & set(_LEAF_NAME.findall(handle.read())):
                    continue
        tree = read_phylo_tree(tree_path)
        if eligible_tree_ids is None and not eligible_haplo_tree(tree, tree_id, tree_path):
            continue
        resolve_polytomy_marking_new_nodes(tree)
        tree.sort_descendants()
        tree = rename_input_tre(tree, gene2new)
        if not {parent_code, hybrid_code} <= get_species_set(tree):
            continue
        annotate_gene_tree(tree, renamed_sptree, lookup=sp_lookup)
        for (p, h), colour in classify_gd_pairs(tree, parent_code, hybrid_code, gd_support, pair_support,
                                                      clade).items():
            key = (new2gene[p], new2gene[h])
            if wanted is None or key[1] in wanted:
                votes[key][colour] += 1
    pairs, conflicts = {}, {}
    for key, count in votes.items():
        if len(count) == 1:
            pairs[key] = next(iter(count))
        elif count["red"] == count["blue"]:
            conflicts[key] = "tie"
        else:
            pairs[key] = "red" if count["red"] > count["blue"] else "blue"
            conflicts[key] = "majority"
    if conflicts:
        n_tie = sum(v == "tie" for v in conflicts.values())
        logger.warning("Microsynteny %s: %d gene pairs are red in one gene tree and blue in another; majority "
                       "colour used, %d ties left uncoloured", parent, len(conflicts), n_tie)
    return pairs, conflicts


def read_synteny(paths) -> set:
    """Gene pairs of the ``--micro_synteny`` files (MCScanX .collinearity, JCVI .anchors, WGDI, two columns)."""
    pairs = set()
    for path in paths or []:
        check_readable_file(path, "--micro_synteny")
        for gene1, gene2, _ in _iter_synteny_pairs(path, option="--micro_synteny"):
            pairs.add((gene1, gene2))
    return pairs


def synteny_link_pairs(synteny: set, parent_table: dict, hybrid_table: dict) -> Dict[Tuple[str, str], str]:
    """(parent gene, hybrid gene) pairs of the synteny set, in either column order."""
    pairs = {}
    for g1, g2 in synteny:
        if g1 in parent_table and g2 in hybrid_table:
            pairs[(g1, g2)] = "grey"
        elif g2 in parent_table and g1 in hybrid_table:
            pairs[(g2, g1)] = "grey"
    return pairs


def _natural_key(name: str):
    return [int(p) if p.isdigit() else p for p in re.split(r"(\d+)", name)]


def choose_parent_region(
    region_genes: List[str],
    pairs: Dict[Tuple[str, str], str],
    parent_dict_gff: dict,
    hybrid_dict_gff: dict,
    max_gap: int = CONV_MAX_GAP_GENES,
    basis: str = "partner",
) -> Optional[Tuple[str, int, int, str]]:
    """Parent region for the hybrid genes ``region_genes``: (chromosome, start, end, how).

    ``pairs``: (parent gene, hybrid gene) keys (synteny or GD pairs; ``basis`` names them in ``how``).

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
        f"auto from {basis} pairs: {chrom} has {len(genes_by_chr[chrom])} of {n_partner_genes} partner genes; "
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


def anchor_chain(pairs) -> List[Tuple[int, int]]:
    """Longest chain of (i, j) index pairs rising strictly in both i and j: one-to-one, no crossings.

    Patience sorting over the pairs ordered by i, then by falling j (so a chain takes at most one pair
    per i); the same pairs always give the same chain.
    """
    points = sorted(set(pairs), key=lambda p: (p[0], -p[1]))
    tails, ends, back = [], [], []  # tails[k]: smallest j ending a chain of k + 1 pairs, ends[k]: its pair
    for n, (_, j) in enumerate(points):
        k = bisect_left(tails, j)
        back.append(ends[k - 1] if k else -1)
        if k == len(tails):
            tails.append(j)
            ends.append(n)
        else:
            tails[k], ends[k] = j, n
    chain, n = [], ends[-1] if ends else -1
    while n >= 0:
        chain.append(points[n])
        n = back[n]
    return chain[::-1]


def gene_columns(tracks: List[dict], links: List[dict], reference: int = 1) -> Tuple[List[Dict[str, int]], int]:
    """Gene scale: equal-width columns shared by all tracks; returns (gene -> column per track, columns).

    Genes are taken in drawn order (right to left on a ``reverse`` track). The ``reference`` track (the
    hybrid) has one column per gene. For each other track, the longest one-to-one chain of its links to
    the reference that do not cross (``anchor_chain``) puts each chained gene in its partner's column;
    the genes between two chained genes fill the reference columns between them in order, and those
    left over get new columns just before the next chained reference gene (after the last one at the
    end). New columns at the same place are shared by the tracks. Every gene keeps its own column, in
    drawn order; links off the chain are drawn slanted.
    """
    order = [[g for g, *_ in tr["genes"]][::-1 if tr["reverse"] else 1] for tr in tracks]
    rank = [{g: k for k, g in enumerate(genes)} for genes in order]
    n_ref = len(order[reference])
    places = {}  # track -> per gene in drawn order: (reference index, -1 = its column / k = k-th new column before it)
    for t in range(len(tracks)):
        if t == reference:
            continue
        pairs = set()
        for link in links:
            ends = {link["top"]: link["top_gene"], link["bottom"]: link["bottom_gene"]}
            if set(ends) == {t, reference}:
                pairs.add((rank[reference][ends[reference]], rank[t][ends[t]]))
        places[t], last_a, last_b = [], -1, -1
        for a, b in anchor_chain(pairs) + [(n_ref, len(order[t]))]:
            free = a - last_a - 1  # reference columns between the two chained genes
            places[t] += [(last_a + 1 + k, -1) if k < free else (a, k - free) for k in range(b - last_b - 1)]
            places[t].append((a, -1))
            last_a, last_b = a, b
        places[t].pop()  # the end marker
    new = [0] * (n_ref + 1)  # new columns before reference gene a (a = n_ref: after the last one)
    for where in places.values():
        for a, k in where:
            new[a] = max(new[a], k + 1)
    ref_col = list(np.cumsum(new) + np.arange(n_ref + 1))
    columns = [None] * len(tracks)
    columns[reference] = {g: int(ref_col[a]) for a, g in enumerate(order[reference])}
    for t, where in places.items():
        columns[t] = {g: int(ref_col[a] - (0 if k < 0 else new[a] - k)) for g, (a, k) in zip(order[t], where)}
    n_columns = int(ref_col[-1])
    for genes, cols in zip(order, columns):  # every gene, in drawn order
        assert [cols[g] for g in genes] == sorted(set(cols.values())) and len(cols) == len(genes)
    return columns, n_columns


def gene_extents(track: dict, scale: str = "bp", columns=None) -> Dict[str, Tuple[float, float]]:
    """gene -> (x0, x1) of its box on a track drawn over x = 0..1.

    ``bp``: physical position (boxes at least ``MIN_BOX_WIDTH`` wide, centred on the gene); a
    ``reverse`` track runs right to left.
    ``gene``: equal-width columns, the box filling ``SLOT_FILL`` of its column; ``columns`` =
    (gene -> column, number of columns) from ``gene_columns``, by default the track alone (one column
    per gene in drawn order).
    """
    genes = track["genes"]
    extents = {}
    if scale == "gene":
        if columns is None:
            (cols,), n = gene_columns([track], [], 0)
        else:
            cols, n = columns
        for gene, col in cols.items():
            mid = (col + 0.5) / n
            extents[gene] = (mid - SLOT_FILL / (2 * n), mid + SLOT_FILL / (2 * n))
        return extents
    span = float(track["end"] - track["start"])
    for gene, s, e, *_ in genes:
        x0, x1 = sorted(((s - track["start"]) / span, (e - track["start"]) / span))
        if track["reverse"]:
            x0, x1 = 1.0 - x1, 1.0 - x0
        mid, w = (x0 + x1) / 2, max(x1 - x0, MIN_BOX_WIDTH)
        extents[gene] = (mid - w / 2, mid + w / 2)
    return extents


def ribbon(top: Tuple[float, float], bottom: Tuple[float, float], y_top: float, y_bottom: float):
    """Quadrilateral from the lower edge of the top gene box (x0, x1) to the upper edge of the bottom
    one, left corners joined to left corners (straight sides)."""
    return [(top[0], y_top), (top[1], y_top), (bottom[1], y_bottom), (bottom[0], y_bottom)]


def gene_colour(strand, reverse: bool = False) -> str:
    """Box colour of a gene by its strand as drawn: the strand of the gene position table, swapped on a
    ``reverse`` track (drawn right to left); GENE_COLOUR if unknown."""
    if reverse:
        strand = {"+": "-", "-": "+"}.get(strand, strand)
    return STRAND_COLOURS.get(strand, GENE_COLOUR)


def build_figure(tracks: List[dict], links: List[dict], scale: str = "bp") -> Figure:
    """Draw the tracks (top to bottom) and links; return the figure.

    track: name, chrom, start, end, reverse, genes [(gene, start, end[, strand])] in position order
    link: top / bottom track index, top_gene / bottom_gene, colour
    scale: ``bp`` (physical positions) or ``gene`` (equal-width columns aligned on track 1, the hybrid;
    ``gene_columns``), see ``gene_extents``. Gene boxes: thin dark outline (``GENE_EDGE``), colour by the
    strand as drawn (``gene_colour``; legend ``STRAND_LABELS_REVERSED`` when a track is reversed). Links
    are filled ribbons spanning the two gene boxes. Artists carry gids: ``track_<i>``,
    ``genes_<i>``, ``label_name_<i>``, ``label_region_<i>``, ``links_<top>_<bottom>_<colour>``.
    """
    n = len(tracks)
    fig = Figure(figsize=(7.0, 0.9 * n))
    ax = fig.add_axes([0.25, 0.0, 0.72, 1.0])
    ax.set_xlim(0, 1)
    ax.set_ylim(-0.25, n - 0.75)
    ax.set_axis_off()
    box_h = 0.14
    xpos = []
    colours_shown = set()
    columns = gene_columns(tracks, links, 1 if n > 1 else 0) if scale == "gene" else None
    pt_per_x = ax.get_position().width * fig.get_figwidth() * 72  # box width in pt per x unit
    for i, tr in enumerate(tracks):
        y = n - 1 - i
        extents = gene_extents(tr, scale, (columns[0][i], columns[1]) if columns else None)
        xpos.append(extents)
        boxes, colours, outlines = [], [], []
        for gene, *rest in tr["genes"]:
            x0, x1 = extents[gene]
            boxes.append(Rectangle((x0, y - box_h / 2), x1 - x0, box_h))
            colours.append(gene_colour(rest[2] if len(rest) > 2 else None, tr["reverse"]))
            outlines.append(GENE_EDGE[1] if (x1 - x0) * pt_per_x >= GENE_EDGE[2] else 0.0)
        colours_shown.update(colours)
        ax.add_line(Line2D([0, 1], [y, y], color="#bdbdbd", linewidth=0.8, zorder=1, gid=f"track_{i}"))
        genes = PatchCollection(boxes, facecolors=colours, edgecolors=GENE_EDGE[0], linewidths=outlines,
                                zorder=3, gid=f"genes_{i}")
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
    order = {"grey": 0, "red": 1, "blue": 2}  # grey underneath
    polygons = defaultdict(list)
    for link in links:
        top, bottom = link["top"], link["bottom"]
        y_top, y_bottom = n - 1 - top - box_h / 2, n - 1 - bottom + box_h / 2
        polygons[(top, bottom, link["colour"])].append(
            ribbon(xpos[top][link["top_gene"]], xpos[bottom][link["bottom_gene"]], y_top, y_bottom))
    for (top, bottom, colour), polys in sorted(polygons.items(), key=lambda item: order[item[0][2]]):
        ax.add_collection(PolyCollection(
            polys, facecolors=LINK_COLOURS[colour], edgecolors="none", alpha=LINK_ALPHA[colour],
            zorder=1.5 if colour == "grey" else 2, gid=f"links_{top}_{bottom}_{colour}",
        ))
    shown = [c for c in ("grey", "red", "blue") if any(link["colour"] == c for link in links)] or ["red", "blue"]
    labels = STRAND_LABELS_REVERSED if any(tr["reverse"] for tr in tracks) else STRAND_LABELS
    rows = [[Patch(facecolor=LINK_COLOURS[c], alpha=LINK_ALPHA[c], label=LINK_LABELS[c]) for c in shown],
            [Patch(facecolor=STRAND_COLOURS[s], edgecolor=GENE_EDGE[0], linewidth=GENE_EDGE[1], label=labels[s])
             for s in ("+", "-") if STRAND_COLOURS[s] in colours_shown]]
    rows = [row for row in rows if row]
    ncol = max(len(row) for row in rows)
    blank = Patch(visible=False, label="")
    # links on the first legend row, gene strands on the second (the legend fills column by column)
    handles = [row[c] if c < len(row) else blank for c in range(ncol) for row in rows]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=ncol, frameon=False,
              fontsize=8, handlelength=1.2)
    return fig


def precheck(region: str, hybrid: str, hybrid_gff: str, parents: List[dict],
             _gff_cache: Optional[dict] = None):
    """Check the region options before the gene trees are read.

    Returns (chromosome, start, end, hybrid gene dict, genes in the region). Raises InputError
    for a malformed region, a chromosome not in the gene table or a region without genes.
    """
    cache = _gff_cache if _gff_cache is not None else {}

    def _get_gff(path: str) -> dict:
        if path not in cache:
            cache[path] = read_gff(path)[1]
        return cache[path]

    hybrid_dict = _get_gff(hybrid_gff)
    chrom, start, end = check_region("--micro_region", region, hybrid_gff, hybrid, _dict_gff=hybrid_dict)
    region_genes = genes_in_region(_gene_table(hybrid_dict), chrom, start, end)
    if not region_genes:
        raise InputError(f"--micro_region {region}: no {hybrid} gene lies entirely inside the region")
    for k, parent in enumerate(parents):
        if parent.get("region"):
            option = "--micro_parent_region" if k == 0 else "--micro_parent2_region"
            check_region(option, parent["region"], parent["gff"], parent["name"], _dict_gff=_get_gff(parent["gff"]))
    return chrom, start, end, hybrid_dict, region_genes


def _safe(name: str) -> str:
    return re.sub(r"[^\w.-]", "_", name)


def microsynteny_main(
    region: str,
    hybrid: str,
    hybrid_gff: str,
    parents: List[dict],
    output_dir: str = ".",
    synteny: Optional[set] = None,
    max_gap: int = CONV_MAX_GAP_GENES,
    scale: str = "bp",
) -> Tuple[str, str]:
    """Write ``microsynteny_<chr>_<start>_<end>.png``, ``.svg`` and ``.tsv`` (return ``(.png, .tsv)``) and the JCVI
    inputs ``.blocks``, ``.bed`` and ``.layout`` (``write_jcvi``).

    ``parents``: one or two dicts with ``name``, ``gff``, ``gd_pairs`` ((parent gene, hybrid gene)
    -> 'red'/'blue', from ``gd_link_pairs``), optional ``gd_conflicts`` (second value of
    ``gd_link_pairs``) and ``region`` (``CHR:START-END`` or None for the
    automatic choice). The first parent is drawn above the hybrid, the second below.
    ``synteny``: gene pairs of the ``--micro_synteny`` files (``read_synteny``) for the grey links;
    None = no file given (no grey links, regions from GD pairs). ``scale``: ``bp`` or ``gene``
    (``gene_extents``).
    """
    gff_cache: dict = {}
    chrom, start, end, hybrid_dict, region_genes = precheck(
        region, hybrid, hybrid_gff, parents, _gff_cache=gff_cache
    )
    hybrid_table = _gene_table(hybrid_dict)
    region_set = set(region_genes)
    if synteny is None:
        logger.warning("Microsynteny: no --micro_synteny file, so no grey (syntenic) links; parent regions "
                       "are chosen from the GD pairs, which cover fewer genes than a synteny file")

    parent_tracks, parent_links, summaries = [], [], []
    for k, parent in enumerate(parents):
        option = "--micro_parent_region" if k == 0 else "--micro_parent2_region"
        parent_dict = gff_cache.get(parent["gff"])
        if parent_dict is None:
            parent_dict = read_gff(parent["gff"])[1]
            gff_cache[parent["gff"]] = parent_dict
        parent_table = _gene_table(parent_dict)
        gd = {key: c for key, c in parent["gd_pairs"].items() if key[0] in parent_table and key[1] in hybrid_table}
        syn = synteny_link_pairs(synteny or set(), parent_table, hybrid_table)
        if parent.get("region"):
            p_chrom, p_start, p_end = check_region(
                option, parent["region"], parent["gff"], parent["name"], _dict_gff=parent_dict
            )
            how = "user"
        else:
            syn_region = {key: c for key, c in syn.items() if key[1] in region_set}
            if synteny is not None and not syn_region:
                logger.warning("Microsynteny %s: no syntenic partner of the region in the --micro_synteny "
                               "file(s); the region is chosen from the GD pairs", parent["name"])
            basis, pairs = ("synteny", syn_region) if syn_region else ("GD", gd)
            chosen = choose_parent_region(region_genes, pairs, parent_dict, hybrid_dict, max_gap, basis)
            if chosen is None:
                raise InputError(
                    f"--micro_region {region}: none of its {len(region_genes)} {hybrid} genes has a syntenic "
                    f"or GD partner in {parent['name']}; choose another region or give {option}"
                )
            p_chrom, p_start, p_end, how = chosen
        p_genes = genes_in_region(parent_table, p_chrom, p_start, p_end)
        p_set = set(p_genes)
        shown = {key for key in set(gd) | set(syn) if key[1] in region_set and key[0] in p_set}
        links = sorted((hg, pg, gd.get((pg, hg), "grey"), (pg, hg) in syn) for pg, hg in shown)
        mids_h = {g: sum(hybrid_table[g][1:]) / 2 for g in region_genes}
        mids_p = {g: sum(parent_table[g][1:]) / 2 for g in p_genes}
        orientation = _orientation([(mids_h[hg], mids_p[pg]) for hg, pg, _, _ in links])
        parent_tracks.append(dict(
            name=parent["name"], chrom=p_chrom, start=p_start, end=p_end, reverse=orientation == "reversed",
            genes=[(g,) + parent_table[g][1:] + (parent_dict[g][3],) for g in p_genes], how=how,
            orientation=orientation, table=parent_table,
        ))
        parent_links.append(links)
        counts = Counter(c for _, _, c, _ in links)
        syntenic = Counter(c for _, _, c, s in links if s)
        outside = Counter(c for (pg, hg), c in gd.items() if hg in region_set and pg not in p_set)
        conflicts = Counter(v for (_, hg), v in parent.get("gd_conflicts", {}).items() if hg in region_set)
        summary = (parent["name"], counts["red"], counts["blue"], counts["grey"], syntenic["red"],
                   syntenic["blue"], outside["red"], outside["blue"], conflicts["majority"], conflicts["tie"])
        summaries.append(summary)
        logger.info("Microsynteny %s region %s:%d-%d (%s): %d genes; links red=%d blue=%d grey=%d "
                    "(syntenic: red %d, blue %d); GD pairs to %s genes outside the region: red %d, blue %d; "
                    "pairs coloured differently in different trees: %d majority, %d tie (uncoloured)",
                    parent["name"], p_chrom, p_start, p_end, how, len(p_genes), *summary[1:6],
                    parent["name"], *summary[6:])
        if not links:
            logger.warning("Microsynteny: no link between the %s region and %s %s:%d-%d",
                           hybrid, parent["name"], p_chrom, p_start, p_end)

    hybrid_track = dict(name=hybrid, chrom=chrom, start=start, end=end, reverse=False,
                        genes=[(g,) + hybrid_table[g][1:] + (hybrid_dict[g][3],) for g in region_genes],
                        how="user", orientation="forward")
    tracks = [parent_tracks[0], hybrid_track] + parent_tracks[1:]
    links = [dict(top=0, bottom=1, top_gene=pg, bottom_gene=hg, colour=c) for hg, pg, c, _ in parent_links[0]]
    if len(parents) > 1:
        links += [dict(top=1, bottom=2, top_gene=hg, bottom_gene=pg, colour=c) for hg, pg, c, _ in parent_links[1]]

    from phylotracer.figure_io import save_matplotlib_figure

    stem = os.path.join(output_dir, f"microsynteny_{_safe(chrom)}_{start}_{end}")
    fig = build_figure(tracks, links, scale)
    # tight bounding box: long chromosome names in the labels stay on the page
    png_path, _svg_path = save_matplotlib_figure(
        fig,
        stem,
        dpi=300,
        metadata={"Date": None},
        bbox_inches="tight",
        pad_inches=0.05,
    )
    matplotlib.pyplot.close(fig)

    with open(stem + ".tsv", "w", encoding="utf-8") as fh:
        fh.write("# HaploFinder microsynteny: every link drawn in " + os.path.basename(stem) + ".png / .svg\n")
        fh.write("# colour (per pair, at the LCA L of the two genes): blue = GD paralog (L is a supported GD "
                 "whose two children both hold the hybrid), red = GD ortholog (L is a supported speciation node "
                 "below such a GD), grey = syntenic pair (--micro_synteny) without GD colour; syntenic = pair "
                 "is in the --micro_synteny file(s); a pair coloured differently in different gene trees takes "
                 "the majority colour, a tie is left uncoloured (conflicts_*: region pairs)\n")
        fh.write("# summary\tparent\tred\tblue\tgrey\tred_syntenic\tblue_syntenic\t"
                 "red_partner_outside_region\tblue_partner_outside_region\tconflicts_majority\t"
                 "conflicts_tie_uncoloured\n")
        for summary in summaries:
            fh.write("# summary\t" + "\t".join(str(x) for x in summary) + "\n")
        fh.write("# region\ttrack\tspecies\tchromosome\tstart\tend\tn_genes\torientation\tchosen_by\n")
        roles = ["parent1", "hybrid"] + (["parent2"] if len(parents) > 1 else [])
        for role, tr in zip(roles, tracks):
            fh.write(f"# region\t{role}\t{tr['name']}\t{tr['chrom']}\t{tr['start']}\t{tr['end']}\t"
                     f"{len(tr['genes'])}\t{tr['orientation']}\t{tr['how']}\n")
        fh.write("hybrid_gene\thybrid_chr\thybrid_start\thybrid_end\tparent\tparent_gene\t"
                 "parent_chr\tparent_start\tparent_end\tcolour\tsyntenic\n")
        for tr, plinks in zip(parent_tracks, parent_links):
            for hg, pg, colour, is_syn in plinks:
                hc, hs, he = hybrid_table[hg]
                pc, ps, pe = tr["table"][pg]
                fh.write(f"{hg}\t{hc}\t{hs}\t{he}\t{tr['name']}\t{pg}\t{pc}\t{ps}\t{pe}\t{colour}\t"
                         f"{'yes' if is_syn else 'no'}\n")
    write_jcvi(stem, tracks, links)
    logger.info("Wrote %s.png, .svg, .tsv and the JCVI inputs .blocks, .bed, .layout", stem)
    return png_path, stem + ".tsv"


def write_jcvi(stem: str, tracks: List[dict], links: List[dict]) -> None:
    """Write ``<stem>.blocks``, ``.bed`` and ``.layout`` for ``python -m jcvi.graphics.synteny``.

    Columns of ``.blocks``: the hybrid (track 1) first, then the parents (tracks 0, 2); JCVI orients
    every track against the first column, so the hybrid runs left to right as in the figure. One row per
    link (the links of track 0 first, each parent's rows in hybrid gene order), ``.`` for the other
    parent; red / blue rows carry the link colour as JCVI highlight prefix (``#rrggbb*``), grey rows
    none (JCVI draws them light grey underneath). ``.bed``: every drawn gene, chromosome named
    ``<species>_<chromosome>`` so that tracks of different species never share a sequence name,
    0-based start, strand. ``.layout``: one line per column at the figure's track heights, then the edges.
    """
    columns = [1, 0] + list(range(2, len(tracks)))
    col_of = {t: c for c, t in enumerate(columns)}
    rank = [{gene: k for k, (gene, *_) in enumerate(tr["genes"])} for tr in tracks]
    rows = []
    for link in links:
        parent = link["top"] if link["bottom"] == 1 else link["bottom"]
        hg = link["bottom_gene"] if link["bottom"] == 1 else link["top_gene"]
        pg = link["top_gene"] if link["bottom"] == 1 else link["bottom_gene"]
        cells = ["."] * len(tracks)
        cells[0], cells[col_of[parent]] = hg, pg
        prefix = "" if link["colour"] == "grey" else LINK_COLOURS[link["colour"]] + "*"
        rows.append(((parent, rank[1][hg], rank[parent][pg]), prefix + "\t".join(cells) + "\n"))
    with open(stem + ".blocks", "w", encoding="utf-8") as fh:
        fh.writelines(row for _, row in sorted(rows))
    with open(stem + ".bed", "w", encoding="utf-8") as fh:
        for t in columns:
            tr = tracks[t]
            for gene, start, end, *rest in tr["genes"]:
                strand = rest[0] if rest and rest[0] in ("+", "-") else "."
                fh.write(f"{tr['name']}_{tr['chrom']}\t{start - 1}\t{end}\t{gene}\t0\t{strand}\n")
    ys = [round(0.5 + 0.2 * (len(tracks) - 1) / 2 - 0.2 * t, 2) for t in range(len(tracks))]
    with open(stem + ".layout", "w", encoding="utf-8") as fh:
        fh.write("# x, y, rotation, ha, va, color, ratio, label\n")
        for t in columns:
            fh.write(f"0.5, {ys[t]:.2f}, 0, left, center, black, 1, {tracks[t]['name']} {tracks[t]['chrom']}\n")
        fh.write("# edges\n")
        for t in columns[1:]:
            fh.write(f"e, 0, {col_of[t]}\n")
