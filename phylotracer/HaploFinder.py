#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
HaploFinder maps gene-tree pairs to chromosome positions.

The single-reference analysis compares raw gene-tree relationships with
chromosome projections. It scans collinear chains for runs of discordant
pairs and can draw local microsynteny. Optional subgenome assignment uses
parental species in sister lineages. The reference panel evaluates local
ancestry patterns with multiple references. Reported regions are candidates
for follow-up, without a significance test for the mechanism.
"""

import gc
import importlib
import logging
import math
import os
import re
import sys
import time
from collections import Counter, defaultdict
from typing import Dict, List, Optional, Tuple

import matplotlib
import matplotlib.patches as mpatches
from matplotlib.collections import EllipseCollection
from matplotlib.lines import Line2D
import numpy as np
from ete3 import PhyloTree
from scipy.optimize import linear_sum_assignment
from tqdm import tqdm

from phylotracer import (
    SpeciesTreeLookup,
    _NodeIndex,
    annotate_gene_tree,
    gene_id_transfer,
    get_species_set,
    infer_support_scale,
    read_and_return_dict,
    read_phylo_tree,
    rename_input_tre,
    root_tre_with_midpoint_outgroup,
    support_passes,
)
from phylotracer.input_checks import InputError, read_name_list, record_skipped_tree, skip_if_unrooted
from phylotracer.Ortho_Retriever import (
    extract_tree,
    iterator,
    offcut_tre,
    rename_OGs_tre_name,
)

matplotlib.use("Agg")
plt = importlib.import_module("matplotlib.pyplot")
plt.rcdefaults()

logger = logging.getLogger(__name__)
logging.getLogger("fontTools").setLevel(logging.WARNING)


# ======================================================
# Section 1: GFF and Lens Parsing  (unchanged interface)
# ======================================================


def _is_number(text: str, integer: bool = False) -> bool:
    try:
        value = int(text) if integer else float(text)
    except ValueError:
        return False
    return integer or math.isfinite(value)


def read_gff(fn: str, option: str = "GFF file") -> Tuple[list, dict]:
    """Read a WGDI-style gene position file.

    Columns: chromosome, gene ID, start, end, strand, order (gene index on the
    chromosome); further columns are kept. A line with fewer than six columns
    or an empty one among them, a start or end that is not an integer, an end
    before the start, an order that is not a number, a gene listed again with
    other values, or a file without genes stops the run (``InputError`` naming
    ``option``, file and line).

    Returns
    -------
    (data_list, gene_dict)
        gene_dict maps gene_id → [chr, start, end, strand, order]
    """
    data, data_dict, first_line = [], {}, {}
    with open(fn, "r", encoding="utf-8-sig") as f:
        for line_no, line in enumerate(f, start=1):
            stripped = line.strip()
            if not stripped or stripped.startswith("#"):
                continue
            parts = stripped.split("\t")
            if len(parts) < 6 or not (
                parts[0].strip()
                and parts[1].strip()
                and parts[2].strip()
                and parts[3].strip()
                and parts[4].strip()
                and parts[5].strip()
            ):
                where = f"{option}: {fn}, line {line_no}"
                raise InputError(
                    f"{where}: expected six non-empty tab-separated columns (chromosome, gene ID, "
                    f"start, end, strand, order), found {stripped[:80]!r}"
                )
            try:
                start_val = int(parts[2])
                end_val = int(parts[3])
            except ValueError:
                where = f"{option}: {fn}, line {line_no}"
                raise InputError(f"{where}: start and end (columns 3 and 4) must be integers: {stripped[:80]!r}") from None
            if end_val < start_val:
                where = f"{option}: {fn}, line {line_no}"
                raise InputError(f"{where}: gene '{parts[1]}' ends ({parts[3]}) before it starts ({parts[2]})")
            try:
                order_val = float(parts[5])
            except ValueError:
                where = f"{option}: {fn}, line {line_no}"
                raise InputError(f"{where}: the gene order (column 6) must be a number: {stripped[:80]!r}") from None
            if not math.isfinite(order_val):
                where = f"{option}: {fn}, line {line_no}"
                raise InputError(f"{where}: the gene order (column 6) must be a number: {stripped[:80]!r}")
            gene_id = parts[1]
            gene_info = [parts[0], parts[2], parts[3], parts[4], parts[5]]
            existing = data_dict.get(gene_id)
            if existing is not None:
                if existing != gene_info:
                    raise InputError(
                        f"{option}: {fn}: gene '{gene_id}' has other positions on line {first_line[gene_id]} "
                        f"and on line {line_no}"
                    )
            else:
                first_line[gene_id] = line_no
                data_dict[gene_id] = gene_info
            data.append(parts)
    if not data:
        raise InputError(f"{option}: {fn} lists no genes")
    return data, data_dict


def read_lens(fn: str, chrs: Optional[str] = None, option: str = "lens file",
              chrs_option: str = "chromosome list") -> list:
    """Read chromosome lengths in 2-column or strict 3-column WGDI format.

    Accepted formats (must be consistent across all non-comment lines):
    - 2 columns: ``chromosome<TAB>length`` (positive finite number).
    - 3 columns (WGDI): ``chromosome<TAB>bp_length<TAB>gene_count`` where
      ``bp_length`` is a positive finite number, ``gene_count`` is a positive
      integer, and ``bp_length > gene_count``. Column 3 (``gene_count``) is
      returned for gene-order dotplot coordinates.

    Mixed 2/3-column files, >=4 columns, empty chromosomes, zero/negative or
    non-numeric lengths, non-integer/non-positive column 3, duplicate
    chromosomes, or empty files raise ``InputError``.
    """
    raw_rows, first_line = [], {}
    col_counts = set()
    chrs_lst = set(read_name_list(chrs, chrs_option, "chromosome")) if chrs else None
    with open(fn, "r", encoding="utf-8-sig") as fp:
        for line_no, row in enumerate(fp, start=1):
            stripped = row.rstrip("\r\n")
            if not stripped.strip() or stripped.lstrip().startswith("#"):
                continue
            parts = stripped.split("\t")
            where = f"{option}: {fn}, line {line_no}"
            if len(parts) < 2 or not parts[0].strip() or not parts[1].strip():
                raise InputError(
                    f"{where}: expected two non-empty tab-separated columns (chromosome, length), "
                    f"found {stripped[:80]!r}"
                )
            if len(parts) > 3:
                raise InputError(
                    f"{where}: expected 2 columns (chr, length) or 3 WGDI columns "
                    f"(chr, bp_length, gene_count), found {len(parts)} columns: {stripped[:80]!r}"
                )
            chr_name = parts[0].strip()
            col2 = parts[1].strip()
            if not (_is_number(col2) and float(col2) > 0):
                raise InputError(f"{where}: the length must be a positive number: {stripped[:80]!r}")
            col3 = ""
            if len(parts) == 3:
                col3 = parts[2].strip()
                if not col3 or not re.fullmatch(r"\d+", col3) or int(col3) <= 0:
                    raise InputError(
                        f"{where}: WGDI 3-column lens requires a positive integer gene_count "
                        f"in column 3, found {parts[2]!r}"
                    )
                if float(col2) <= int(col3):
                    raise InputError(
                        f"{where}: WGDI 3-column lens requires bp_length (column 2, {col2}) > "
                        f"gene_count (column 3, {col3})"
                    )
            if chr_name in first_line:
                raise InputError(
                    f"{option}: {fn}: chromosome '{chr_name}' is listed on line {first_line[chr_name]} "
                    f"and again on line {line_no}"
                )
            first_line[chr_name] = line_no
            col_counts.add(len(parts))
            raw_rows.append((chr_name, col2, col3))
    if not first_line:
        raise InputError(f"{option}: {fn} lists no chromosomes")
    if len(col_counts) > 1:
        raise InputError(
            f"{option}: {fn}: mixed 2-column and 3-column rows in lens file; "
            f"use a consistent 2-column (chr, length) or 3-column WGDI (chr, bp_length, gene_count) format"
        )

    use_col3 = 3 in col_counts
    if use_col3:
        logger.info(
            "%s: %s detected 3-column WGDI lens format (chr, bp_length, gene_count); "
            "using column 3 (gene_count) for dotplot coordinates.",
            option, fn,
        )

    data = []
    for chr_name, col2, col3 in raw_rows:
        if chrs_lst is None or chr_name in chrs_lst:
            data.append([chr_name, col3 if use_col3 else col2])
    return data


def check_orders_within_lens(gff: list, lens: list, gff_option: str, lens_option: str) -> None:
    """Stop (``InputError``) when a gene order (``read_gff`` column 6) exceeds its chromosome's
    lens length (number of genes), and warn reliably when a 2-column lens appears to contain
    bp lengths instead of gene counts."""
    lengths = {chr_name: float(length) for chr_name, length in lens}
    max_order: Dict[str, float] = {}
    max_end: Dict[str, int] = {}
    for row in gff:
        chr_name = row[0]
        if chr_name not in lengths:
            continue
        order = float(row[5])
        if order > max_order.get(chr_name, float("-inf")):
            max_order[chr_name] = order
        end_pos = int(row[3])
        if end_pos > max_end.get(chr_name, 0):
            max_end[chr_name] = end_pos
    for chr_name, order in sorted(max_order.items()):
        lens_val = lengths[chr_name]
        if order > lens_val:
            raise InputError(
                f"{gff_option} / {lens_option}: chromosome '{chr_name}' has lens length "
                f"{lens_val:g} but gene order up to {order:g} (lens from another assembly?)"
            )
        end_val = max_end.get(chr_name, 0)
        looks_like_bp = (
            (order > 0 and lens_val >= 10.0 * order and lens_val >= 1000.0)
            or (end_val > 0 and order > 0 and end_val > 10.0 * order and lens_val >= 0.5 * end_val)
        )
        if looks_like_bp:
            logger.warning(
                "%s / %s: chromosome '%s' has lens length %g vs max gene order %g (max bp end %d); "
                "HaploFinder expects gene counts (not bp lengths) in a 2-column lens file.",
                gff_option, lens_option, chr_name, lens_val, order, end_val,
            )


# ======================================================
# Section 2: Dotplot Rendering Helpers  (unchanged)
# ======================================================


_PREFERRED_FONT_FAMILY: Optional[str] = None


def _preferred_sans_font() -> str:
    global _PREFERRED_FONT_FAMILY
    if _PREFERRED_FONT_FAMILY is None:
        from matplotlib import font_manager
        fonts = {face.name for face in font_manager.fontManager.ttflist}
        _PREFERRED_FONT_FAMILY = next(
            (name for name in ("Arial", "Liberation Sans") if name in fonts),
            "DejaVu Sans",
        )
    return _PREFERRED_FONT_FAMILY


def _plot_chromosome_axis(lens, gl, gl2, mark, name, is_vertical=False):
    """Unified chromosome axis plotting for both orientations.

    Parameters
    ----------
    is_vertical : bool
        If True, plot vertical axis (chr2 style), else horizontal (chr1 style)
    """
    total_lens = sum(float(k[1]) for k in lens)
    if total_lens == 0:
        return 0
    step = gl / float(total_lens)

    family = _preferred_sans_font()
    n_chrs = len(lens)
    labels = [str(mark) + str(k[0]) for k in lens]
    max_label_len = max((len(lbl) for lbl in labels), default=1)
    min_band = min(float(k[1]) * step for k in lens)

    if is_vertical:
        # Vertical axis (chr2, top)
        gl_start, n, start_x = 0.05, 0, 0.95
        rotate_top = n_chrs > 10 or min_band < 0.011 * max_label_len
        if rotate_top:
            chr_fontsize = max(6.5, min(10.0, 200.0 / max(n_chrs, 1)))
            label_kwargs = dict(
                family=family, style="normal", fontsize=chr_fontsize,
                rotation=45, rotation_mode="anchor",
                horizontalalignment="left", verticalalignment="bottom",
                weight="normal",
            )
            mark_y = 0.958
            title_y = 1.018 + min(0.025, 0.0025 * max_label_len)
        else:
            chr_fontsize = max(7.0, min(11.0, min_band * 110.0 / max(max_label_len * 0.55, 1.0)))
            label_kwargs = dict(
                family=family, style="normal", fontsize=chr_fontsize,
                rotation=0,
                horizontalalignment="center", verticalalignment="bottom",
                weight="normal",
            )
            mark_y = 0.958
            title_y = 1.005

        for idx, (k, mark_new) in enumerate(zip(lens, labels)):
            n += float(k[1])
            x = gl_start + float(n) * step
            mark_x = x - 0.5 * float(k[1]) * step
            is_outer = idx == n_chrs - 1
            plt.plot(
                [x, x], [start_x, start_x - gl2],
                linestyle="-",
                color="#222222" if is_outer else "#8c96a0",
                linewidth=0.9 if is_outer else 0.45,
            )
            plt.text(mark_x, mark_y, mark_new, color="#1a1a1a", **label_kwargs)
        plt.plot([gl_start, gl_start], [start_x, start_x - gl2],
                 linestyle="-", color="#222222", linewidth=0.9)
        plt.text(
            0.5 * (2 * gl_start + gl), title_y, name,
            color="#111111", family=family, style="normal",
            fontsize=15, rotation=0, weight="bold",
            horizontalalignment="center", verticalalignment="bottom",
        )
    else:
        # Horizontal axis (chr1, left)
        gl_start, n, start_x = 0.95, 0, 0.05
        chr_fontsize = max(6.5, min(10.5, 210.0 / max(n_chrs, 1)))
        mark_x_pos = 0.042
        for idx, (k, mark_new) in enumerate(zip(lens, labels)):
            n += float(k[1])
            x = gl_start - float(n) * step
            mark_y_pos = x + 0.5 * float(k[1]) * step
            is_outer = idx == n_chrs - 1
            plt.plot(
                [start_x, start_x + gl2], [x, x],
                linestyle="-",
                color="#222222" if is_outer else "#8c96a0",
                linewidth=0.9 if is_outer else 0.45,
            )
            plt.text(
                mark_x_pos, mark_y_pos, mark_new,
                color="#1a1a1a", family=family, style="normal",
                fontsize=chr_fontsize, rotation=0, weight="normal",
                horizontalalignment="right", verticalalignment="center",
            )
        plt.plot([start_x, start_x + gl2], [gl_start, gl_start],
                 linestyle="-", color="#222222", linewidth=0.9)
        title_x = -0.015 - 0.0055 * min(max_label_len, 12)
        plt.text(
            title_x, 0.5 * (2 * gl_start - gl), name,
            color="#111111", family=family, style="normal",
            fontsize=15, rotation=90, weight="bold",
            horizontalalignment="center", verticalalignment="center",
        )

    return step


def plot_chr1(lens, gl, gl2, mark, name):
    return _plot_chromosome_axis(lens, gl, gl2, mark, name, is_vertical=False)


def plot_chr2(lens, gl, gl2, mark, name):
    return _plot_chromosome_axis(lens, gl, gl2, mark, name, is_vertical=True)


def gene_location(gff, lens, step):
    loc_gene = {}
    dict_chr = {}
    cumulative = 0
    for chr_name, length in lens:
        dict_chr[chr_name] = cumulative
        cumulative += float(length)

    for k in gff:
        chr_name = k[0]
        if chr_name in dict_chr:
            loc = (dict_chr[chr_name] + float(k[5])) * step
            loc_gene[k[1]] = loc
    return loc_gene


def read_haplofinder_pairs(pair_lines: list) -> dict:
    pair_colors = {}
    for line in pair_lines:
        parts = line.strip().split("\t")
        if len(parts) < 3:
            continue
        gene1, gene2, color = parts[0], parts[1], parts[2]
        pair = f"{gene1}:{gene2}"
        rev_pair = f"{gene2}:{gene1}"
        pair_colors[pair] = color
        if rev_pair not in pair_colors:
            pair_colors[rev_pair] = color
    return pair_colors


def _chr_genome_suffix(chr_name: str) -> Optional[str]:
    """Return terminal genome suffix for labels such as 1A, 2B, or 7D.

    Prefix-style Brassica labels such as A01/C09 and generic labels such as
    Chr1 intentionally return None; those cases are inferred from projection
    density instead.
    """
    s = chr_name.strip()
    if re.match(r"^\d+[A-Za-z]$", s):
        return s[-1].upper()
    return None


def infer_projection_color_map(
    raw_pair_colors: dict,
    dict_gff1: dict,
    dict_gff2: dict,
    lens_1: list,
    lens_2: list,
    min_shared_pairs: int = 5,
    min_secondary_fraction: float = 0.25,
) -> Tuple[dict, dict]:
    """Infer one genome-wide projection interpretation for all chromosomes.

    A chromosome-pair score is the geometric mean of donor and target anchor
    coverage. Anchors are unique gene IDs, so one-to-many gene pairs cannot
    inflate support. Explicit genome suffixes are interpreted first when the
    two genomes share a suffix letter (disjoint suffixes such as 1S vs 1A/1B
    are treated like names without suffixes), numeric
    ``N_B = N_A + k * n_A`` systems are interpreted by whole-genome offset groups (when
    the anchors do not support one offset, density matching decides), and
    remaining labels use a global one-to-one matching (matched pairs are
    primary; a target chromosome left unmatched is homeologous only to its
    clearly best-supported donor, all other pairs are ambiguous). An
    explicit suffix mapping is accepted when at least 60% of donor chromosomes
    have same-number/same-suffix targets with speciation (red) anchors and no
    other suffix group has at least 1.15 times the same-suffix score. Density-based mappings are
    accepted only when the top score is at least 1.15 times the runner-up and
    at least 60% of donor chromosomes support it. Otherwise all supported
    chromosome pairs are marked ``ambiguous`` and retain their raw colors.
    """
    del min_secondary_fraction  # Retained only for API compatibility.
    min_score_ratio = 1.15
    min_donor_coverage = 0.60
    min_pair_primary_red_fraction = 0.25
    min_primary_red_anchors = max(2, min(min_shared_pairs, 3))
    min_red_frac_margin = 0.15
    min_red_frac_ratio = 1.50
    min_homeologous_blue_fraction = 0.25
    chr_order_a = [row[0] for row in lens_1]
    chr_order_b = [row[0] for row in lens_2]
    chrs_1 = set(chr_order_a)
    chrs_2 = set(chr_order_b)

    gene_count_a = Counter(
        info[0] for info in dict_gff1.values() if info and info[0] in chrs_1
    )
    gene_count_b = Counter(
        info[0] for info in dict_gff2.values() if info and info[0] in chrs_2
    )
    anchors = defaultdict(lambda: {"a": set(), "b": set(), "red_a": set(), "red_b": set()})
    for pair_key, color in raw_pair_colors.items():
        if color not in ("red", "blue"):
            continue
        gene_a, gene_b = pair_key.split(":", 1)
        gff_a = dict_gff1.get(gene_a)
        gff_b = dict_gff2.get(gene_b)
        if not gff_a or not gff_b:
            continue
        chr_a, chr_b = gff_a[0], gff_b[0]
        if chr_a not in chrs_1 or chr_b not in chrs_2:
            continue
        anchors[(chr_a, chr_b)]["a"].add(gene_a)
        anchors[(chr_a, chr_b)]["b"].add(gene_b)
        if color == "red":
            anchors[(chr_a, chr_b)]["red_a"].add(gene_a)
            anchors[(chr_a, chr_b)]["red_b"].add(gene_b)

    candidates = {}
    for chr_pair, pair_anchors in anchors.items():
        chr_a, chr_b = chr_pair
        unique_a = len(pair_anchors["a"])
        unique_b = len(pair_anchors["b"])
        support = min(unique_a, unique_b)
        if support < min_shared_pairs:
            continue
        chromosome_scale = (
            max(gene_count_a[chr_a], 1) * max(gene_count_b[chr_b], 1)
        ) ** 0.5
        red_support = min(len(pair_anchors["red_a"]), len(pair_anchors["red_b"]))
        candidates[chr_pair] = {
            "support": support,
            "red_support": red_support,
            "red_fraction": red_support / support,
            "score": red_support / chromosome_scale,
            "all_score": support / chromosome_scale,
        }

    projection_map: Dict[Tuple[str, str], str] = {}
    if not candidates:
        logger.warning(
            "No chromosome-pair projection met min_shared_pairs=%d",
            min_shared_pairs,
        )
    else:
        donor_total = max(len(chr_order_a), 1)

        def _log_and_check(method, scores, winner, covered):
            ranked = sorted(scores.items(), key=lambda item: item[1], reverse=True)
            top_score = scores.get(winner, 0.0)
            runner_score = max(
                (score for group, score in ranked if group != winner),
                default=0.0,
            )
            ratio = float("inf") if runner_score == 0 else top_score / runner_score
            coverage = len(covered) / donor_total
            score_text = ", ".join(
                f"{group}={score:.6f}" for group, score in ranked
            )
            logger.info("Projection candidate scores (%s): %s", method, score_text)
            logger.info(
                "Projection confidence (%s): winner=%s ratio=%s coverage=%.3f",
                method, winner,
                "inf" if ratio == float("inf") else f"{ratio:.3f}", coverage,
            )
            return (
                top_score > 0
                and (not ranked or ranked[0][0] == winner)
                and ratio >= min_score_ratio
                and coverage >= min_donor_coverage
            )

        total_blue = sum(
            d["support"] - d["red_support"] for d in candidates.values()
        )

        def _validate_layered_projections(method, putative_primary, putative_homeologous):
            """Validate putative primary/homeologous pairs locally per chromosome pair,
            donor, and target so uncertain pairs remain ambiguous without clearing other
            well-supported chromosome pairs."""
            primary_set = {p for p in putative_primary if p in candidates}
            homeologous_set = {p for p in putative_homeologous if p in candidates}
            assigned_to_donor = defaultdict(set)
            for ca_a, cb_a in primary_set | homeologous_set:
                assigned_to_donor[cb_a].add(ca_a)

            hom_by_donor = defaultdict(list)
            for ca, cb in homeologous_set:
                hom_by_donor[ca].append(cb)

            all_by_donor = defaultdict(list)
            all_by_target = defaultdict(list)
            for (ca, cb), cdata in candidates.items():
                all_by_donor[ca].append((cb, cdata))
                all_by_target[cb].append((ca, cdata))

            validated_primary = {}
            rejected_primary = []
            for chr_pair in sorted(primary_set):
                ca, cb = chr_pair
                pdata = candidates[chr_pair]
                p_sup = pdata["support"]
                p_red = pdata["red_support"]
                p_rf = pdata["red_fraction"]
                p_score = pdata["score"]

                # Layer 1 (chromosome-pair): minimum independent red anchors & red fraction
                if p_red < min_primary_red_anchors or p_rf < min_pair_primary_red_fraction:
                    rejected_primary.append((chr_pair, f"low_red({p_red}/{p_sup}={p_rf:.2f})"))
                    continue

                # Layer 2 (donor-level): must differentiate from competing targets of same donor.
                # When this donor has candidate homeologous targets, exclude targets already
                # assigned to a different donor (e.g., a small non-homeologous translocation
                # onto another donor's chromosome). When no homeologous target was assigned
                # to this donor (e.g., outgroup comparisons with fragmented synteny), check
                # all substantial secondary targets (>= 20% of primary support) so equal-red
                # outgroup pairs are not mistakenly promoted to primary.
                if hom_by_donor[ca]:
                    competing = [
                        (other_cb, odata)
                        for other_cb, odata in all_by_donor[ca]
                        if other_cb != cb
                        and (
                            other_cb in hom_by_donor[ca]
                            or (
                                not (assigned_to_donor.get(other_cb, set()) - {ca})
                                and odata["support"] >= max(min_shared_pairs, 0.50 * p_sup)
                            )
                        )
                    ]
                else:
                    competing = [
                        (other_cb, odata)
                        for other_cb, odata in all_by_donor[ca]
                        if other_cb != cb
                        and odata["support"] >= max(min_shared_pairs, 0.20 * p_sup)
                    ]
                if competing:
                    runner_rf = max(odata["red_fraction"] for _, odata in competing)
                    runner_score = max(odata["score"] for _, odata in competing)
                    rf_separated = (
                        total_blue == 0
                        or (p_rf - runner_rf) >= min_red_frac_margin
                        or (runner_rf > 0 and p_rf >= min_red_frac_ratio * runner_rf)
                    )
                    score_separated = (
                        runner_score == 0.0
                        or p_score >= min_score_ratio * runner_score
                    )
                    both_predominantly_red = (
                        total_blue > 0
                        and runner_rf > 0.60
                        and not rf_separated
                    )
                    if both_predominantly_red:
                        donor_ok = False
                    elif method in ("suffix", "numeric_offset"):
                        # Global structural rule already passed _log_and_check;
                        # keep local pair unless a competitor clearly has higher
                        # speciation-anchor fraction and comparable/higher score.
                        donor_ok = (
                            rf_separated
                            or score_separated
                            or (runner_rf - p_rf) <= 0.05
                        )
                    else:
                        donor_ok = score_separated and (
                            rf_separated or p_score >= 1.5 * runner_score
                        )
                    if not donor_ok:
                        rejected_primary.append(
                            (
                                chr_pair,
                                f"weak_donor_contrast(primary_rf={p_rf:.2f},runner_rf={runner_rf:.2f},"
                                f"score={p_score:.4f},runner_score={runner_score:.4f})",
                            )
                        )
                        continue

                validated_primary[ca] = (cb, pdata)

            validated_homeologous = set()
            rejected_homeologous = []
            for chr_pair in sorted(homeologous_set):
                ca, cb = chr_pair
                hdata = candidates[chr_pair]
                h_rf = hdata["red_fraction"]
                h_blue_frac = 1.0 - h_rf

                # Layer 2 (donor-level): donor must have a validated primary to contrast against
                if ca not in validated_primary:
                    rejected_homeologous.append((chr_pair, "no_validated_donor_primary"))
                    continue
                _, pdata = validated_primary[ca]
                p_rf = pdata["red_fraction"]
                p_score = pdata["score"]

                # Layer 1 (chromosome-pair): when blue duplication pairs are present, a
                # homeologous pair needs blue background and either clear red-fraction
                # separation below its donor's primary or clear anchor-density separation
                # with substantial blue background (does not reject globally).
                if total_blue > 0:
                    rf_separated = (
                        (p_rf - h_rf) >= min_red_frac_margin
                        or (h_rf > 0 and p_rf >= min_red_frac_ratio * h_rf)
                    )
                    density_separated = (
                        h_blue_frac >= 0.40
                        and (
                            method in ("suffix", "numeric_offset")
                            or hdata["score"] == 0.0
                            or p_score >= min_score_ratio * hdata["score"]
                        )
                    )
                    if h_blue_frac < min_homeologous_blue_fraction or not (
                        rf_separated or density_separated
                    ):
                        rejected_homeologous.append(
                            (chr_pair, f"high_red_or_no_contrast(hom_rf={h_rf:.2f},primary_rf={p_rf:.2f})")
                        )
                        continue

                # Layer 3 (target-level): no other donor should tie or beat this donor on target cb
                if method != "suffix":
                    competing_donors = [
                        odata["all_score"]
                        for other_ca, odata in all_by_target[cb]
                        if other_ca != ca
                    ]
                    runner_target = max(competing_donors, default=0.0)
                    if runner_target > 0 and hdata["all_score"] < min_score_ratio * runner_target:
                        rejected_homeologous.append(
                            (chr_pair, f"ambiguous_target_donor(score={hdata['all_score']:.4f},runner={runner_target:.4f})")
                        )
                        continue

                validated_homeologous.add(chr_pair)

            if rejected_primary or rejected_homeologous:
                logger.info(
                    "Layered projection (%s): kept primary=%d homeologous=%d; "
                    "marked local ambiguous primary=%d homeologous=%d",
                    method, len(validated_primary), len(validated_homeologous),
                    len(rejected_primary), len(rejected_homeologous),
                )

            final_primary = {(ca, cb) for ca, (cb, _) in validated_primary.items()}
            return final_primary, validated_homeologous

        # Level 1: explicit genome suffixes, e.g. 1A/1B/1D.
        suffixes_a = {_chr_genome_suffix(c) for c in chr_order_a} - {None}
        suffixes_b = {_chr_genome_suffix(c) for c in chr_order_b} - {None}
        used_method = None
        confident = False
        if suffixes_a and suffixes_b and not suffixes_a & suffixes_b:
            logger.info(
                "Chromosome suffixes of the two genomes share no letter (%s vs %s); "
                "projection uses anchor density instead",
                ",".join(sorted(suffixes_a)), ",".join(sorted(suffixes_b)),
            )
        if suffixes_a & suffixes_b:
            scores = defaultdict(float)
            matched_donors = set()
            for (chr_a, chr_b), data in candidates.items():
                suffix_a = _chr_genome_suffix(chr_a)
                suffix_b = _chr_genome_suffix(chr_b)
                if (
                    suffix_a and suffix_b
                    and _normalize_chr_num(chr_a) == _normalize_chr_num(chr_b)
                ):
                    group = "same_suffix" if suffix_a == suffix_b else f"target_{suffix_b}"
                    scores[group] += data["score"]
                    if suffix_a == suffix_b and data["score"] > 0:
                        matched_donors.add(chr_a)
            used_method = "suffix"
            density_agrees = _log_and_check(
                used_method, scores, "same_suffix", matched_donors
            )
            suffix_coverage = len(matched_donors) / donor_total
            same_score = scores.get("same_suffix", 0.0)
            contrary = sorted(
                group for group, score in scores.items()
                if group != "same_suffix" and score > 0 and score >= min_score_ratio * same_score
            )
            if contrary:
                logger.warning(
                    "Chromosome suffixes say that same-suffix chromosomes correspond (score %.6f), but the "
                    "speciation-anchor density of %s is at least %.2f times higher; the suffixes may mean "
                    "something else in the two genomes. All chromosome pairs are ambiguous: no recolouring, "
                    "no exchange-zone scan.",
                    same_score, ", ".join(f"{g}={scores[g]:.6f}" for g in contrary), min_score_ratio,
                )
            same_suffix_pairs = [
                chr_pair for chr_pair in candidates
                if _chr_genome_suffix(chr_pair[0])
                and _chr_genome_suffix(chr_pair[0]) == _chr_genome_suffix(chr_pair[1])
                and _normalize_chr_num(chr_pair[0]) == _normalize_chr_num(chr_pair[1])
            ]
            diff_suffix_pairs = [
                chr_pair for chr_pair in candidates
                if _chr_genome_suffix(chr_pair[0])
                and _chr_genome_suffix(chr_pair[1])
                and _chr_genome_suffix(chr_pair[0]) != _chr_genome_suffix(chr_pair[1])
                and _normalize_chr_num(chr_pair[0]) == _normalize_chr_num(chr_pair[1])
            ]
            suffix_ok = (
                same_score > 0
                and suffix_coverage >= min_donor_coverage
                and not contrary
            )
            if suffix_ok:
                final_primary, final_homeologous = _validate_layered_projections(
                    used_method, same_suffix_pairs, diff_suffix_pairs
                )
                confident = bool(final_primary)
                if confident and not density_agrees:
                    logger.info(
                        "Explicit chromosome suffixes take precedence over pair-density "
                        "ranking (same-suffix coverage=%.3f)",
                        suffix_coverage,
                    )
                for chr_pair in candidates:
                    if chr_pair in final_primary:
                        projection_map[chr_pair] = "primary"
                    elif chr_pair in final_homeologous:
                        projection_map[chr_pair] = "homeologous"
                    else:
                        projection_map[chr_pair] = "ambiguous"
            else:
                projection_map.update({chr_pair: "ambiguous" for chr_pair in candidates})

        # Level 2: numeric N_B = N_A + k * n_A systems, e.g. Brassica Chr1-9 -> Chr1-18.
        numeric_a = {_normalize_chr_num(c) for c in chr_order_a}
        numeric_b = {_normalize_chr_num(c) for c in chr_order_b}
        numeric_a.discard(None)
        numeric_b.discard(None)
        n_a = len(numeric_a)
        numeric_ploidy = len(numeric_b) / n_a if n_a else 0
        is_offset_system = (
            used_method is None
            and n_a == len(chr_order_a)
            and len(numeric_b) == len(chr_order_b)
            and numeric_ploidy in (2, 3, 4)
        )
        if is_offset_system:
            offsets = [idx * n_a for idx in range(int(numeric_ploidy))]
            scores = defaultdict(float)
            supporting_donors = defaultdict(set)
            pair_offsets = {}
            for (chr_a, chr_b), data in candidates.items():
                offset = _normalize_chr_num(chr_b) - _normalize_chr_num(chr_a)
                if offset in offsets:
                    pair_offsets[(chr_a, chr_b)] = offset
                    scores[offset] += data["score"]
                    supporting_donors[offset].add(chr_a)
            winner = max(scores, key=scores.get) if scores else None
            winner_offset_pairs = [
                chr_pair for chr_pair, off in pair_offsets.items() if off == winner
            ] if winner is not None else []
            other_offset_pairs = [
                chr_pair for chr_pair, off in pair_offsets.items() if off != winner
            ] if winner is not None else []
            offset_ok = (
                winner is not None
                and _log_and_check("numeric_offset", scores, winner, supporting_donors[winner])
            )
            if offset_ok:
                final_primary, final_homeologous = _validate_layered_projections(
                    "numeric_offset", winner_offset_pairs, other_offset_pairs
                )
                confident = bool(final_primary)
                if confident:
                    used_method = "numeric_offset"
                    for chr_pair in candidates:
                        if chr_pair in final_primary:
                            projection_map[chr_pair] = "primary"
                        elif chr_pair in final_homeologous:
                            projection_map[chr_pair] = "homeologous"
                        else:
                            projection_map[chr_pair] = "ambiguous"
            if used_method is None:
                logger.info(
                    "Numeric chromosome offsets are not supported by the anchors; "
                    "projection uses anchor density instead"
                )

        # Level 3: standardized scores plus global one-to-one matching.
        if used_method is None:
            matrix = np.zeros((len(chr_order_a), len(chr_order_b)), dtype=float)
            for i, chr_a in enumerate(chr_order_a):
                for j, chr_b in enumerate(chr_order_b):
                    matrix[i, j] = candidates.get((chr_a, chr_b), {}).get("score", 0.0)
            row_idx, col_idx = linear_sum_assignment(-matrix)
            selected = {
                (chr_order_a[i], chr_order_b[j])
                for i, j in zip(row_idx, col_idx)
                if matrix[i, j] > 0
            }
            top_score = sum(candidates[pair]["score"] for pair in selected)
            runner_score = 0.0
            for chr_a, chr_b in selected:
                alternatives = [
                    data["score"]
                    for pair, data in candidates.items()
                    if pair[0] == chr_a and pair[1] != chr_b
                ]
                runner_score += max(alternatives, default=0.0)
            scores = {"matching": top_score, "alternatives": runner_score}
            used_method = "one_to_one"
            matching_ok = _log_and_check(
                used_method, scores, "matching", {pair[0] for pair in selected}
            )
            homeologous = set()
            if matching_ok:
                matched_targets = {pair[1] for pair in selected}
                by_target = defaultdict(list)
                for (chr_a, chr_b), data in candidates.items():
                    if chr_b in matched_targets:
                        continue
                    by_target[chr_b].append((data["all_score"], chr_a))
                for chr_b, donor_scores in by_target.items():
                    donor_scores.sort(reverse=True)
                    best_score, best_donor = donor_scores[0]
                    runner = donor_scores[1][0] if len(donor_scores) > 1 else 0.0
                    if runner == 0 or best_score >= min_score_ratio * runner:
                        homeologous.add((best_donor, chr_b))
                final_primary, final_homeologous = _validate_layered_projections(
                    used_method, selected, homeologous
                )
                confident = bool(final_primary)
            else:
                final_primary, final_homeologous = set(), set()
            for chr_pair in candidates:
                if chr_pair in final_primary:
                    projection_map[chr_pair] = "primary"
                elif chr_pair in final_homeologous:
                    projection_map[chr_pair] = "homeologous"
                else:
                    projection_map[chr_pair] = "ambiguous"

        counts = Counter(projection_map.values())
        logger.info(
            "Projection inference result: method=%s confident=%s "
            "primary=%d homeologous=%d ambiguous=%d",
            used_method, confident, counts["primary"], counts["homeologous"],
            counts["ambiguous"],
        )

    interpreted_colors = {}
    for pair_key, raw_color in raw_pair_colors.items():
        if raw_color not in ("red", "blue"):
            interpreted_colors[pair_key] = raw_color
            continue
        gene_a, gene_b = pair_key.split(":", 1)
        gff_a = dict_gff1.get(gene_a)
        gff_b = dict_gff2.get(gene_b)
        projection = (
            projection_map.get((gff_a[0], gff_b[0]))
            if gff_a and gff_b else None
        )
        if projection == "primary":
            interpreted_colors[pair_key] = "red"
        elif projection == "homeologous":
            interpreted_colors[pair_key] = "blue"
        else:
            interpreted_colors[pair_key] = raw_color

    return interpreted_colors, projection_map


def confident_projection_pairs(projection_map: dict) -> List[Tuple[str, str]]:
    """Return projection pairs eligible for conversion-zone scanning."""
    return [
        chr_pair for chr_pair, projection in projection_map.items()
        if projection in ("primary", "homeologous")
    ]


def DrawCircle(ax, loc, radius, color, alpha):
    circle = mpatches.Circle(
        loc, radius, edgecolor="none", facecolor=color, alpha=alpha
    )
    ax.add_patch(circle)


_DEFAULT_DRAW_CIRCLE = DrawCircle


def plot_dot(root, loc1, loc2, dict_gd, size=0.001, dict_gff1=None, dict_gff2=None, mode="auto",
             chrs_per_subgenome=10, homolog_pairs=None, projection_map=None):
    gl_start1, gl_start2 = 0.95, 0.05
    color_map = {
        "NONE": ("gray", 0.6),
        "red": ("red", 0.6),
        "green": ("green", 0.6),
        "purple": ("purple", 0.6),
        "blue": ("blue", 0.6),
    }
    all_colors = ["NONE", "red", "green", "purple", "blue"]
    homolog_pair_set = set(homolog_pairs or [])
    projection_map = projection_map or {}

    # Determine per-chromosome-pair draw order: the projection signal is drawn last.
    # Primary donor-like projections are emphasized in red; homeologous
    # projections are emphasized in blue.
    def _draw_order_for_chr_pair(chr_a, chr_b):
        projection = projection_map.get((chr_a, chr_b))
        if projection == "primary":
            bg, sig = "blue", "red"
            return [c for c in all_colors if c not in (bg, sig)] + [bg, sig]
        if projection == "homeologous":
            bg, sig = "red", "blue"
            return [c for c in all_colors if c not in (bg, sig)] + [bg, sig]
        if (chr_a, chr_b) in homolog_pair_set:
            bg, sig = "blue", "red"
            return [c for c in all_colors if c not in (bg, sig)] + [bg, sig]
        if mode == "inter":
            # All pairs cross-subgenome (different species): blue bg, red signal
            bg, sig = "blue", "red"
        elif mode == "intra":
            # Polyploid: use chrs_per_subgenome to classify same/cross subgenome
            sub_a = get_chromosome_subgenome(chr_a, chrs_per_subgenome)
            sub_b = get_chromosome_subgenome(chr_b, chrs_per_subgenome)
            if sub_a and sub_b and sub_a == sub_b:
                bg, sig = "red", "blue"   # same-subgenome
            else:
                bg, sig = "blue", "red"   # cross-subgenome or unknown
        else:
            # auto: detect polyploid pattern (chr_b has chr 1..2N, N=chrs_per_subgenome)
            chr_b_num = _normalize_chr_num(chr_b)
            if chr_b_num is not None and 1 <= chr_b_num <= 2 * chrs_per_subgenome:
                sub_a = get_chromosome_subgenome(chr_a, chrs_per_subgenome)
                sub_b = get_chromosome_subgenome(chr_b, chrs_per_subgenome)
                if sub_a and sub_b and sub_a == sub_b:
                    bg, sig = "red", "blue"
                else:
                    bg, sig = "blue", "red"
            else:
                bg, sig = "blue", "red"   # inter-like default
        return [c for c in all_colors if c not in (bg, sig)] + [bg, sig]

    # Group pairs by (chr_a, chr_b) for per-chr-pair rendering
    if dict_gff1 and dict_gff2:
        chr_pair_groups = defaultdict(lambda: defaultdict(list))
        for pair, color in dict_gd.items():
            gene1, gene2 = pair.split(":", 1)
            if gene1 not in loc1 or gene2 not in loc2:
                continue
            chr_a = dict_gff1.get(gene1, ["."])[0]
            chr_b = dict_gff2.get(gene2, ["."])[0]
            chr_pair_groups[(chr_a, chr_b)][color].append((gene1, gene2))
    else:
        chr_pair_groups = {(".", "."): defaultdict(list)}
        for pair, color in dict_gd.items():
            gene1, gene2 = pair.split(":", 1)
            if gene1 in loc1 and gene2 in loc2:
                chr_pair_groups[(".", ".")][color].append((gene1, gene2))

    def _iter_ordered_cell_draws():
        """Shared per-cell ordered point sequence used by both EllipseCollection and DrawCircle.

        Yields tuples ``(z_key, x, y, color_name, alpha, is_ambig_rb)`` where:
        - non-ambiguous passes use ``z_key = layer_idx`` (0..4)
        - ambiguous red/blue points are interleaved in a single pass (``z_key = 5``)
          sorted by ``(round(x, 12), round(y, 12), color_priority)`` where the
          minority color is drawn before the majority color on coincident
          coordinates (deterministic ``blue`` before ``red`` on exact ties).
        - ambiguous alpha is scoped locally to ``(chr_a, chr_b)``: ``0.70`` if
          this cell is a homolog pair or neither chromosome has any confident
          projection; ``0.12`` if it is an unprojected off-diagonal cell for
          chromosomes that already have confident projections elsewhere.
        """
        confident_chrs_a = {p[0] for p in homolog_pair_set}
        confident_chrs_b = {p[1] for p in homolog_pair_set}
        for (chr_a, chr_b), groups in chr_pair_groups.items():
            draw_order = _draw_order_for_chr_pair(chr_a, chr_b)
            is_homolog_pair = (chr_a, chr_b) in homolog_pair_set
            is_ambiguous = projection_map.get((chr_a, chr_b)) == "ambiguous"
            chr_has_confident = chr_a in confident_chrs_a or chr_b in confident_chrs_b
            bg_color, sig_color = draw_order[-2], draw_order[-1]

            for layer_idx, pass_color in enumerate(draw_order):
                if is_ambiguous and pass_color in ("red", "blue"):
                    continue
                pairs_in_pass = groups.get(pass_color)
                if not pairs_in_pass:
                    continue
                c, a = color_map[pass_color]
                if pass_color in ("red", "blue"):
                    if is_homolog_pair and pass_color == sig_color:
                        a = 0.85
                    elif is_homolog_pair and pass_color == bg_color:
                        a = 0.65
                    elif not is_homolog_pair:
                        a = 0.16
                for gene1, gene2 in pairs_in_pass:
                    yield (layer_idx, gl_start2 + loc2[gene2], gl_start1 - loc1[gene1], c, a, False)

            if is_ambiguous:
                a_ambig = 0.70 if (is_homolog_pair or not chr_has_confident) else 0.12
                red_pairs = groups.get("red", ())
                blue_pairs = groups.get("blue", ())
                if red_pairs or blue_pairs:
                    if len(red_pairs) > len(blue_pairs):
                        prio = {"blue": 0, "red": 1}
                    elif len(blue_pairs) > len(red_pairs):
                        prio = {"red": 0, "blue": 1}
                    else:
                        prio = {"blue": 0, "red": 1}
                    rb_points = []
                    for pass_color, p_list in (("blue", blue_pairs), ("red", red_pairs)):
                        c_name = color_map[pass_color][0]
                        c_prio = prio[pass_color]
                        for gene1, gene2 in p_list:
                            px = gl_start2 + loc2[gene2]
                            py = gl_start1 - loc1[gene1]
                            rb_points.append((round(px, 12), round(py, 12), c_prio, px, py, c_name))
                    rb_points.sort(key=lambda item: (item[0], item[1], item[2]))
                    for _, _, _, px, py, c_name in rb_points:
                        yield (5, px, py, c_name, a_ambig, True)

    ordered_draws = list(_iter_ordered_cell_draws())
    use_fast_collection = DrawCircle is _DEFAULT_DRAW_CIRCLE
    if use_fast_collection:
        batches: Dict[Tuple[int, str, float], list] = defaultdict(list)
        ambig_interleaved: Dict[float, list] = defaultdict(list)
        for z_key, px, py, c_name, alpha, is_ambig_rb in ordered_draws:
            if is_ambig_rb:
                ambig_interleaved[alpha].append((px, py, c_name))
            else:
                batches[(z_key, c_name, alpha)].append((px, py))
        diameter = 2.0 * size
        for (layer_idx, c, a), coords in sorted(batches.items(), key=lambda item: item[0][0]):
            coll = EllipseCollection(
                widths=diameter,
                heights=diameter,
                angles=0.0,
                units="xy",
                offsets=coords,
                transOffset=root.transData,
                facecolors=c,
                edgecolors="none",
                alpha=a,
                zorder=2 + layer_idx * 0.1,
            )
            root.add_collection(coll)
        for a_ambig, rb_points in sorted(ambig_interleaved.items()):
            if not rb_points:
                continue
            coll = EllipseCollection(
                widths=diameter,
                heights=diameter,
                angles=0.0,
                units="xy",
                offsets=[(x, y) for x, y, _ in rb_points],
                transOffset=root.transData,
                facecolors=[c for _, _, c in rb_points],
                edgecolors="none",
                alpha=a_ambig,
                zorder=2.5,
            )
            root.add_collection(coll)
        return

    ordered_draws.sort(key=lambda item: item[0])
    for _, px, py, c_name, alpha, _ in ordered_draws:
        DrawCircle(root, [px, py], size, c_name, alpha)


# ======================================================
# Section 3: Dotplot Pipeline
# ======================================================


def _normalize_chr_num(chr_name: str):
    """Extract chromosome number from diverse naming conventions.

    Supported formats: chr01, Chr1, 1A, 1B, 1D, A01, C09, LG01, scaffold_3, etc.
    Strategy: prefer trailing digits (A01→1, Chr01→1, LG01→1),
    then leading digits (1A→1, 1B→1).
    Returns int or None if no digit found.
    """
    s = chr_name.strip()
    m = re.search(r'(\d+)$', s)
    if m:
        return int(m.group(1))
    m = re.match(r'^(\d+)', s)
    if m:
        return int(m.group(1))
    return None


def _detect_mode(lens_1: list, lens_2: list) -> tuple:
    """Auto-detect intra vs inter mode from chromosome counts.

    Intra (polyploid): species_b has ~k× the chromosomes of species_a
      (k = 2, 3, or 4) within a 15% tolerance.
      → donor is diploid parent, recipient is allopolyploid hybrid.
    Inter (cross-species): otherwise.

    Returns (mode, chrs_per_subgenome).
    """
    n_a = len([r for r in lens_1 if _normalize_chr_num(r[0]) is not None])
    n_b = len([r for r in lens_2 if _normalize_chr_num(r[0]) is not None])
    if n_a > 0:
        tol = max(2, round(0.15 * n_a))
        for ploidy in (2, 3, 4):
            if abs(n_b - ploidy * n_a) <= tol:
                return "intra", n_a
    return "inter", n_a if n_a > 0 else 10


def write_unified_output(
    sorted_lines: list,
    pair_source_dict: dict,
    sorted_pairs: list,
    zone_records: list,
    dict_gff1: dict,
    dict_gff2: dict,
    spe1: str,
    spe2: str,
    arh_subgenome_dict: dict = None,
    output_path: str = "haplofinder_output.tsv",
    interpreted_color_dict: dict = None,
    projection_map: dict = None,
    other_parent: str = None,
) -> str:
    """Write one unified TSV with raw pair labels, projection labels, and subgenome annotations.

    ``Homeologous_exchange_direction`` names the subgenomes by their parents:
    ``<other>_to_<spe1>`` on a primary projection (a copy from the other
    subgenome in the spe1-derived one), ``<spe1>_to_<other>`` on a homeologous
    one; ``<other>`` is ``other_parent`` or, if not known, ``other``.
    """
    other = other_parent or "other"
    # --- pair_source display mapping ---
    # Pair_type reflects the current exported display classes, while
    # Raw_pair_color preserves the original gene-tree classification.
    source_map = {"S": "Orthologs", "D_same": "Orthologs", "D_cross": "Paralogs"}

    zone_lookup: dict = {}
    for rec in zone_records:
        key = (rec["gene1"], rec["gene2"])
        if key not in zone_lookup:
            zone_lookup[key] = (
                rec["zone_id"],
                f"{rec['contig1']}&{rec['contig2']}",
                rec["blue_run"],
            )

    # Sort by species_a chromosome → chromosome start (genomic order)
    # Use natural sort for chromosome names (chr1 < chr2 < chr10, not chr1 < chr10 < chr2)
    chr_key_cache: Dict[str, list] = {}

    def _natural_sort_key(chr_name: str):
        """Natural sort key: extract numeric parts for proper ordering."""
        cached = chr_key_cache.get(chr_name)
        if cached is None:
            parts = re.split(r'(\d+)', chr_name)
            cached = [int(p) if p.isdigit() else p for p in parts]
            chr_key_cache[chr_name] = cached
        return cached

    def _sort_key(line: str):
        parts = line.strip().split("\t")
        if len(parts) < 3:
            return (_natural_sort_key("￿"), 0)
        gene_a = parts[0]
        gff = dict_gff1.get(gene_a)
        if gff:
            chr_name = gff[0] if gff[0] != "." else "￿"
            try:
                start = int(gff[1])
            except (ValueError, TypeError):
                start = 0
            return (_natural_sort_key(chr_name), start)
        return (_natural_sort_key("￿"), 0)

    sorted_lines = sorted(sorted_lines, key=_sort_key)

    total_pairs = len(sorted_lines)
    header_cols = [
        f"{spe1}_gene", f"{spe2}_gene",
        f"{spe1}_chr", f"{spe2}_chr",
        f"{spe1}_start", f"{spe1}_end",
        f"{spe2}_start", f"{spe2}_end",
        "Raw_pair_color", "Pair_color", "Projection_type", "Pair_type",
        "Homeologous_exchange_direction",
        "Gene_conversion_zone", "Gene_conversion_chr_pair", "Gene_conversion_signal_run",
        f"{spe2}_subgenome",
    ]
    header = (
        f"# HaploFinder unified output\n"
        f"# species_a={spe1}  species_b={spe2}  total_pairs={total_pairs}\n"
        f"# Raw_pair_color: gene-tree classification (red=speciation/ortholog, blue=duplication/paralog); used directly for dotplot rendering.\n"
        f"# Pair_color: chromosome-level projection interpretation (red on confident primary, blue on confident homeologous, Raw_pair_color on ambiguous/unprojected pairs).\n"
        f"# Projection_type: primary, homeologous, ambiguous, or . (unprojected).\n"
        f"# Homeologous: corresponding homologs between different subgenomes in a polyploid.\n"
        f"# Homeologous_exchange_direction: <from>_to_<to>, subgenomes named by their parent: {spe1} = the {spe1}-derived subgenome, {other} = the other one{'' if other_parent else ' (no --parental_sps naming it)'}; {other}_to_{spe1} on a primary, {spe1}_to_{other} on a homeologous projection; only for signal-colour pairs inside a Gene_conversion_zone of a confident projection; . means not inferred (single pairs and ambiguous/unprojected chromosome pairs are never given a direction or zone). Unrelated to the A/B letters of {spe2}_subgenome (parental names sorted as text).\n"
        f"# Gene_conversion_signal_run: length of the zone's run of consecutive signal-colored pairs in a collinear chain, in genes (min of distinct species_a and species_b genes).\n"
        f"# Columns:\n"
        + "\t".join(header_cols) + "\n"
    )

    with open(output_path, "w") as fh:
        fh.write(header)
        for line in sorted_lines:
            parts = line.strip().split("\t")
            if len(parts) < 3:
                continue
            gene_a, gene_b, raw_color = parts[0], parts[1], parts[2]
            gff_a = dict_gff1.get(gene_a)
            gff_b = dict_gff2.get(gene_b)
            chr_a = gff_a[0] if gff_a else "."
            chr_b = gff_b[0] if gff_b else "."
            start_a = gff_a[1] if gff_a else "."
            end_a = gff_a[2] if gff_a else "."
            start_b = gff_b[1] if gff_b else "."
            end_b = gff_b[2] if gff_b else "."
            pair_key = f"{gene_a}:{gene_b}"
            color = (
                interpreted_color_dict.get(pair_key, raw_color)
                if interpreted_color_dict else raw_color
            )
            projection = (
                projection_map.get((chr_a, chr_b), ".")
                if projection_map else "."
            )

            source = pair_source_dict.get((gene_a, gene_b, raw_color), "?")
            display_source = source_map.get(source, source)
            if projection in ("primary", "homeologous"):
                zone_info = zone_lookup.get((gene_a, gene_b), (".", ".", "."))
            else:
                zone_info = (".", ".", ".")
            zid, zcp, zbr = zone_info
            he_direction = "."
            if zid != ".":
                if projection == "primary" and raw_color == "blue":
                    he_direction = f"{other}_to_{spe1}"
                elif projection == "homeologous" and raw_color == "red":
                    he_direction = f"{spe1}_to_{other}"
            subgenome = arh_subgenome_dict.get(gene_b, ".") if arh_subgenome_dict else "."
            fh.write(
                f"{gene_a}\t{gene_b}\t"
                f"{chr_a}\t{chr_b}\t"
                f"{start_a}\t{end_a}\t{start_b}\t{end_b}\t"
                f"{raw_color}\t{color}\t{projection}\t{display_source}\t{he_direction}\t"
                f"{zid}\t{zcp}\t{zbr}\t{subgenome}\n"
            )
    logger.info("Wrote unified output: %s (%d pairs)", output_path, total_pairs)
    return output_path


def warn_genes_not_in_gff(pair_lines: list, dict_gff1: dict, dict_gff2: dict) -> None:
    """One warning for the gene-tree genes of the pairs that are missing from their gene table
    (``--species_a_gff`` / ``--species_b_gff``); their pairs get chromosome "."."""
    missing, n_pairs = set(), 0
    for line in pair_lines:
        parts = line.strip().split("\t")
        if len(parts) < 3:
            continue
        absent = [g for g, table in ((parts[0], dict_gff1), (parts[1], dict_gff2)) if g not in table]
        missing.update(absent)
        n_pairs += bool(absent)
    if missing:
        names = sorted(missing)
        logger.warning(
            "HaploFinder: %d gene(s) of the gene trees are not in --species_a_gff / --species_b_gff "
            "(e.g. %s%s); their %d pair(s) are written with chromosome '.' and are not projected, "
            "scanned or drawn. Gene IDs must match exactly.",
            len(names), ", ".join(names[:5]), ", ..." if len(names) > 5 else "", n_pairs,
        )


def _warn_if_polyploid_is_species_a(lens_1: list, lens_2: list, spe1: str, spe2: str) -> None:
    """Warn when species_a has about 2-4x the chromosomes of species_b (roles look inverted).

    The projection and the exchange scan expect the diploid parent as
    ``--species_a`` and the polyploid as ``--species_b``; with the roles swapped
    no chromosome pair can be projected confidently.
    """
    n_1, n_2 = len(lens_1), len(lens_2)
    if n_1 > 1.5 * n_2 and _detect_mode(lens_2, lens_1)[0] == "intra":
        logger.warning(
            "--species_a %s has about 2-4x the chromosomes of --species_b %s: the polyploid looks like "
            "--species_a. HaploFinder expects the diploid parent as --species_a and the polyploid as "
            "--species_b; with the roles inverted the chromosome projections are not confident and no "
            "exchange zones are scanned.", spe1, spe2,
        )


def generate_dotplot(
    gff1, gff2, lens1, lens2, haplofinder_pairs, spe1, spe2,
    file_name, target_chr1=None, target_chr2=None, size=None,
    min_pairs: int = 10,
    min_shared_pairs: int = 5,
    min_conv_run: int = 5,
    pair_source_dict: dict = None,
    arh_subgenome_dict: dict = None,
    output_dir: str = ".",
    mode: str = "auto",
    chr_pair: str = None,
    chrs_per_subgenome: int = 10,
    homolog_pair_map: str = None,
    unscanned_pairs: set = None,
    other_parent: str = None,
):
    """Generate dotplot and scan for candidate conversion-like zones.

    ``unscanned_pairs`` (``(species_a gene, species_b gene)``, from
    ``process_gd_result``) are written and drawn but left out of the zone scan.
    ``other_parent`` names the non-species_a subgenome in
    ``Homeologous_exchange_direction`` (see ``write_unified_output``).

    The analysis (mode detection, chromosome-pair projections, conversion-zone
    scan and ``haplofinder_output.tsv``) always uses every chromosome of both
    lens files and every pair. ``target_chr1`` / ``target_chr2``
    (``--visual_chr_a`` / ``--visual_chr_b``) and ``chr_pair`` only choose what
    is drawn: the analysis outputs are the same with and without them.

    ``target_chr1`` / ``target_chr2`` are chromosome list files (one name per
    line). Either may be given alone; the other species then shows all its
    chromosomes.

    If chr_pair is specified (format "ChrA,ChrB", API only), the dotplot shows
    that single chromosome pair with larger dots and outlines the conversion
    zones of that pair.
    """
    # Resolve chr_pair filter
    chr_a_filter = None
    chr_b_filter = None
    if chr_pair:
        parts = chr_pair.split(",")
        if len(parts) == 2:
            chr_a_filter, chr_b_filter = parts[0].strip(), parts[1].strip()
            logger.info("Zoom mode: showing only %s <-> %s", chr_a_filter, chr_b_filter)

    plt.figure(figsize=(10, 10))
    root = plt.axes([0, 0, 1, 1])
    t1 = time.time()
    logger.info("Dotplot of %s starting", file_name)

    gff_1, dict_gff1 = read_gff(gff1, "--species_a_gff")
    gff_2, dict_gff2 = read_gff(gff2, "--species_b_gff")

    # Analysis: all chromosomes. Display: the --visual_chr_* subsets, if given.
    lens_1 = read_lens(lens1, option="--species_a_lens")
    lens_2 = read_lens(lens2, option="--species_b_lens")
    plot_lens_1 = read_lens(lens1, target_chr1, "--species_a_lens", "--visual_chr_a") if target_chr1 else lens_1
    plot_lens_2 = read_lens(lens2, target_chr2, "--species_b_lens", "--visual_chr_b") if target_chr2 else lens_2
    check_orders_within_lens(gff_1, lens_1, "--species_a_gff", "--species_a_lens")
    check_orders_within_lens(gff_2, lens_2, "--species_b_gff", "--species_b_lens")
    if target_chr1 and plot_lens_1:
        check_orders_within_lens(gff_1, plot_lens_1, "--species_a_gff", "--visual_chr_a")
    if target_chr2 and plot_lens_2:
        check_orders_within_lens(gff_2, plot_lens_2, "--species_b_gff", "--visual_chr_b")
    if bool(target_chr1) != bool(target_chr2):
        logger.info(
            "Only %s was given: the dotplot shows the listed %s chromosomes against all %s chromosomes.",
            "--visual_chr_a" if target_chr1 else "--visual_chr_b",
            spe1 if target_chr1 else spe2,
            spe2 if target_chr1 else spe1,
        )
    for option, subset, chr_file in (("--visual_chr_a", plot_lens_1, target_chr1),
                                     ("--visual_chr_b", plot_lens_2, target_chr2)):
        if chr_file and not subset:
            logger.warning("%s %s: none of the listed chromosomes is in the lens file; "
                           "that axis of the dotplot is empty.", option, chr_file)

    _warn_if_polyploid_is_species_a(lens_1, lens_2, spe1, spe2)

    # Resolve mode: auto-detect from donor/receiver chromosome counts
    if mode == "auto":
        mode, detected_n = _detect_mode(lens_1, lens_2)
        chrs_per_subgenome = detected_n
        logger.info("Mode resolved to: %s (chrs_per_subgenome=%d)", mode, chrs_per_subgenome)
    else:
        logger.info("Mode: %s (chrs_per_subgenome=%d)", mode, chrs_per_subgenome)

    raw_pair_colors = read_haplofinder_pairs(haplofinder_pairs)
    warn_genes_not_in_gff(haplofinder_pairs, dict_gff1, dict_gff2)
    interpreted_pair_colors, projection_map = infer_projection_color_map(
        raw_pair_colors, dict_gff1, dict_gff2, lens_1, lens_2,
        min_shared_pairs=min_shared_pairs,
    )

    # Only confident projections are eligible for conversion-zone scanning.
    if homolog_pair_map:
        homolog_pairs = read_homolog_pair_map(homolog_pair_map, lens_1, lens_2)
        logger.info("Using user-supplied chromosome-pair map: %s", homolog_pair_map)
    else:
        homolog_pairs = confident_projection_pairs(projection_map)
        logger.info(
            "Retained %d confident chromosome-pair projections for conversion scanning",
            len(homolog_pairs),
        )

    # Projection colors describe chromosome-level identity and are used for
    # the dotplot. Local conversion-like interruptions must instead be scanned
    # from the raw gene-tree colors, restricted to confident projections.
    scan_pair_colors = raw_pair_colors
    if unscanned_pairs:
        scan_pair_colors = {
            key: color for key, color in raw_pair_colors.items()
            if tuple(key.split(":", 1)) not in unscanned_pairs
        }
    gene_conversion_list = find_gene_conversion(
        scan_pair_colors, dict_gff1, dict_gff2, homolog_pairs,
        min_pairs=min_pairs,
        mode=mode,
    )

    sorted_pairs = find_gene_pair_info(
        gene_conversion_list, scan_pair_colors, dict_gff1, dict_gff2, file_name
    )
    # Extract 3-element tuples for conversion zone scanning
    result_conversion = [(g1, g2, c) for g1, g2, c, *_ in sorted_pairs]
    zone_records = find_conversion_zones_with_ids_to_file(
        result_conversion, dict_gff1, dict_gff2, mode=mode,
        chrs_per_subgenome=chrs_per_subgenome,
        projection_map=projection_map,
        min_run=min_conv_run,
    )

    # Write unified output if pair_source_dict is provided
    if pair_source_dict is not None:
        # Convert HaploFinder pairs to the format expected by write_unified_output.
        all_pairs_for_output = []
        for line in haplofinder_pairs:
            parts = line.strip().split("\t")
            if len(parts) >= 3:
                gene_a, gene_b, color = parts[0], parts[1], parts[2]
                gff_a = dict_gff1.get(gene_a)
                gff_b = dict_gff2.get(gene_b)
                if gff_a and gff_b:
                    chr_a, start_a = gff_a[0], gff_a[1]
                    chr_b, start_b = gff_b[0], gff_b[1]
                    try:
                        start_a_int = int(start_a)
                        start_b_int = int(start_b)
                        all_pairs_for_output.append((gene_a, gene_b, color, chr_a, start_a_int, chr_b, start_b_int))
                    except (ValueError, TypeError):
                        pass

        write_unified_output(
            haplofinder_pairs, pair_source_dict, all_pairs_for_output, zone_records,
            dict_gff1, dict_gff2, spe1, spe2,
            arh_subgenome_dict=arh_subgenome_dict,
            output_path=os.path.join(output_dir, "haplofinder_output.tsv"),
            interpreted_color_dict=interpreted_pair_colors,
            projection_map=projection_map,
            other_parent=other_parent,
        )

    # ── Display only from here on ──
    # Always draw raw gene-tree colors so local discordance and gene conversion
    # remain visible instead of being masked by chromosome-wide recoloring.
    plot_pair_colors = raw_pair_colors
    if chr_a_filter and chr_b_filter:
        # Zoom mode: draw a single chromosome pair
        lens_map1 = dict(lens_1)
        lens_map2 = dict(lens_2)
        if chr_a_filter in lens_map1 and chr_b_filter in lens_map2:
            plot_lens_1 = [[chr_a_filter, lens_map1[chr_a_filter]]]
            plot_lens_2 = [[chr_b_filter, lens_map2[chr_b_filter]]]
        plot_pair_colors = {
            k: v for k, v in raw_pair_colors.items()
            if dict_gff1.get(k.split(":")[0], [None])[0] == chr_a_filter
            and dict_gff2.get(k.split(":")[1], [None])[0] == chr_b_filter
        }
        # Increase dot size for zoomed view
        if size is None or size == 0.001:
            size = 0.005
        logger.info("Zoom filter: %d pairs on %s<->%s, dot_size=%.4f",
                    len(plot_pair_colors), chr_a_filter, chr_b_filter, size or 0.005)

    gl1, gl2 = 0.92, 0.92
    step_1 = plot_chr1(plot_lens_1, gl1, gl2, "", spe1)
    step_2 = plot_chr2(plot_lens_2, gl2, gl1, "", spe2)

    # Cache gene locations to avoid redundant GFF traversals
    gene_loc_1 = gene_location(gff_1, plot_lens_1, step_1)
    gene_loc_2 = gene_location(gff_2, plot_lens_2, step_2)

    gc.collect()
    if size:
        plot_dot(
            root, gene_loc_1, gene_loc_2, plot_pair_colors, size,
            dict_gff1, dict_gff2, mode, chrs_per_subgenome,
            homolog_pairs=homolog_pairs,
            projection_map=projection_map,
        )
    else:
        plot_dot(
            root, gene_loc_1, gene_loc_2, plot_pair_colors,
            dict_gff1=dict_gff1, dict_gff2=dict_gff2, mode=mode,
            chrs_per_subgenome=chrs_per_subgenome,
            homolog_pairs=homolog_pairs,
            projection_map=projection_map,
        )

    # ── Highlight conversion zones with rectangles (zoom mode) ──
    has_zoom_zones = False
    if chr_a_filter and chr_b_filter and zone_records:
        # Collect zone spans grouped by zone_id
        from collections import defaultdict as _dd
        zone_spans = _dd(lambda: [None, None, None, None])  # min_x,max_x,min_y,max_y
        for rec in zone_records:
            if rec["contig1"] != chr_a_filter or rec["contig2"] != chr_b_filter:
                continue
            g1, g2 = rec["gene1"], rec["gene2"]
            if g1 not in gene_loc_1 or g2 not in gene_loc_2:
                continue
            # Same transform as plot_dot: species B on x from 0.05, species A on y down from 0.95.
            x = 0.05 + gene_loc_2[g2]
            y = 0.95 - gene_loc_1[g1]
            if x is not None and y is not None:
                zid = rec["zone_id"]
                cur = zone_spans[zid]
                zone_spans[zid] = [
                    min(cur[0], x) if cur[0] is not None else x,
                    max(cur[1], x) if cur[1] is not None else x,
                    min(cur[2], y) if cur[2] is not None else y,
                    max(cur[3], y) if cur[3] is not None else y,
                ]
        for zid, (xmin, xmax, ymin, ymax) in zone_spans.items():
            if None not in (xmin, xmax, ymin, ymax):
                rect = mpatches.Rectangle(
                    (xmin, ymin), xmax - xmin, ymax - ymin,
                    linewidth=1.5, edgecolor="orange", facecolor="none",
                    linestyle="--", alpha=0.8, zorder=4,
                )
                root.add_patch(rect)
                has_zoom_zones = True

    root.set_xlim(-0.07, 1.01)
    root.set_ylim(-0.04, 1.08)
    root.set_axis_off()
    fig = plt.gcf()
    plotted_a = {r[0] for r in plot_lens_1}
    plotted_b = {r[0] for r in plot_lens_2}
    has_confident_proj = any(
        ca in plotted_a and cb in plotted_b and proj in ("primary", "homeologous")
        for (ca, cb), proj in projection_map.items()
    )
    if has_confident_proj:
        red_label = "Speciation / Ortholog (raw; primary expected)"
        blue_label = "Duplication / Paralog (raw; homeologous expected)"
    else:
        red_label = "Speciation / Ortholog (raw gene-tree color)"
        blue_label = "Duplication / Paralog (raw gene-tree color)"
    legend_handles = [
        Line2D([], [], ls="", marker="o", markersize=6, color="red", alpha=0.85,
               label=red_label),
        Line2D([], [], ls="", marker="o", markersize=6, color="blue", alpha=0.85,
               label=blue_label),
    ]
    if has_zoom_zones:
        legend_handles.append(
            mpatches.Patch(
                edgecolor="orange", facecolor="none", linestyle="--", linewidth=1.5,
                label="Candidate exchange zone",
            )
        )
    fig.legend(
        handles=legend_handles,
        loc="lower center",
        bbox_to_anchor=(0.52, 0.0),
        ncol=len(legend_handles),
        frameon=False,
        prop={"family": _preferred_sans_font(), "size": 10},
    )
    out_prefix = os.path.join(output_dir, os.path.basename(file_name))
    from phylotracer.figure_io import save_matplotlib_figure

    save_matplotlib_figure(
        fig,
        out_prefix + "_dotplot",
        dpi=500,
        bbox_inches="tight",
        pad_inches=0.15,
    )
    plt.close(fig)  # Free memory after saving
    logger.info("%s dotplot finished in %.1fs", file_name, time.time() - t1)


# ======================================================
# Section 4: Alignment Labeling  (unchanged interface)
# ======================================================


def assign_colors_by_alignment(
    alignments: Dict[str, List[Tuple[str, str]]],
    alignment_scores: Dict[Tuple[str, str], float]
) -> List[str]:
    """Assign colors to gene pairs based on alignment quality.

    Parameters
    ----------
    alignments : dict
        Mapping from alignment ID to list of (gene_a, gene_b) pairs
    alignment_scores : dict
        Mapping from (gene_a, gene_b) to alignment score

    Returns
    -------
    list
        Sorted list of "gene_a\tgene_b\tcolor" strings
    """
    gene_to_alignments: Dict[str, list] = defaultdict(list)
    for alignment, gene_pairs in alignments.items():
        for gene_a, gene_b in gene_pairs:
            gene_to_alignments[gene_a].append((alignment, gene_b))

    result = set()
    gene_pair_set = set()
    for gene_a, aln_list in gene_to_alignments.items():
        aln_list.sort(key=lambda x: alignment_scores[x[0]], reverse=True)
        for i, (alignment, gene_b) in enumerate(aln_list):
            color = "red" if i == 0 else "blue"
            gene_pair = f"{gene_a}\t{gene_b}"
            if gene_pair not in gene_pair_set:
                result.add(f"{gene_pair}\t{color}")
                gene_pair_set.add(gene_pair)
    return sorted(result)


# ======================================================
# Section 5: Duplication and Orthology Detection
# ======================================================


def generate_combinations(list1: List[str], list2: List[str]) -> List[Tuple[str, str]]:
    return [(e1, e2) for e1 in list1 for e2 in list2]


def get_ortholog_pairs_by_species(t, sp1: str, sp2: str) -> List[Tuple[str, str]]:
    def get_sps_info(node) -> Dict[str, List[str]]:
        sp_count: Dict[str, list] = defaultdict(list)
        for leaf in node.get_leaf_names():
            sp_count[leaf.split("_")[0]].append(leaf)
        return sp_count

    children = t.get_children()
    if len(children) < 2:
        return []
    child_infos = [get_sps_info(c) for c in children]
    pairs: List[Tuple[str, str]] = []
    for i, dic_i in enumerate(child_infos):
        sp1_genes = dic_i.get(sp1, [])
        if not sp1_genes:
            continue
        for j, dic_j in enumerate(child_infos):
            if i == j:
                continue
            sp2_genes = dic_j.get(sp2, [])
            if sp2_genes:
                pairs.extend(generate_combinations(sp1_genes, sp2_genes))
    return pairs


def resolve_polytomy_marking_new_nodes(tree) -> None:
    """Resolve polytomies and mark the nodes ete3 inserts (``pt_inserted``).

    Inserted nodes are arbitrary resolutions, not observed bipartitions, so they
    must never count as supported duplication or speciation nodes. Without the
    mark the tree-level support rule could read an inserted root child next to a
    leaf as the (fully supported) terminal edge.
    """
    for node in tree.traverse():
        node.add_feature("pt_original", True)
    tree.resolve_polytomy(recursive=True, default_dist=0.0)
    for node in tree.traverse():
        if not getattr(node, "pt_original", False):
            node.add_feature("pt_inserted", True)


def _supported(node, cutoff, scale) -> bool:
    """Tree-level support check that rejects nodes inserted by polytomy resolution.

    A positive cutoff rejects unknown support. A nonpositive cutoff disables this check.
    """
    if getattr(node, "pt_inserted", False):
        return False
    return cutoff <= 0 or support_passes(node, cutoff, scale)


def _ancestor_finder(tree):
    """``tree.get_common_ancestor`` of gene names for a tree that does not change (same node, same errors)."""
    index = _NodeIndex(tree)


    def common_ancestor(names):
        names = list(names)
        # ETE treats a single distinct target as a query with the root.
        if any(type(n) is not str for n in names) or len(set(names)) < 2:
            return tree.get_common_ancestor(names)
        node = index.ancestor_of_names(names)
        return node if node is not None else tree.get_common_ancestor(names)

    return common_ancestor


def _build_tree_species_cache(Phylo_t, sp1: str, sp2: str) -> Optional[dict]:
    """Single-pass postorder + BFS event cache matching ete3.get_descendant_evol_events().

    Returns None if the tree is non-binary or contains duplicate leaf names so callers
    can fall back to the legacy ete3 path with identical behavior.
    """
    root_children = Phylo_t.children
    if len(root_children) != 2:
        return None

    ete_sp: Dict[object, set] = {}
    prefix_sp: Dict[object, set] = {}
    sp1_leaves: Dict[object, List[str]] = {}
    sp2_leaves: Dict[object, List[str]] = {}
    leaf_count: Dict[object, int] = {}
    seen_leaf_names = set()

    for node in Phylo_t.traverse("postorder"):
        children = node.children
        if not children:
            name = node.name
            if name in seen_leaf_names:
                return None
            seen_leaf_names.add(name)
            ete_sp[node] = {node.species}
            pref = name.split("_")[0]
            prefix_sp[node] = {pref}
            sp1_leaves[node] = [name] if pref == sp1 else []
            sp2_leaves[node] = [name] if pref == sp2 else []
            leaf_count[node] = 1
        elif len(children) == 2:
            c0, c1 = children
            ete_sp[node] = ete_sp[c0] | ete_sp[c1]
            prefix_sp[node] = prefix_sp[c0] | prefix_sp[c1]
            sp1_leaves[node] = sp1_leaves[c0] + sp1_leaves[c1]
            sp2_leaves[node] = sp2_leaves[c0] + sp2_leaves[c1]
            leaf_count[node] = leaf_count[c0] + leaf_count[c1]
        else:
            return None

    # Exact BFS order of ete3.phylo.spoverlap.get_evol_events_from_root
    events_bfs = []
    for node in Phylo_t.traverse("levelorder"):
        children = node.children
        if len(children) == 2:
            c0, c1 = children
            is_dup = not ete_sp[c0].isdisjoint(ete_sp[c1])
            events_bfs.append((node, is_dup))

    return {
        "ete_sp": ete_sp,
        "prefix_sp": prefix_sp,
        "sp1_leaves": sp1_leaves,
        "sp2_leaves": sp2_leaves,
        "leaf_count": leaf_count,
        "events_bfs": events_bfs,
    }


def _speciation_lca_sides(
    species_tree,
    sp1: str,
    sp2: str,
    other_parents: Optional[set] = None,
) -> Optional[Tuple[set, set]]:
    """Return ``(sp1_side, sp2_side)`` species sets for the species-tree LCA of ``(sp1, sp2)``.

    When ``other_parents`` is provided (e.g. from ``--parental_sps`` excluding
    ``sp1`` and ``sp2``), those other parental species are removed from
    ``sp2_side`` so that a hybrid gene clustering solely with the other parent
    is not misclassified as an ortholog of ``sp1`` at the ``(sp1, sp2)`` LCA.
    """
    if species_tree is None:
        return None
    leaf_names = set(species_tree.get_leaf_names())
    if sp1 not in leaf_names or sp2 not in leaf_names:
        return None
    lca = species_tree.get_common_ancestor(sp1, sp2)
    children = lca.get_children()
    if len(children) < 2:
        return None
    sp1_side = None
    sp2_side = None
    for child in children:
        c_leaves = set(child.get_leaf_names())
        if sp1 in c_leaves:
            sp1_side = c_leaves
        if sp2 in c_leaves:
            sp2_side = c_leaves
    if sp1_side is None or sp2_side is None or sp1_side is sp2_side:
        return None
    if other_parents:
        excl = set(other_parents) - {sp1, sp2}
        sp2_side = sp2_side - excl
    return sp1_side, sp2_side


def collect_speciation_pairs(
    Phylo_t,
    sp1: str,
    sp2: str,
    new_named_gene2gene_dic: dict,
    processed_lines: list,
    written_results: set,
    pair_support: float = 50,
    _tree_cache: Optional[dict] = None,
    _scale: Optional[float] = None,
    allowed_sides: Optional[Tuple[set, set]] = None,
) -> None:
    """Collect speciation-based ortholog pairs from phylogenetic tree.

    Parameters
    ----------
    Phylo_t : PhyloTree
        Annotated phylogenetic tree
    sp1, sp2 : str
        Species identifiers to compare
    new_named_gene2gene_dic : dict
        Mapping from renamed genes to original gene IDs
    processed_lines : list
        Output list to append gene pairs
    written_results : set
        Set to track already written pairs
    pair_support : float
        Minimum support value for pair nodes
    allowed_sides : tuple of (set, set), optional
        Species sets ``(sp1_side, sp2_side)`` from the species-tree LCA of
        ``(sp1, sp2)``. When provided, a speciation node's child containing
        ``sp1`` must have all its species within ``sp1_side`` and the child
        containing ``sp2`` must have all its species within ``sp2_side``,
        allowing close-relative multi-species LCAs while rejecting outgroups
        and cross-parent topologies.
    """
    scale = infer_support_scale(Phylo_t) if _scale is None else _scale
    sp1_side, sp2_side = allowed_sides if allowed_sides is not None else (None, None)
    cache = _tree_cache if _tree_cache is not None else _build_tree_species_cache(Phylo_t, sp1, sp2)
    if cache is not None:
        prefix_sp = cache["prefix_sp"]
        sp1_leaves = cache["sp1_leaves"]
        sp2_leaves = cache["sp2_leaves"]
        for spec_node, is_dup in cache["events_bfs"]:
            if is_dup:
                continue
            c0, c1 = spec_node.children
            pairs = []
            if sp1_leaves[c0] and sp2_leaves[c1]:
                if allowed_sides is None or (prefix_sp[c0] <= sp1_side and prefix_sp[c1] <= sp2_side):
                    pairs.extend(generate_combinations(sp1_leaves[c0], sp2_leaves[c1]))
            if sp1_leaves[c1] and sp2_leaves[c0]:
                if allowed_sides is None or (prefix_sp[c1] <= sp1_side and prefix_sp[c0] <= sp2_side):
                    pairs.extend(generate_combinations(sp1_leaves[c1], sp2_leaves[c0]))
            if not pairs:
                continue
            # For every cross-child pair of spec_node, its LCA is spec_node itself.
            if not _supported(spec_node, pair_support, scale):
                continue
            for gene1, gene2 in pairs:
                token = f"S:{gene1}-{gene2}"
                if token not in written_results:
                    gene_a = new_named_gene2gene_dic[gene1]
                    gene_b = new_named_gene2gene_dic[gene2]
                    processed_lines.append(f"{gene_a}\t{gene_b}\tred\n")
                    written_results.add(token)
        return

    events = Phylo_t.get_descendant_evol_events()
    common_ancestor = _ancestor_finder(Phylo_t)
    for event in events:
        if event.etype != "S":
            continue
        event_nodes = set(event.in_seqs) | set(event.out_seqs)
        spec_node = common_ancestor(event_nodes)
        children = spec_node.get_children()
        if len(children) < 2:
            continue
        child_sp_sets = [get_species_set(c) for c in children]
        child_leaves = []
        for c in children:
            sp_map: Dict[str, List[str]] = defaultdict(list)
            for leaf in c.get_leaf_names():
                sp_map[leaf.split("_")[0]].append(leaf)
            child_leaves.append(sp_map)
        cand_pairs: List[Tuple[str, str]] = []
        for i, sp_i in enumerate(child_sp_sets):
            g1_list = child_leaves[i].get(sp1, [])
            if not g1_list:
                continue
            if allowed_sides is not None and not (sp_i <= sp1_side):
                continue
            for j, sp_j in enumerate(child_sp_sets):
                if i == j:
                    continue
                g2_list = child_leaves[j].get(sp2, [])
                if not g2_list:
                    continue
                if allowed_sides is not None and not (sp_j <= sp2_side):
                    continue
                cand_pairs.extend(generate_combinations(g1_list, g2_list))
        for gene1, gene2 in cand_pairs:
            pair_node = common_ancestor([gene1, gene2])
            if _supported(pair_node, pair_support, scale):
                gene_a = new_named_gene2gene_dic[gene1]
                gene_b = new_named_gene2gene_dic[gene2]
                # One row per ortholog pair (not per species_b gene), so that
                # every paralog of either species keeps its ortholog and the
                # output does not depend on which species is species_a.
                token = f"S:{gene1}-{gene2}"
                if token not in written_results:
                    processed_lines.append(f"{gene_a}\t{gene_b}\tred\n")
                    written_results.add(token)


def collect_duplication_nodes_legacy(
    Phylo_t,
    sp1: str,
    sp2: str,
    support_value: float = 50,
    _tree_cache: Optional[dict] = None,
    _scale: Optional[float] = None,
) -> list:
    """Collect duplication nodes from phylogenetic tree.

    Parameters
    ----------
    Phylo_t : PhyloTree
        Annotated phylogenetic tree
    sp1, sp2 : str
        Species identifiers to filter
    support_value : float
        Minimum support threshold for nodes

    Returns
    -------
    list
        List of duplication nodes meeting criteria
    """
    dup_node_list = []
    scale = infer_support_scale(Phylo_t) if _scale is None else _scale
    cache = _tree_cache if _tree_cache is not None else _build_tree_species_cache(Phylo_t, sp1, sp2)
    if cache is not None:
        prefix_sp = cache["prefix_sp"]
        for dup_node, is_dup in cache["events_bfs"]:
            if not is_dup:
                continue
            if not _supported(dup_node, support_value, scale):
                continue
            child1, child2 = dup_node.children
            if not (
                _supported(child1, support_value, scale)
                and _supported(child2, support_value, scale)
            ):
                continue
            sp_set = prefix_sp[dup_node]
            if sp1 in sp_set and sp2 in sp_set:
                dup_node_list.append(dup_node)
        return dup_node_list

    events = Phylo_t.get_descendant_evol_events()
    common_ancestor = _ancestor_finder(Phylo_t)
    for event in events:
        if event.etype != "D":
            continue
        event_nodes = set(event.in_seqs) | set(event.out_seqs)
        dup_node = common_ancestor(event_nodes)
        if not _supported(dup_node, support_value, scale):
            continue
        children = dup_node.get_children()
        if len(children) != 2:
            continue
        child1, child2 = children
        if not (
            _supported(child1, support_value, scale)
            and _supported(child2, support_value, scale)
        ):
            continue
        sp_set = get_species_set(dup_node)
        if sp1 in sp_set and sp2 in sp_set:
            dup_node_list.append(dup_node)
    return dup_node_list


def find_independent_dup_nodes(dup_node_list: list) -> list:
    """Duplication nodes that are not nested inside one another.

    Nodes are visited from the smallest; a node is kept unless it contains, or
    lies inside, an already kept node, so for nested duplications the innermost
    one is used and every independent duplication contributes pairs. (Earlier
    versions kept only the nodes with the minimum leaf count of the whole tree,
    dropping larger independent duplications.)
    """
    if not dup_node_list:
        return []
    prepared = []
    for node in dup_node_list:
        leaf_names = node.get_leaf_names()
        prepared.append((len(leaf_names), sorted(leaf_names), set(leaf_names), node))
    prepared.sort(key=lambda item: (item[0], item[1]))
    kept = []
    kept_leaves = set()
    for _, _, leaves, node in prepared:
        if len({ln.split("_")[0] for ln in leaves}) == 1:
            continue
        if not leaves.isdisjoint(kept_leaves):
            continue
        kept.append(node)
        kept_leaves.update(leaves)
    return kept


# ======================================================
# Section 6a: Chromosome Homolog Pair Inference
#             Replaces the hard-coded chr1*ratio==chr2 rule
# ======================================================


def infer_homolog_pairs_from_collinearity(
    dict_gd: dict,
    dict_gff1: dict,
    dict_gff2: dict,
    lens_1: list,
    lens_2: list,
    min_shared_pairs: int = 5,
) -> List[Tuple[str, str]]:
    """Infer supported chromosome-pair projections from collinear gene-pair coverage.

    Method
    ------
    For every (chr_a, chr_b) combination, count how many gene pairs from
    dict_gd map to that combination. For each donor chromosome, dense target
    projections are retained as candidate same-subgenome or homeologous
    partners for downstream dotplot interpretation.

    This is a coverage-based proxy for synteny; it requires no assumption
    about chromosome-naming conventions.

    Parameters
    ----------
    dict_gd : dict
        Gene-pair → color mapping (output of read_haplofinder_pairs).
    dict_gff1, dict_gff2 : dict
        Gene → [chr, start, end, …] mappings from read_gff.
    lens_1, lens_2 : list
        [[chr, length], …] lists from read_lens.
    min_shared_pairs : int
        Minimum gene pairs required for a chromosome pair to be retained as a
        supported projection.

    Returns
    -------
    List of (chr_a, chr_b) tuples representing supported chromosome-pair projections.
    """
    chrs_1 = {row[0] for row in lens_1}
    chrs_2 = {row[0] for row in lens_2}

    # Count gene pairs per (chr_a, chr_b) combination
    pair_count: Dict[Tuple[str, str], int] = defaultdict(int)
    for pair_key in dict_gd:
        gene_a, gene_b = pair_key.split(":", 1)
        gff_a = dict_gff1.get(gene_a)
        gff_b = dict_gff2.get(gene_b)
        if gff_a and gff_b:
            chr_a, chr_b = gff_a[0], gff_b[0]
            if chr_a in chrs_1 and chr_b in chrs_2:
                pair_count[(chr_a, chr_b)] += 1

    # For each chr_a: best chr_b by count
    best_b_for_a: Dict[str, Tuple[str, int]] = {}
    for (chr_a, chr_b), cnt in pair_count.items():
        if chr_a not in best_b_for_a or cnt > best_b_for_a[chr_a][1]:
            best_b_for_a[chr_a] = (chr_b, cnt)

    # For each chr_b: best chr_a by count
    best_a_for_b: Dict[str, Tuple[str, int]] = {}
    for (chr_a, chr_b), cnt in pair_count.items():
        if chr_b not in best_a_for_b or cnt > best_a_for_b[chr_b][1]:
            best_a_for_b[chr_b] = (chr_a, cnt)

    # Reciprocal pairs + minimum coverage filter.
    # A pair (chr_a, chr_b) is accepted when BOTH directions meet min_shared_pairs.
    # This is more permissive than requiring chr_a to be the single best hit for
    # chr_b, which would miss legitimate homeolog pairs in allopolyploids where
    # one chr_a has synteny with both chr_b (same-subgenome) and chr_b+n
    # (cross-subgenome homeolog).
    homolog_pairs = []
    seen_pairs: set = set()
    for (chr_a, chr_b), cnt_ab in pair_count.items():
        if cnt_ab < min_shared_pairs:
            continue
        if (chr_a, chr_b) in seen_pairs or (chr_b, chr_a) in seen_pairs:
            continue
        # Symmetric coverage check: the reverse direction must also meet threshold
        cnt_ba = pair_count.get((chr_b, chr_a), 0)
        if cnt_ba >= min_shared_pairs or cnt_ab >= min_shared_pairs:
            homolog_pairs.append((chr_a, chr_b))
            seen_pairs.add((chr_a, chr_b))
            logger.info(
                "Homolog pair inferred: %s <-> %s  (shared pairs fwd=%d rev=%d)",
                chr_a, chr_b, cnt_ab, cnt_ba,
            )

    if not homolog_pairs:
        logger.warning(
            "No supported chromosome-pair projections could be inferred "
            "(min_shared_pairs=%d). Consider lowering --min_shared_pairs.",
            min_shared_pairs,
        )
    return homolog_pairs


#: Header lines accepted by ``read_homolog_pair_map`` (first line only, case-insensitive).
HOMOLOG_PAIR_MAP_HEADERS = frozenset({
    ("chr_a", "chr_b"), ("chrom_a", "chrom_b"), ("chromosome_a", "chromosome_b"),
})


def read_homolog_pair_map(
    map_path: str,
    lens_1: list = None,
    lens_2: list = None,
) -> List[Tuple[str, str]]:
    """Read a user-supplied chromosome-pair map for dotplot interpretation.

    Expected format: one pair per line, with at least two tab-separated columns:

        chr_a    chr_b

    Blank lines and comment lines starting with ``#`` are ignored. Header
    rule: only the first other line can be a header, and only when its two
    columns are, ignoring case, ``chr_a``/``chr_b``, ``chrom_a``/``chrom_b`` or
    ``chromosome_a``/``chromosome_b`` (and, when lens lists are given, the two
    names are not chromosomes of them). Every other line is a pair; earlier
    versions also dropped lines such as ``chr1<TAB>chr2`` as headers.
    """
    valid_a = {row[0] for row in lens_1} if lens_1 else None
    valid_b = {row[0] for row in lens_2} if lens_2 else None
    homolog_pairs: List[Tuple[str, str]] = []
    first_line = True

    with open(map_path, encoding="utf-8-sig") as handle:
        for line_no, raw in enumerate(handle, start=1):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            parts = raw.rstrip("\n").split("\t")
            if len(parts) < 2:
                parts = line.split()
            if len(parts) < 2:
                raise ValueError(
                    f"Invalid chromosome-pair line {line_no} in {map_path}: {raw.rstrip()}"
                )
            chr_a, chr_b = parts[0].strip(), parts[1].strip()
            is_first, first_line = first_line, False
            if (
                is_first
                and (chr_a.lower(), chr_b.lower()) in HOMOLOG_PAIR_MAP_HEADERS
                and not (valid_a is not None and chr_a in valid_a)
                and not (valid_b is not None and chr_b in valid_b)
            ):
                continue
            if valid_a is not None and chr_a not in valid_a:
                raise ValueError(
                    f"Chromosome {chr_a} from {map_path} not present in donor lens"
                )
            if valid_b is not None and chr_b not in valid_b:
                raise ValueError(
                    f"Chromosome {chr_b} from {map_path} not present in target lens"
                )
            homolog_pairs.append((chr_a, chr_b))

    if not homolog_pairs:
        raise ValueError(f"No chromosome pairs found in {map_path}")
    logger.info("Loaded %d chromosome pairs from %s", len(homolog_pairs), map_path)
    return homolog_pairs


# ======================================================
# Section 6b: Gene Conversion Detection  (corrected)
# ======================================================


#: Largest step, in genes on either genome (all genes of the gene table count,
#: not only genes with pairs), between consecutive pairs of one collinear chain
#: used by the conversion-zone scanner. 50 genes is about 2 Mb in peanut.
CONV_MAX_GAP_GENES = 50


def find_gene_conversion(
    dict_gd: dict,
    dict_gff1: dict,
    dict_gff2: dict,
    homolog_pairs: List[Tuple[str, str]],
    min_pairs: int = 10,
    mode: str = "auto",
) -> list:
    """Collect the chromosome pairs to scan for candidate conversion-like zones.

    A zone is defined downstream (``find_conversion_zones_with_ids_to_file``)
    as a local run of signal-colour pairs inside a collinear chain whose
    background has the expected colour. This function therefore does not
    require chromosome-wide blue enrichment: such a filter would discard the
    expected red-dominant chromosome pairs before local runs can be scanned.

    Parameters
    ----------
    homolog_pairs : list of (chr_a, chr_b)
        Chromosome pairs eligible for scanning: the confident projections
        returned by ``confident_projection_pairs``, or the pairs read by
        ``read_homolog_pair_map`` when ``generate_dotplot`` is given a map.
    min_pairs : int
        Minimum number of gene pairs on a chromosome pair to scan it
        (``--min_conv_pairs``).
    """
    # dict_gd holds each pair under both "a:b" and "b:a" (read_haplofinder_pairs);
    # count every gene pair once and group by chromosome pair in one pass.
    seen_pairs = set()
    n_blue = 0
    chr_pairs_lookup: Dict[Tuple[str, str], List[Tuple[str, str, str]]] = defaultdict(list)
    for pair_key, color in dict_gd.items():
        if color not in ("red", "blue"):
            continue
        gene_a, gene_b = pair_key.split(":", 1)
        canon = (gene_a, gene_b) if gene_a <= gene_b else (gene_b, gene_a)
        if canon not in seen_pairs:
            seen_pairs.add(canon)
            if color == "blue":
                n_blue += 1
        gff_a = dict_gff1.get(gene_a)
        gff_b = dict_gff2.get(gene_b)
        if gff_a and gff_b:
            chr_pairs_lookup[(gff_a[0], gff_b[0])].append((gene_a, gene_b, color))
    total_global = len(seen_pairs)
    bg_blue_rate = n_blue / total_global if total_global > 0 else 0.0
    logger.info(
        "Genome-wide blue rate: %.3f  (total pairs=%d)", bg_blue_rate, total_global
    )

    block_list = []
    for chr_a, chr_b in homolog_pairs:
        pairs = chr_pairs_lookup.get((chr_a, chr_b), [])
        red_count = sum(1 for _, _, c in pairs if c == "red")
        blue_count = sum(1 for _, _, c in pairs if c == "blue")
        total = red_count + blue_count

        if total < min_pairs:
            logger.debug(
                "Skipping %s<->%s: only %d pairs (min_pairs=%d)",
                chr_a, chr_b, total, min_pairs,
            )
            continue

        red_ratio = red_count / total
        blue_ratio = blue_count / total

        block = dict(
            chr_a=chr_a, chr_b=chr_b,
            red_count=red_count, blue_count=blue_count,
            red_ratio=red_ratio, blue_ratio=blue_ratio,
        )
        logger.info(
            "%s<->%s  red=%d blue=%d  blue_ratio=%.3f  queued for conversion-zone scan",
            chr_a, chr_b, red_count, blue_count, blue_ratio,
        )
        block_list.append(block)

    return block_list


def find_gene_pair_info(
    gene_conversion_list: list,
    dict_gd: dict,
    dict_gff1: dict,
    dict_gff2: dict,
    file_label: str,
) -> list:
    """Collect the gene pairs of the chromosome pairs queued for zone scanning.

    Pairs are sorted by (chr_a, start_a, chr_b, start_b), i.e. along
    species_a, with species_b position only as a tie-breaker. This order is
    not collinear on species_b; ``find_conversion_zones_with_ids_to_file``
    builds collinear chains from it before scanning.
    """
    # Build set of target chromosome pairs for faster filtering
    target_chr_pairs = {(block["chr_a"], block["chr_b"]) for block in gene_conversion_list}

    sort_lst = []
    for pair_key, color in dict_gd.items():
        gene_a, gene_b = pair_key.split(":", 1)
        info_a = dict_gff1.get(gene_a)
        info_b = dict_gff2.get(gene_b)
        if not info_a or not info_b:
            continue

        chr_a, chr_b = info_a[0], info_b[0]
        if (chr_a, chr_b) not in target_chr_pairs:
            continue

        try:
            start_a = int(info_a[1])
            start_b = int(info_b[1])
        except (TypeError, ValueError):
            continue
        sort_lst.append((gene_a, gene_b, color, chr_a, start_a, chr_b, start_b))

    sort_lst.sort(key=lambda x: (x[3], x[4], x[5], x[6]))
    return sort_lst


def _gene_ranks(dict_gff: dict) -> Dict[str, int]:
    """Rank of every gene along its chromosome (0-based, by start, end, id)."""
    by_chr: Dict[str, list] = defaultdict(list)
    for gene, info in dict_gff.items():
        if not info:
            continue
        try:
            start, end = int(info[1]), int(info[2])
        except (TypeError, ValueError, IndexError):
            continue
        by_chr[info[0]].append((start, end, gene))
    ranks: Dict[str, int] = {}
    for rows in by_chr.values():
        rows.sort()
        for rank, (_, _, gene) in enumerate(rows):
            ranks[gene] = rank
    return ranks


def _chromosome_last_rank(ranks: Dict[str, int], dict_gff: dict) -> Dict[str, int]:
    last: Dict[str, int] = {}
    for gene, rank in ranks.items():
        chrom = dict_gff[gene][0]
        if rank > last.get(chrom, -1):
            last[chrom] = rank
    return last


def collinear_chains(points: list, max_gap: int = CONV_MAX_GAP_GENES) -> List[list]:
    """Split the pairs of one chromosome pair into collinear chains.

    ``points`` is a list of (rank_a, rank_b) gene ranks. Pairs are visited in
    species_a order (rank_a, then rank_b); a pair extends the chain whose last
    pair is at most ``max_gap`` genes away on BOTH genomes (nearest such chain,
    by the summed rank distance; either orientation on species_b), otherwise it
    starts a new chain. Returns lists of indices into ``points``, each in chain
    order.
    """
    order = sorted(range(len(points)), key=lambda i: (points[i][0], points[i][1], i))
    chains: List[list] = []
    active: List[int] = []
    for idx in order:
        ra, rb = points[idx]
        active = [c for c in active if ra - points[chains[c][-1]][0] <= max_gap]
        best = None
        for c in active:
            la, lb = points[chains[c][-1]]
            da, db = ra - la, abs(rb - lb)
            if da <= max_gap and db <= max_gap:
                score = da + db
                if best is None or score < best[0]:
                    best = (score, c)
        if best is None:
            chains.append([idx])
            active.append(len(chains) - 1)
        else:
            chains[best[1]].append(idx)
    return chains


def find_conversion_zones_with_ids_to_file(
    data: list,
    dict_gff1: dict,
    dict_gff2: dict,
    output_file: str = "gene_conversion.txt",
    mode: str = "auto",
    chrs_per_subgenome: int = 10,
    projection_map: dict = None,
    min_run: int = 5,
    max_gap: int = CONV_MAX_GAP_GENES,
    terminal_zones: bool = True,
    barriers=(),
) -> list:
    """Scan for candidate conversion-like zones (not independently validated).

    Rule, per chromosome pair: the pairs are split into collinear chains
    (``collinear_chains``: consecutive pairs of a chain are at most
    ``max_gap`` genes apart on BOTH genomes). Within a chain, a zone is a run
    of consecutive signal-colour pairs whose length, counted as
    min(distinct species_a genes, distinct species_b genes), is at least
    ``min_run`` (``--min_conv_run``), with at least one background-colour pair
    of the same chain immediately before AND after it; at a chromosome end
    (the run ends its chain and that chain end lies within ``max_gap`` genes
    of the first or last gene of the species_b chromosome) background on the
    other side suffices, provided the chain runs away from that chromosome
    end (``terminal_zones``). Background/signal
    colours: red/blue on a primary projection (speciation pairs expected),
    blue/red on a homeologous one; without a projection, from the mode and
    chromosome numbers as before. No significance test is made. A zone record
    lists the signal pairs plus the flanking background pair on each side
    that has one.

    Blind spots: a run that reaches a chain end away from a chromosome end
    (a break in collinearity) has background on one side only and is not
    reported; a run covering a whole chain is not reported; only the
    chromosome pairs passed in are scanned; regions without gene pairs cannot
    be seen.
    """
    ranks_a = _gene_ranks(dict_gff1)
    ranks_b = _gene_ranks(dict_gff2)
    last_b = _chromosome_last_rank(ranks_b, dict_gff2) if terminal_zones else {}

    def _colours(chrom1: str, chrom2: str):
        chr_b_num = _normalize_chr_num(chrom2)
        projection = (projection_map or {}).get((chrom1, chrom2))
        if projection in ("primary", "homeologous"):
            # The inferred projection says which background to expect: speciation
            # (red) pairs on the donor's own subgenome, duplication (blue) pairs on
            # the other one. Chromosome numbers alone get this wrong when the
            # B-parent is species_a.
            return ("red", "blue") if projection == "primary" else ("blue", "red")
        if mode == "inter":
            return "blue", "red"
        if chr_b_num is None:
            return None
        if 1 <= chr_b_num <= chrs_per_subgenome:
            return "red", "blue"
        if chrs_per_subgenome + 1 <= chr_b_num <= 2 * chrs_per_subgenome:
            return "blue", "red"
        return None

    def _run_length(pairs: list) -> int:
        return min(len({g1 for g1, _, _ in pairs}), len({g2 for _, g2, _ in pairs}))

    # ── Group pairs by chromosome pair (keep their global indices) ──────────
    chr_groups: Dict[Tuple[str, str], list] = defaultdict(list)
    for global_idx, (g1, g2, c) in enumerate(data):
        gff1 = dict_gff1.get(g1)
        gff2 = dict_gff2.get(g2)
        if gff1 and gff2 and g1 in ranks_a and g2 in ranks_b:
            chr_groups[(gff1[0], gff2[0])].append((global_idx, g1, g2, c))

    blocked = defaultdict(lambda: ([], []))
    for a, b in barriers:
        ab = blocked[dict_gff1[a][0], dict_gff2[b][0]]
        ab[0].append(ranks_a[a])
        ab[1].append(ranks_b[b])
    for axes in blocked.values():
        for axis in axes:
            axis.sort()

    all_conversion_zones = []  # (zone_id, global indices, signal run in genes)
    zone_id = 1
    for (chrom1, chrom2), indexed_pairs in chr_groups.items():
        colours = _colours(chrom1, chrom2)
        if colours is None:
            continue
        bg_color, sig_color = colours
        label = "blue_run" if sig_color == "blue" else "red_run"
        points = [(ranks_a[g1], ranks_b[g2]) for _, g1, g2, _ in indexed_pairs]
        found = []  # (sort key, global indices, run length)
        for chain in collinear_chains(points, max_gap):
            # colour runs along the chain: [colour, [local indices]]
            runs: List[list] = []
            for local in chain:
                c = indexed_pairs[local][3]
                if runs and runs[-1][0] == c:
                    runs[-1][1].append(local)
                else:
                    runs.append([c, [local]])
            for j, (c, members) in enumerate(runs):
                if c != sig_color:
                    continue
                left = runs[j - 1] if j > 0 else None
                right = runs[j + 1] if j + 1 < len(runs) else None
                left_bg = left is not None and left[0] == bg_color
                right_bg = right is not None and right[0] == bg_color
                if not (left_bg and right_bg):
                    if not terminal_zones or not (left_bg or right_bg):
                        continue
                    if left is not None and not left_bg or right is not None and not right_bg:
                        continue
                    open_rb = points[chain[0] if left is None else chain[-1]][1]
                    other_rb = points[chain[-1] if left is None else chain[0]][1]
                    end_rb = 0 if open_rb <= last_b[chrom2] - open_rb else last_b[chrom2]
                    # the open chain end must lie near a species_b chromosome end, and
                    # the chain must run away from that end
                    if abs(open_rb - end_rb) > max_gap or abs(other_rb - end_rb) <= abs(open_rb - end_rb):
                        continue
                axes = blocked.get((chrom1, chrom2))
                if axes:
                    from phylotracer.haplofinder_local import boundary_core
                    core = boundary_core(
                        points, members, axes, left[1][-1] if left_bg else None,
                        right[1][0] if right_bg else None,
                        None if left_bg and right_bg else end_rb, max_gap,
                        lambda part, pairs=indexed_pairs: _run_length([pairs[i][1:] for i in part]) >= min_run,
                    )
                    if not core:
                        continue
                    members, _ = core
                sig_pairs = [indexed_pairs[i][1:] for i in members]
                run_len = _run_length(sig_pairs)
                if run_len < min_run:
                    continue
                zone_locals = ([left[1][-1]] if left_bg else []) + members + ([right[1][0]] if right_bg else [])
                found.append((points[members[0]], [indexed_pairs[i][0] for i in zone_locals], run_len))
        for _, zone_indices, run_len in sorted(found, key=lambda z: z[0]):
            all_conversion_zones.append((zone_id, zone_indices, run_len))
            logger.info(
                "Conversion zone %d: %s&%s  %s=%d genes",
                zone_id, chrom1, chrom2, label, run_len,
            )
            zone_id += 1

    logger.info("Detected %d conversion zones", len(all_conversion_zones))

    # ── Build structured zone output (original format) ────────────
    zone_records = []
    for zid, zone_indices, blen in all_conversion_zones:
        for j in zone_indices:
            g1, g2, color = data[j]
            gff1 = dict_gff1.get(g1)
            gff2 = dict_gff2.get(g2)
            if gff1 and gff2:
                zone_records.append({
                    "zone_id": zid,
                    "contig1": gff1[0],
                    "contig2": gff2[0],
                    "gene1": g1,
                    "gene2": g2,
                    "start1": gff1[1],
                    "end1": gff1[2],
                    "start2": gff2[1],
                    "end2": gff2[2],
                    "color": color,
                    "blue_run": blen,
                })
    return zone_records


# ======================================================
# Section 7: GD Pair Processing  (duplication node cap removed)
# ======================================================


def eligible_haplo_tree(tree, tree_id, tree_path):
    """Check the input structure before resolving any internal polytomies."""
    if skip_if_unrooted(tree, tree_id, tree_path, "HaploFinder"):
        return False
    unary = next((n for n in tree.traverse() if len(n.children) == 1), None)
    if unary is not None:
        # ete3's event detection needs two children at every internal node
        record_skipped_tree(
            tree_id, tree_path, "HaploFinder",
            f"a node above [{', '.join(unary.get_leaf_names()[:3])}] has a single child; "
            "remove such nodes (e.g. PhyloTracer Phylo_Rooter writes trees without them)",
            category="unary_node_in_gene_tree",
        )
        return False
    return True


def process_gd_result(gf, imap, input_sps_tree, sp1, sp2, support, pair_support,
                      parental_sps=None, hyb_sps=None, unscanned_pairs=None, eligible_tree_ids=None):
    """Process gene-family trees to assign red/blue labels and optionally
    subgenome to species_b (hybrid) genes.

    When parental_sps and hyb_sps are provided, each species_b gene is
    assigned A/B via S-node sister-clade inference (same logic as split mode).
    Labels follow the parental species names sorted as text, not the order of
    ``parental_sps``: the name that sorts first is "A", the next "B", ...
    (the voucher codes from ``gene_id_transfer`` sort in the same order as the
    species names, so sorting the codes sorts the names).

    With ``parental_sps``, the pairs of a gene tree that lacks any parental
    species are added to the set ``unscanned_pairs`` (if given) as
    ``(species_a gene, species_b gene)``; ``generate_dotplot`` writes and draws
    them but leaves them out of the exchange-zone scan. Without the
    other parent, the loss of a species_a-derived copy and an exchange in either
    direction all give speciation pairs on the homeologous projection, i.e. the
    signal of a species_a -> other exchange.
    """
    if not parental_sps:
        logger.warning(
            "HaploFinder: --parental_sps not given. Exchange zones and Homeologous_exchange_direction assume "
            "that both parental species are in every gene tree; in a family without the other parent the "
            "loss of a species_a-derived copy, or an exchange in either direction, looks like an exchange "
            "from the species_a subgenome (false zones, reversed directions). Give --hyb_sps and "
            "--parental_sps so that such families are not scanned.",
        )
    tre_dic = read_and_return_dict(gf)
    (gene2new_named_gene_dic, new_named_gene2gene_dic,
     voucher2taxa_dic, taxa2voucher_dic) = gene_id_transfer(imap)
    named = [("--species_a", sp1), ("--species_b", sp2)]
    if parental_sps and hyb_sps:
        named += [("--hyb_sps", hyb_sps)]
    named += [("--parental_sps", s) for s in parental_sps or ()]
    unknown = [f"{option} {name}" for option, name in named if name not in taxa2voucher_dic]
    if unknown:
        raise InputError(f"species not in --input_imap {imap}: {', '.join(unknown)}")
    if hyb_sps and hyb_sps == sp1:
        logger.warning(
            "--hyb_sps %s is also --species_a: HaploFinder expects the diploid parent as --species_a and "
            "the polyploid (hybrid) as --species_b.", hyb_sps,
        )
    rename_sp1 = taxa2voucher_dic[sp1]
    rename_sp2 = taxa2voucher_dic[sp2]
    renamed_sptree = rename_input_tre(
        read_phylo_tree(input_sps_tree), taxa2voucher_dic
    )
    sp_lookup = SpeciesTreeLookup(renamed_sptree)
    # --- subgenome assignment setup ---
    do_subgenome = bool(parental_sps and hyb_sps)
    arh_subgenome_dict: dict = {}
    if do_subgenome:
        hyb_renamed = taxa2voucher_dic[hyb_sps]
        parental_renamed = {taxa2voucher_dic[s] for s in parental_sps}
        subgenome_label = {tag: chr(ord("A") + i)
                           for i, tag in enumerate(sorted(parental_renamed))}
    parental_tags = {taxa2voucher_dic[s] for s in parental_sps} if parental_sps else set()
    speciation_allowed_sides = _speciation_lca_sides(
        renamed_sptree,
        rename_sp1,
        rename_sp2,
        other_parents=parental_tags if parental_tags else None,
    )
    target_pair_tags = {rename_sp1, rename_sp2}
    processed_lines: list = []
    pair_source_dict: dict = {}
    written_results: set = set()
    skipped_trees = 0
    n_trees_without_parent = n_pairs_without_parent = 0

    for tre_ID, tre_path in tre_dic.items():
        n_lines_before = len(processed_lines)
        Phylo_t0 = read_phylo_tree(tre_path)
        if not eligible_haplo_tree(Phylo_t0, tre_ID, tre_path):
            continue
        # A tree without sp1 may still inform the second microsynteny parent.
        if eligible_tree_ids is not None:
            eligible_tree_ids.add(tre_ID)
        resolve_polytomy_marking_new_nodes(Phylo_t0)
        Phylo_t0.sort_descendants()
        Phylo_t1 = rename_input_tre(Phylo_t0, gene2new_named_gene_dic)

        all_leaves = Phylo_t1.get_leaves()
        sps_tol = {leaf.name.split("_")[0] for leaf in all_leaves}
        if len(sps_tol) == 1:
            skipped_trees += 1
            continue
        if len(sps_tol) == 2 and not target_pair_tags.issubset(sps_tol):
            skipped_trees += 1
            continue

        if target_pair_tags.issubset(sps_tol):
            annotate_gene_tree(Phylo_t1, renamed_sptree, lookup=sp_lookup)
            tree_cache = _build_tree_species_cache(Phylo_t1, rename_sp1, rename_sp2)
            tree_scale = infer_support_scale(Phylo_t1)
            dup_node_list = collect_duplication_nodes_legacy(
                Phylo_t1, rename_sp1, rename_sp2, support_value=support,
                _tree_cache=tree_cache, _scale=tree_scale,
            )
            # Filter nested duplication nodes to avoid duplicate classification
            dup_node_list = find_independent_dup_nodes(dup_node_list)
            collect_speciation_pairs(
                Phylo_t1, rename_sp1, rename_sp2,
                new_named_gene2gene_dic, processed_lines, written_results, pair_support,
                _tree_cache=tree_cache, _scale=tree_scale,
                allowed_sides=speciation_allowed_sides,
            )
            # Mark speciation pairs added by this tree with source "S"
            for line in processed_lines[n_lines_before:]:
                parts = line.strip().split("\t")
                if len(parts) == 3 or (len(parts) == 4 and parts[3] == "."):
                    key = (parts[0], parts[1], parts[2])
                    if key not in pair_source_dict:
                        pair_source_dict[key] = "S"

            for dup_node in dup_node_list:
                n_leaves = (
                    tree_cache["leaf_count"][dup_node]
                    if tree_cache is not None
                    else len(dup_node.get_leaf_names())
                )
                if n_leaves < 3:
                    continue  # degenerate node; skip silently

                gd_clade1, gd_clade2 = dup_node.children
                if tree_cache is not None:
                    sp_set1 = tree_cache["prefix_sp"][gd_clade1]
                    sp_set2 = tree_cache["prefix_sp"][gd_clade2]
                else:
                    sp_set1 = get_species_set(gd_clade1)
                    sp_set2 = get_species_set(gd_clade2)

                # Both clades must contain at least one of the two target species
                if not (
                    (rename_sp1 in sp_set1 or rename_sp2 in sp_set1)
                    and (rename_sp1 in sp_set2 or rename_sp2 in sp_set2)
                ):
                    logger.debug(
                        "Tree %s dup node (n=%d): species not split across clades, skipping",
                        tre_ID, n_leaves,
                    )
                    continue

                if tree_cache is not None:
                    sp1_l = tree_cache["sp1_leaves"]
                    sp2_l = tree_cache["sp2_leaves"]
                    gene_pairs = (
                        generate_combinations(sp1_l[gd_clade1], sp2_l[gd_clade2])
                        + generate_combinations(sp1_l[gd_clade2], sp2_l[gd_clade1])
                    )
                else:
                    gene_pairs = get_ortholog_pairs_by_species(
                        dup_node, rename_sp1, rename_sp2
                    )
                # get_ortholog_pairs_by_species pairs genes across the two GD
                # children only, so every duplication pair is a cross-copy (blue)
                # pair; a same-copy (red) duplication pair cannot occur here.
                for gene1, gene2 in gene_pairs:
                    gene_a = new_named_gene2gene_dic[gene1]
                    gene_b = new_named_gene2gene_dic[gene2]
                    token = f"D:{gene1}-{gene2}"
                    if token not in written_results:
                        processed_lines.append(f"{gene_a}\t{gene_b}\tblue\t.\n")
                        pair_source_dict[(gene_a, gene_b, "blue")] = "D_cross"
                        written_results.add(token)

        tree_tags = sps_tol
        if not parental_tags.issubset(tree_tags) and len(processed_lines) > n_lines_before:
            # a parent is missing: the pairs are written and drawn, not scanned
            n_trees_without_parent += 1
            n_pairs_without_parent += len(processed_lines) - n_lines_before
            if unscanned_pairs is not None:
                unscanned_pairs.update(tuple(line.split("\t")[:2]) for line in processed_lines[n_lines_before:])

        # --- inline subgenome assignment (S-node sister-clade logic) ---
        if do_subgenome and parental_renamed.issubset(tree_tags):
            unique_leaf_names = len({lf.name for lf in all_leaves}) == len(all_leaves)
            sp_counts: Dict[object, Counter] = {}
            if unique_leaf_names:
                for n in Phylo_t1.traverse("postorder"):
                    if not n.children:
                        sp_counts[n] = Counter((n.name.split("_")[0],))
                    else:
                        cnt = Counter()
                        for ch in n.children:
                            cnt.update(sp_counts[ch])
                        sp_counts[n] = cnt
            for leaf in all_leaves:
                leaf_name = leaf.name
                if not leaf_name.startswith(hyb_renamed):
                    continue
                if leaf_name not in new_named_gene2gene_dic:
                    continue
                # ``child`` is the lineage of the leaf on the input tree: nodes inserted
                # by polytomy resolution (pt_inserted) are arbitrary, so they are neither
                # speciation nodes nor lineage boundaries, and the sisters of ``child``
                # are all other leaves of ``node`` (every member of the original polytomy).
                # Whether ``node`` is a speciation node for this lineage is decided on the
                # input tree too: the species of ``child`` and of the other leaves of
                # ``node`` are disjoint. On a binary node this is the species-overlap S/D
                # label; at an input polytomy it does not depend on how ete3 resolved it
                child = leaf
                node = leaf.up
                best_parent = None
                while node is not None:
                    if getattr(node, "pt_inserted", False):
                        node = node.up
                        continue
                    if unique_leaf_names:
                        c_cnt = sp_counts[child]
                        n_cnt = sp_counts[node]
                        lineage_tags = c_cnt.keys()
                        other_tags = {sp for sp, total in n_cnt.items() if total > c_cnt.get(sp, 0)}
                    else:
                        child_leaves = set(child.get_leaf_names())
                        lineage_tags = {ln.split("_")[0] for ln in child_leaves}
                        other_tags = {ln.split("_")[0] for ln in node.get_leaf_names() if ln not in child_leaves}
                    if lineage_tags & other_tags:      # duplication for this lineage
                        child = node
                        node = node.up
                        continue
                    sister_tags = other_tags & parental_renamed
                    if len(sister_tags) == 1:
                        best_parent = next(iter(sister_tags))
                        break
                    if len(sister_tags) > 1:
                        break
                    child = node
                    node = node.up
                if best_parent is not None:
                    label = subgenome_label[best_parent]
                    og = new_named_gene2gene_dic[leaf_name]
                    if og in arh_subgenome_dict and arh_subgenome_dict[og] != label:
                        arh_subgenome_dict[og] = "unknown"
                    else:
                        arh_subgenome_dict[og] = label

    if skipped_trees:
        logger.info("Skipped %d trees (single-species or missing target sp)", skipped_trees)
    if n_trees_without_parent:
        logger.info(
            "%d gene trees lack a species of --parental_sps: their %d pairs are written and drawn but "
            "not scanned for exchange zones (no Homeologous_exchange_direction).",
            n_trees_without_parent, n_pairs_without_parent,
        )
    if do_subgenome:
        assigned_labels = set(subgenome_label.values())
        n_assigned = sum(1 for v in arh_subgenome_dict.values() if v in assigned_labels)
        logger.info("Subgenome assigned to %d %s genes (%d unresolved)", n_assigned, sp2,
                    len(arh_subgenome_dict) - n_assigned)

    # Homeologous_exchange_direction is set in write_unified_output() (zone rows only).

    sorted_lines = processed_lines  # sorting deferred to write_unified_output (chr-aware)
    return sorted_lines, pair_source_dict, arh_subgenome_dict


# ======================================================
# Section 8: FASTA Utilities  (unchanged)
# ======================================================


def read_fasta(file_path: str) -> dict:
    sequences: dict = {}
    current_id = None
    current_seq: list = []
    with open(file_path, "r") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if current_id:
                    sequences[current_id] = "".join(current_seq)
                current_id = line[1:]
                current_seq = []
            else:
                current_seq.append(line)
        if current_id:
            sequences[current_id] = "".join(current_seq)
    return sequences


def write_fasta(sequences: dict, file_path: str) -> None:
    with open(file_path, "w") as f:
        for seq_id, seq in sequences.items():
            f.write(f">{seq_id}\n{seq}\n")


# ======================================================
# Section 9: Single-Copy Tree Extraction  (unchanged)
# ======================================================


def get_single_copy_tree(tree, tree_id, tree_path, gene2new_named_gene_dic,
                         renamed_length_dict=None):
    renamed_len_dic = {k: 0 for k in tree.get_leaf_names()}
    principal_gene_set, filtered_offcut_ev_seqs = offcut_tre(tree, renamed_len_dic)
    minor_orthologs: list = []
    minor_orthologs = iterator(
        filtered_offcut_ev_seqs, tree, gene2new_named_gene_dic,
        minor_orthologs, tree_path, renamed_length_dict,
    )
    ordered_name_OG_list = rename_OGs_tre_name(
        principal_gene_set, minor_orthologs, tree_id
    )
    sctree = []
    for tre_name, OG_set in ordered_name_OG_list:
        phylo_tree_0 = read_phylo_tree(tree_path)
        phylo_tree = root_tre_with_midpoint_outgroup(phylo_tree_0)
        rename_t = rename_input_tre(phylo_tree, gene2new_named_gene_dic)
        sctree.append(extract_tree(OG_set, rename_t))
    return sctree


# ======================================================
# Section 10: Hybrid Subgenome Assignment  (polyploid-aware)
# ======================================================


def assign_hybrid_subgenome(
    tree,
    hybrid_prefix: str,
    diploid_tags: List[str],
) -> Dict[str, str]:
    """Assign each hybrid gene to a parental subgenome.

    Each parental species tag maps to one stable label (A, B, C, ...) in the
    order of ``diploid_tags`` as given (this API function does not sort; the
    command line, ``process_gd_result``, labels by sorted species name). From each
    hybrid gene the walk goes up the tree, one ancestor at a time; at each
    ancestor the sister clades (its other children) are inspected: genes of
    exactly one parental species and no hybrid gene -> that parent's label;
    two or more parental species -> ``unknown``; otherwise continue upwards.
    Reaching the root gives ``unknown``. Unlike the command line (the walk in
    ``process_gd_result``, see the README), this function does not skip
    duplication nodes or nodes added by polytomy resolution.

    Parameters
    ----------
    tree : PhyloTree
        Gene tree (already renamed).
    hybrid_prefix : str
        String present in all hybrid gene names.
    diploid_tags : list of str
        Parental species tags, e.g. ['Ath', 'Aly'] for diploid or
        ['Pa', 'Pb', 'Pc'] for triploid.
    """
    subgenome_base_labels = {tag: chr(ord("A") + i)
                              for i, tag in enumerate(diploid_tags)}
    result: Dict[str, str] = {}

    # Pre-build sets for faster lookups
    diploid_tags_set = set(diploid_tags)

    def is_hybrid(name: str) -> bool:
        return hybrid_prefix in name

    def get_diploid_tag(name: str) -> Optional[str]:
        for tag in diploid_tags_set:
            if tag in name:
                return tag
        return None

    def _label_for_tag(tag: str) -> str:
        return subgenome_base_labels[tag]

    def sister_parent_tag(leaf_node) -> Optional[str]:
        """Find the nearest sister clade carrying one unambiguous parent tag."""
        child = leaf_node
        node = leaf_node.up
        while node is not None:
            sister_tags = set()
            sister_has_hybrid = False
            for sister in node.children:
                if sister is child:
                    continue
                for leaf_name in sister.get_leaf_names():
                    if is_hybrid(leaf_name):
                        sister_has_hybrid = True
                    tag = get_diploid_tag(leaf_name)
                    if tag:
                        sister_tags.add(tag)

            if len(sister_tags) == 1 and not sister_has_hybrid:
                return next(iter(sister_tags))
            if len(sister_tags) > 1:
                return None

            child = node
            node = node.up
        return None

    for leaf_node in tree.iter_leaves():
        leaf_name = leaf_node.name
        if not is_hybrid(leaf_name):
            continue
        tag = sister_parent_tag(leaf_node)
        if tag is None:
            result[leaf_name] = "unknown"
            logger.debug(
                "Unresolved hybrid leaf by nearest-sister topology: %s",
                leaf_name,
            )
        else:
            result[leaf_name] = _label_for_tag(tag)

    return result


# ======================================================
# Section 11: Sequence Splitting
# ======================================================


def split_sequences(
    input_fasta, haplofinder_tsv, gff, output_dir,
    subgenome_assignments: dict = None,
):
    """Split hybrid sequences into per-subgenome FASTA files.

    Uses the complete in-memory subgenome assignments when supplied by the CLI.
    Reading assignments from ``haplofinder_output.tsv`` is retained as a
    backward-compatible fallback for direct API callers.
    """
    if subgenome_assignments is not None:
        arh_sub = {
            gene_id: sub
            for gene_id, sub in subgenome_assignments.items()
            if sub not in (None, "", ".", "unknown")
        }
    else:
        arh_sub = {}
        gene_col = None
        subgenome_col = None
        with open(haplofinder_tsv, "r", encoding="utf-8-sig") as fh:
            for line in fh:
                if line.startswith("#"):
                    if line.startswith("# Columns:"):
                        cols = line.rstrip("\n").split("\t")[1:]
                        try:
                            gene_col = 1
                            subgenome_col = cols.index(
                                f"{cols[1].split('_gene')[0]}_subgenome"
                            )
                        except (ValueError, IndexError):
                            subgenome_col = len(cols) - 1 if cols else None
                    continue
                parts = line.strip().split("\t")
                if gene_col is None:
                    gene_col = 1
                if subgenome_col is None:
                    subgenome_col = len(parts) - 1
                if len(parts) <= max(gene_col, subgenome_col):
                    continue
                gene_id = parts[gene_col]
                sub = parts[subgenome_col]
                if sub not in (None, "", ".", "unknown"):
                    arh_sub[gene_id] = sub

    gff_1, dict_gff1 = read_gff(gff, "--species_b_gff")
    _ = gff_1
    all_sequences = read_fasta(input_fasta)
    os.makedirs(output_dir, exist_ok=True)

    all_labels = set(arh_sub.values()) - {"unknown"}
    split_buckets: Dict[str, dict] = {lbl: {} for lbl in all_labels}
    split_buckets["unknown"] = {}
    assigned_total = 0
    skipped_unassigned = 0

    with open(os.path.join(output_dir, "split_assignment.tsv"), "w") as out:
        out.write("gene_id\tsubgenome\tchromosome\n")
        for gene_id, seq in all_sequences.items():
            label = arh_sub.get(gene_id)
            if label is None:
                skipped_unassigned += 1
                continue
            assigned_total += 1
            chr_name = dict_gff1.get(gene_id, [None])[0]
            split_buckets.setdefault(label, {})[gene_id] = seq
            out.write(
                f"{gene_id}\t{label}\t"
                f"{chr_name if chr_name else 'NA'}\n"
            )

    for lbl, seqs in split_buckets.items():
        if lbl == "unknown":
            continue  # genes without a call are never written; no always-empty FASTA
        safe_lbl = lbl.replace("/", "_")
        write_fasta(seqs, os.path.join(output_dir, f"split_subgenome_{safe_lbl}.fasta"))

    with open(os.path.join(output_dir, "split_summary.txt"), "w") as out:
        out.write(f"input_fasta_total={len(all_sequences)}\n")
        out.write(f"assigned_total={assigned_total}\n")
        out.write(f"skipped_unassigned={skipped_unassigned}\n")
        for lbl, seqs in split_buckets.items():
            if lbl != "unknown":  # genes without a call are counted in skipped_unassigned
                out.write(f"subgenome_{lbl}={len(seqs)}\n")

    logger.info("split outputs written to %s", os.path.abspath(output_dir))


# ======================================================
# Section 12: Chromosome Mapping (kept for backward compat)
# ======================================================


def get_chromosome_subgenome(chr_name: str, chrs_per_subgenome: int = 10) -> Optional[str]:
    """Legacy numeric mapping; used only as a validation helper now.

    Do NOT use for primary subgenome assignment — see assign_hybrid_subgenome.
    """
    match = re.search(r"(\d+)", chr_name)
    if match:
        n = int(match.group(1))
        if 1 <= n <= chrs_per_subgenome:
            return "A"
        elif chrs_per_subgenome + 1 <= n <= 2 * chrs_per_subgenome:
            return "B"
    return None


# ======================================================
# Section 13: CLI Entry Point
# ======================================================

if __name__ == "__main__":
    # One interface: running this module directly is the same as `PhyloTracer HaploFinder ...`
    # (input checks, skipped_trees.tsv, run_info.json and exit codes included).
    import sys

    from phylotracer.Phylo_Tracer import main

    sys.argv = [sys.argv[0], "HaploFinder"] + sys.argv[1:]
    main()
