"""
Gene duplication visualization utilities for the PhyloTracer pipeline.

This module parses duplication results, aggregates events by species-tree
nodes, and renders annotated species trees with duplication summaries.
"""

from __future__ import annotations

import logging

from phylotracer import _figure_compat
from phylotracer.GD_Detector import normalize_model
from phylotracer.input_checks import InputError
import os
from collections import defaultdict

logger = logging.getLogger(__name__)

try:
    from ete3 import CircleFace, NodeStyle, PieChartFace, TextFace, TreeStyle
except ImportError:
    CircleFace = None
    NodeStyle = None
    PieChartFace = None
    TextFace = None
    TreeStyle = None


# ======================================================
# Section 1: GD Result Parsing and Aggregation
# ======================================================


def process_gd_result(gd_file: str) -> list:
    """
    Parse gene duplication results produced by the pipeline.

    Parameters
    ----------
    gd_file : str
        Path to the gene duplication result file.

    Returns
    -------
    list
        List of (gd_id, level, gd_type) tuples.

    Assumptions
    -----------
    The input file is tab-delimited with a header line starting with '#'.
    """
    records = []
    with open(gd_file, encoding="utf-8-sig") as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.rstrip().split("\t")
            if len(parts) < 10:
                continue

            gd_id = parts[1]
            level = parts[5]
            # Labels are AABB / AXBB / AABX / Complex; legacy labels
            # (ABAB, ABB, AAB) are mapped by normalize_model.
            gd_type = normalize_model(parts[9])

            records.append((gd_id, level, gd_type))

    return records


def get_count_dic(gene_duplications: list) -> dict:
    """
    Count unique duplication events per level and GD type.

    Parameters
    ----------
    gene_duplications : list
        List of (gd_id, level, gd_type) tuples.

    Returns
    -------
    dict
        Nested dictionary mapping level to GD-type counts.

    Assumptions
    -----------
    Each GD identifier is unique per level.
    """
    level_type_count = defaultdict(lambda: defaultdict(int))
    seen_ids_per_level = defaultdict(set)

    for gd_id, level, gd_type in gene_duplications:
        if gd_id not in seen_ids_per_level[level]:
            level_type_count[level][gd_type] += 1
            seen_ids_per_level[level].add(gd_id)

    return dict(level_type_count)


def get_present_gd_types(count_dic: dict, type_order: list | None = None) -> list:
    """
    Return GD types that actually occur in the current result set.

    Parameters
    ----------
    count_dic : dict
        Nested dictionary mapping level to GD-type counts.
    type_order : list | None
        Optional preferred display order.

    Returns
    -------
    list
        Ordered list of GD types with at least one non-zero count.
    """
    ordered_types = type_order or ["AABB", "AXBB", "AABX", "Complex"]
    present_types = []
    for gd_type in ordered_types:
        if any(level_counts.get(gd_type, 0) > 0 for level_counts in count_dic.values()):
            present_types.append(gd_type)
    return present_types


# ======================================================
# Section 2: Species Tree Annotation and Rendering
# ======================================================


def mark_sptree(
    sptree: object,
    count_dic: dict,
    taxa: dict,
    output_stem: str | None = None,
    **legacy_options,
) -> tuple[str, str] | None:
    """
    Annotate a species tree with duplication summaries and taxa labels.

    Parameters
    ----------
    sptree : object
        Species tree object to annotate and render.
    count_dic : dict
        Duplication counts by species-tree node and GD type.
    taxa : dict
        Mapping from leaf names to taxa labels.
    output_stem : str, optional
        Figure stem or path. The default stem is ``phylotracer_gd_visualizer``.

    Returns
    -------
    tuple of str or None
        Paths to the PNG and SVG, or None when tree rendering is unavailable.

    Assumptions
    -----------
    Species tree node names match those used in duplication summaries.
    """
    output_stem = _figure_compat.resolve_output_stem(output_stem, **legacy_options)
    try:
        from ete3 import TreeStyle, NodeStyle, TextFace, CircleFace, PieChartFace
    except ImportError:
        logger.error("ete3 is required. Install with: pip install ete3")
        return

    sptree.ladderize()
    sptree.sort_descendants("support")

    ts = TreeStyle()
    ts.scale = 10
    ts.legend_position = 1
    ts.show_leaf_name = False
    ts.guiding_lines_type = 0
    ts.guiding_lines_color = "black"
    ts.draw_guiding_lines = True
    ts.extra_branch_line_type = 0
    ts.extra_branch_line_color = "black"

    ts.legend.add_face(TextFace("  Legend:", fsize=6, ftype="Arial"), column=0)
    ts.legend.add_face(
        TextFace(
            "  Red numbers: Gene duplication events",
            fsize=6,
            fgcolor="red",
            ftype="Arial",
        ),
        column=0,
    )
    ts.legend.add_face(
        TextFace(
            "  Blue numbers: Node identifiers",
            fsize=6,
            fgcolor="blue",
            ftype="Arial",
        ),
        column=0,
    )

    type_colors = {
        "AABB": "#1f77b4",
        "AXBB": "#ff7f0e",
        "AABX": "#2ca02c",
        "Complex": "#d62728",
    }
    type_order = ["AABB", "AXBB", "AABX", "Complex"]
    visible_types = get_present_gd_types(count_dic, type_order=type_order)

    ts.title.add_face(TextFace(" GD Events Distribution ", fsize=6, ftype="Arial"), column=0)
    title_column = 1
    for gd_type in visible_types:
        ts.title.add_face(CircleFace(4, type_colors[gd_type]), column=title_column)
        ts.title.add_face(TextFace(f" {gd_type}", fsize=6, ftype="Arial"), column=title_column + 1)
        title_column += 2



    sptree = sptree.copy()
    for leaf in sptree:
        if leaf.name in taxa:
            leaf.name = taxa[leaf.name]

    for node in sptree.traverse():
        nstyle = NodeStyle()
        nstyle["size"] = 0
        node.set_style(nstyle)
        node_name = node.name

        pie_face = None
        if node_name in count_dic:
            counts = {t: count_dic[node_name].get(t, 0) for t in visible_types}
            values = [counts[t] for t in visible_types]
            colors = [type_colors[t] for t in visible_types]
            total = sum(values)
            if total > 0:
                percentages = [round(v / total * 100, 1) for v in values]
                diff = 100.0 - sum(percentages)
                if percentages:
                    percentages[0] = max(0, percentages[0] + diff)  # clamp to prevent negative percentage
                pie_face = PieChartFace(percentages, width=6, height=6, colors=colors)

        gd_text_face = None
        if node_name in count_dic:
            total_gd = sum(count_dic[node_name].values())
            if total_gd > 0:
                gd_text_face = TextFace(f"{total_gd}", fsize=6, fgcolor="red", ftype="Arial")

        if node.is_leaf():
            if pie_face:
                node.add_face(pie_face, column=1, position="branch-top")
            if gd_text_face:
                node.add_face(gd_text_face, column=0, position="branch-top")
            name_face = TextFace(node_name, fsize=6, fgcolor="black", ftype="Arial", fstyle="italic")
            node.add_face(name_face, column=1, position="aligned")

        else:
            if gd_text_face:
                node.add_face(gd_text_face, column=0, position="branch-top")
            if pie_face:
                node.add_face(pie_face, column=1, position="branch-top")

            id_face = TextFace(node_name, fsize=6, fgcolor="blue", ftype="Arial")
            node.add_face(id_face, column=0, position="branch-bottom")

    sptree.convert_to_ultrametric()

    from phylotracer.figure_io import render_ete_tree

    return render_ete_tree(sptree, output_stem, w=210, units="mm", tree_style=ts)


# ======================================================
# Section 3: Main Pipeline (Orchestration)
# ======================================================


def check_levels_in_species_tree(sptree, count_dic: dict, gd_result: str = "") -> None:
    """Stop when GD levels of the table are not node names of the species tree.

    GD_Detector names the internal nodes of the species tree S0, S1, ... in
    postorder (``num_sptree``) and writes that tree to ``numed_sptree.nwk``;
    the ``level`` column of its GD table uses these names. A GD whose level is
    not a node of the species tree given here cannot be placed, and drawing
    without it would silently show fewer events than the table holds. The
    tree is not renumbered here: the numbering depends on the child order of
    the Newick text, so renumbering another copy of the tree could put events
    on the wrong nodes without any sign.

    Raises
    ------
    InputError
        If one or more levels of ``count_dic`` are not node names of ``sptree``.
    """
    node_names = {node.name for node in sptree.traverse()}
    missing = sorted(level for level in count_dic if level not in node_names)
    if not missing:
        return
    n_events = sum(sum(count_dic[level].values()) for level in missing)
    unnamed = all(not node.name for node in sptree.traverse() if not node.is_leaf())
    hint = (
        "The species tree has no internal node names; use the numbered species tree that "
        "GD_Detector writes with the GD table (numed_sptree.nwk)."
        if unnamed else
        "Use the numbered species tree that GD_Detector wrote together with this GD table "
        "(numed_sptree.nwk)."
    )
    shown = ", ".join(missing[:20]) + (", ..." if len(missing) > 20 else "")
    raise InputError(
        f"--gd_result {gd_result}: {n_events} GD events at {len(missing)} levels are not nodes "
        f"of --input_sps_tree ({shown}), so they cannot be drawn. {hint}"
    )


def gd_visualizer_main(sptree, gd_result, taxa, output_file=None):
    """
    Visualize gene duplication events on a species tree.

    Parameters
    ----------
    sptree : object
        Species tree object to be visualized.
    gd_result : str
        Path to the gene duplication result file.
    taxa : dict
        Mapping from leaf names to taxa labels.
    output_file : str or None
        Output figure path/stem (``.png`` and ``.svg`` are written). If None, default to ``<gd_result_basename>`` in cwd.

    Returns
    -------
    None

    Assumptions
    -----------
    The GD result file uses canonical GD labels per event.
    """
    gds = process_gd_result(gd_result)
    count_dic = get_count_dic(gds)
    check_levels_in_species_tree(sptree, count_dic, gd_result)
    gd_base = os.path.splitext(os.path.basename(gd_result))[0]
    mark_sptree(sptree, count_dic, taxa, output_stem=output_file or gd_base)


# ======================================================
# Section 4: CLI Entry Point
# ======================================================

if __name__ == "__main__":
    # One interface: running this module directly is the same as `PhyloTracer GD_Visualizer ...`
    # (input checks, skipped_trees.tsv, run_info.json and exit codes included).
    import sys

    from phylotracer.Phylo_Tracer import main

    sys.argv = [sys.argv[0], "GD_Visualizer"] + sys.argv[1:]
    main()
