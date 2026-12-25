"""
HyDe summary visualization utilities for the PhyloTracer pipeline.

This module parses HyDe outputs, computes summary statistics, and produces
annotated tree and heatmap figures for admixture-oriented interpretation.
"""

import logging
import os
from collections import defaultdict

logger = logging.getLogger(__name__)

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
try:
    from ete3 import NodeStyle, TextFace, TreeStyle
except ImportError:
    NodeStyle = None
    TextFace = None
    TreeStyle = None
from matplotlib import colors
from matplotlib.colors import ListedColormap
from PIL import Image, ImageDraw, ImageFont

from phylotracer import (
    num_tre_node,
)
from phylotracer.input_checks import InputError

# ======================================================
# Section 1: HyDe Output Parsing
# ======================================================


def parse_hyde_out(filename):
    """
    Parse HyDe output and return filtered result tuples.

    Parameters
    ----------
    filename : str
        Path to a HyDe output file.

    Returns
    -------
    list
        List of filtered HyDe entries.

    Assumptions
    -----------
    HyDe outputs are tab-delimited with a header beginning with 'P1'.
    """
    lst = []
    header_map = None
    n_numeric = 0
    non_numeric = []  # line numbers of rows whose Gamma or Pvalue is not a number
    if os.path.basename(filename) == "hyde_out.txt":
        logger.warning(
            "%s holds all HyDe tests without the significance filter; use "
            "hyde_filtered_out.txt from Hybrid_Tracer to draw retained signals only.", filename)
    with open(filename, "r", encoding="utf-8-sig") as f:
        for line_no, i in enumerate(f, start=1):
            i1 = i.strip().split("\t")
            if len(i1) < 6:
                continue
            if i1[0] == "arm" and "scope" in i1 and "direction_role" in i1:
                header_map = {name: idx for idx, name in enumerate(i1)}
                required = {"arm", "scope", "valid", "P1", "Hybrid", "P2", "P_tail", "Gamma", "Outgroup"}
                if not required <= header_map.keys():
                    raise InputError(f"--hyde_out missing Stage-2 fields: {sorted(required - header_map.keys())}")
                continue
            if header_map and "arm" in header_map:
                # Overlapping subsets and batches must never be counted as additional estimates.
                if len(i1) < len(header_map):
                    raise InputError(f"--hyde_out truncated Stage-2 row at line {line_no}")
                if (i1[header_map['arm']] != 'eligible_2copy' or i1[header_map['scope']] != 'pooled'
                        or i1[header_map['valid']] != 'True'):
                    continue
            if i1[0] in {"P1", "Outgroup"}:
                header_map = {name: idx for idx, name in enumerate(i1)}
                continue

            if header_map and "Outgroup" in header_map:
                p1 = i1[header_map["P1"]]
                hybrid = i1[header_map["Hybrid"]]
                p2 = i1[header_map["P2"]]
                pvalue = i1[header_map["P_tail" if "arm" in header_map else "Pvalue"]]
                gamma = i1[header_map["Gamma"]]
                zscore = i1[header_map["Zscore"]] if "Zscore" in header_map else "nan"
            else:
                p1, hybrid, p2 = i1[0], i1[1], i1[2]
                zscore, pvalue, gamma = i1[3], i1[4], i1[5]

            try:
                g = float(gamma)
                pv = float(pvalue)
            except ValueError:
                non_numeric.append(line_no)
                continue
            n_numeric += 1
            if not (0 < g < 1) or np.isnan(pv):
                continue
            try:
                if abs(float(zscore)) == 99999.9:  # HyDe sentinel: test not computable
                    continue
            except ValueError:
                pass
            # One orientation per parent pair: HyDe reports (P1,H,P2) with gamma
            # and (P2,H,P1) with 1 - gamma for the same hypothesis. Store every
            # record with the parents in sorted order so both orientations are
            # pooled into one cell instead of one silently hiding the other.
            if p2 < p1:
                p1, p2, g = p2, p1, 1.0 - g
            lst.append([p1, hybrid, p2, pvalue, repr(g)])
    if non_numeric:
        if n_numeric == 0:
            raise InputError(
                f"--hyde_out {filename}: Gamma or Pvalue is not a number in any of the {len(non_numeric)} "
                "data row(s); nothing to draw. Give the HyDe output table (tab-separated, with the "
                "columns P1, Hybrid, P2, Pvalue and Gamma).")
        logger.warning(
            "Hybrid_Visualizer: %d row(s) of %s with a Gamma or Pvalue that is not a number were not drawn "
            "(line(s) %s%s).", len(non_numeric), filename, ", ".join(map(str, non_numeric[:5])),
            ", ..." if len(non_numeric) > 5 else "")
    return lst


def warn_rows_not_in_tree(rows, sptree, filename):
    """One warning for the HyDe rows (``parse_hyde_out``) that name a species that is not a
    leaf of the species tree; such rows cannot be drawn (WD2-04)."""
    leaves = set(sptree.get_leaf_names())
    absent = [row for row in rows if not set(row[:3]) <= leaves]
    if absent:
        names = sorted({name for row in absent for name in row[:3]} - leaves)
        logger.warning(
            "Hybrid_Visualizer: %d HyDe row(s) of %s name a species that is not a leaf of the species tree "
            "and were not drawn (e.g. %s%s). Species names must match exactly.",
            len(absent), filename, ", ".join(names[:5]), ", ..." if len(names) > 5 else "")


def check_rows_to_draw(rows, sptree, filename, mode):
    """Duet R3-27: say when nothing can be drawn; refuse hybrids that are not in the species tree.

    A table without a usable data row (header only, or no row with 0 < Gamma < 1 and a P value)
    ended with exit 0 and no message. In leaf mode a hybrid that is not a leaf of the species tree
    got a figure of the species tree in which nothing is highlighted; that is an input error.
    """
    if not rows:
        logger.warning(
            "Hybrid_Visualizer: %s has no data row that can be drawn (header only, or no row with "
            "0 < Gamma < 1 and a P value)%s.", filename,
            "; nothing was drawn" if mode == "leaf" else "; every node panel is a placeholder")
        return
    if mode != "leaf":
        return
    leaves = set(sptree.get_leaf_names())
    absent = sorted({row[1] for row in rows} - leaves)
    if absent:
        raise InputError(
            f"--hyde_out {filename}: hybrid(s) {', '.join(absent[:10])}{' ...' if len(absent) > 10 else ''} "
            "are not leaves of the species tree (--input_sps_tree), so their figures cannot mark them. "
            "Species names must match exactly; use the species tree of the Hybrid_Tracer run.")


def calculate_three_tup(hyde_out_lst):
    """
    Group HyDe outputs by triplet key.

    Parameters
    ----------
    hyde_out_lst : list
        List of HyDe output tuples.

    Returns
    -------
    dict
        Mapping from triplet keys ``(P1, Hybrid, P2)`` (tuples) to lists of entries.

    Assumptions
    -----------
    Each entry has at least three taxon identifiers. Keys are tuples, not
    joined strings, so species names may contain any character (a key such
    as 'P1-Hybrid-P2' could not be split back when a name contains '-').
    """
    count_dic = defaultdict(list)
    for i in hyde_out_lst:
        key = tuple(i[:3])
        count_dic[key].append(i)
    return count_dic


def get_hybrid_dic(summary_dic):
    """
    Group triplet keys by hybrid species.

    Parameters
    ----------
    summary_dic : dict
        Mapping from triplet keys to lists of entries.

    Returns
    -------
    dict
        Mapping from hybrid taxa to triplet key lists.

    Assumptions
    -----------
    Triplet keys are ``(P1, Hybrid, P2)`` tuples.
    """
    hybrid_dic = {}
    for k, v in summary_dic.items():
        hybrid = k[1]
        if hybrid in hybrid_dic:
            hybrid_dic[hybrid].append(k)
        else:
            hybrid_dic[hybrid] = [k]
    return hybrid_dic


def calculate_gamma(lst):
    """
    Compute mean gamma across a list of HyDe entries.

    Parameters
    ----------
    lst : list
        List of HyDe tuples.

    Returns
    -------
    float
        Mean gamma value.

    Assumptions
    -----------
    Gamma is stored at index 4 and is numeric when valid.
    """
    gamma = 0
    valid_count = 0
    for i in lst:
        if i[4] == "nan":
            continue
        elif i[4] == "-inf":
            continue
        else:
            num = float(i[4])
            gamma += num
            valid_count += 1
    return gamma / valid_count if valid_count else 0.0


def calculate_pvalue(lst):
    """
    Compute mean p-value across a list of HyDe entries.

    Parameters
    ----------
    lst : list
        List of HyDe tuples.

    Returns
    -------
    float
        Mean p-value.

    Assumptions
    -----------
    P-values are stored at index 3 and are numeric when valid.
    """
    pvalue = 0
    valid_count = 0
    for i in lst:
        if i[3] == "nan":
            continue
        elif i[3] == "-inf":
            continue
        else:
            num = float(i[3])
            pvalue += num
            valid_count += 1
    return pvalue / valid_count if valid_count else 0.0


# ======================================================
# Section 2: Tree Rendering Helpers
# ======================================================


def generate_tree_leaf(t, hybrid_sps, filename):
    """
    Render a tree with a highlighted hybrid leaf.

    Parameters
    ----------
    t : object
        Tree object to render.
    hybrid_sps : object
        Species name to highlight.
    filename : str
        Output file prefix.

    Returns
    -------
    None

    Assumptions
    -----------
    Tree nodes support ETE styling and faces.
    """
    nstyle = NodeStyle()
    nstyle["vt_line_width"] = 1
    nstyle["hz_line_width"] = 1
    nstyle["vt_line_type"] = 0
    nstyle["hz_line_type"] = 0
    nstyle["size"] = 0
    nstyle["shape"] = "circle"
    nstyle["fgcolor"] = "black"

    leaf_names = t.get_leaf_names()
    max_l = max(len(name) for name in leaf_names)

    for i in t.traverse():
        i.set_style(nstyle)
        if i.is_leaf():
            leaf_name = i.name.ljust(max_l, "·")
            fgcolor = "red" if i.name == hybrid_sps else "black"
            i.add_face(
                TextFace(
                    leaf_name + " ",
                    fgcolor=fgcolor,
                    ftype="Arial",
                    fstyle="italic",
                ),
                column=1,
                position="aligned",
            )

    ts = TreeStyle()
    ts.scale = 10
    ts.show_leaf_name = False
    ts.show_scale = False
    t.convert_to_ultrametric()

    t.render(file_name=filename + "_img_faces.png", h=3200, tree_style=ts)


def generate_tree_node(t, node, filename):
    """
    Render a tree highlighting a target internal node and its clade.

    Parameters
    ----------
    t : object
        Tree object to render.
    node : object
        Target node to highlight.
    filename : str
        Output file prefix.

    Returns
    -------
    None

    Assumptions
    -----------
    Tree nodes support ETE styling and faces.
    """
    nodes = [i.name for i in node.traverse()]
    max_l = max([len(j) for j in t.get_leaf_names()])

    def set_node_style(n, color):
        nstyle = NodeStyle()
        nstyle["vt_line_width"] = 1
        nstyle["hz_line_width"] = 1
        nstyle["vt_line_type"] = 0
        nstyle["hz_line_type"] = 0
        nstyle["size"] = 0
        nstyle["shape"] = "circle"
        nstyle["vt_line_color"] = color
        nstyle["hz_line_color"] = color
        n.set_style(nstyle)

    for i in t.traverse():
        if i.name == node.name:
            i.add_face(TextFace(i.name, fsize=4, fgcolor="blue"), column=1, position="branch-top")
        if i.name in nodes:
            set_node_style(i, "red")
        else:
            set_node_style(i, "black")

    for leaf in t:
        if leaf.name in node.get_leaf_names():
            leaf.add_face(
                TextFace(
                    leaf.name.ljust(max_l, "·"),
                    fgcolor="red",
                    fsize=10,
                    ftype="Arial",
                    fstyle="italic",
                ),
                column=1,
                position="aligned",
            )
        else:
            leaf.add_face(
                TextFace(
                    leaf.name.ljust(max_l, "·"),
                    fgcolor="black",
                    fsize=10,
                    ftype="Arial",
                    fstyle="italic",
                ),
                column=1,
                position="aligned",
            )

    ts = TreeStyle()
    ts.scale = 10
    ts.show_leaf_name = False

    ts.show_scale = False

    t.convert_to_ultrametric()

    t.render(file_name=filename + "_img_faces.png", h=3200, tree_style=ts)


# ======================================================
# Section 3: Summary-to-Matrix Utilities
# ======================================================


def from_summary_get_hyb_to_date(summary_dic, a_hyb_to_three_tup_list, leafs):
    """
    Convert summary dictionaries to matrices for visualization.

    Parameters
    ----------
    summary_dic : dict
        Mapping from triplet keys to HyDe output lists.
    a_hyb_to_three_tup_list : list
        List of triplet keys for a hybrid taxon.
    leafs : list
        Leaf names defining matrix order.

    Returns
    -------
    tuple
        (tup_df, gamma_df, pvalue_df) matrices.

    Assumptions
    -----------
    Leaf identifiers match triplet keys.
    """
    tup_df = pd.DataFrame(index=leafs, columns=leafs, data=np.nan, dtype=float)
    gamma_df = pd.DataFrame(index=leafs, columns=leafs, data=np.nan, dtype=float)
    pvalue_df = pd.DataFrame(index=leafs, columns=leafs, data=np.nan, dtype=float)
    for i in a_hyb_to_three_tup_list:
        p1, hyb, p2 = i
        same_tups = summary_dic[i]
        num = len(same_tups)
        gamma = calculate_gamma(same_tups)
        pvalue = calculate_pvalue(same_tups)

        gamma_3 = round(gamma, 3)
        tup_df.loc[p1, p2] = num
        gamma_df.loc[p1, p2] = gamma_3
        pvalue_df.loc[p1, p2] = pvalue

    return tup_df, gamma_df, pvalue_df


# ======================================================
# Section 4: Colormap Utilities
# ======================================================


def save_placeholder_heatmap(filename, message):
    """Save a placeholder heatmap when no valid HyDe summaries are available."""
    fig = plt.figure(figsize=(8, 8))
    ax = fig.add_subplot(111)
    ax.axis("off")
    ax.text(0.5, 0.5, message, ha="center", va="center", fontsize=18, wrap=True)
    plt.savefig(filename + "_hotmap.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def pool_node_records(summary_dic, hyb_dic, node_species, leafs):
    """Count and mean gamma per (P1, P2) cell over all hybrids inside a clade.

    Raw HyDe records of every hybrid in ``node_species`` are pooled per parent
    pair: the count is the number of records and gamma their mean. Cells with
    no record stay NaN (earlier versions averaged per-hybrid tables and filled
    untested cells with 0, so a tested hybrid's gamma was diluted by untested
    ones and empty cells were drawn as 0).
    """
    order = {leaf: i for i, leaf in enumerate(leafs)}
    cells = defaultdict(list)
    for hyb in node_species:
        for key in hyb_dic.get(hyb, []):
            p1, _, p2 = key
            if p1 not in order or p2 not in order:
                continue
            gammas = [float(r[4]) for r in summary_dic[key]]
            # The heat map shows the lower triangle (row later than column in
            # leaf order); gamma is stored as the share of the row parent.
            if order[p1] > order[p2]:
                cells[(p1, p2)].extend(gammas)
            else:
                cells[(p2, p1)].extend(1.0 - g for g in gammas)
    tup_df = pd.DataFrame(index=leafs, columns=leafs, data=np.nan, dtype=float)
    gamma_df = pd.DataFrame(index=leafs, columns=leafs, data=np.nan, dtype=float)
    for (row, col), gammas in cells.items():
        tup_df.loc[row, col] = len(gammas)
        gamma_df.loc[row, col] = round(float(np.mean(gammas)), 3)
    return tup_df, gamma_df


def _average_dataframes(summary_frames):
    """Average aligned DataFrames, returning None when the input is empty."""
    if not summary_frames:
        return None
    result = pd.DataFrame(0.0, index=summary_frames[0].index, columns=summary_frames[0].columns)
    for df in summary_frames:
        result = result.add(df, fill_value=0)
    return result.div(len(summary_frames))


def _all_nan(df):
    return df is None or df.empty or df.isna().all().all()


def hyde_visual_cmap():
    """
    Construct a custom colormap for HyDe visualizations.

    Returns
    -------
    ListedColormap
        Custom blue-to-red colormap.

    Assumptions
    -----------
    Colormap resolution is fixed at 10,000 levels.
    """
    cmap = []
    color = 1
    lucency = 0
    for each in range(5000):
        cmap.insert(each, np.array([0, 0, color, lucency]))
        color = color - (1 / 5000)
        lucency = lucency + (1 / 5000)
    color = 0
    lucency = 1
    for each in range(5000, 10000):
        cmap.insert(each, np.array([color, 0, 0, lucency]))
        color = color + (1 / 5000)
        lucency = lucency - (1 / 5000)
    newcmp = ListedColormap(cmap)
    return newcmp
# ======================================================
# Section 5: Heatmap Construction
# ======================================================


def create_hot_map_node(summary_dic, hyb_dic, node, t, filename):
    """
    Create a heatmap for HyDe summaries at an internal node.

    Parameters
    ----------
    summary_dic : dict
        Mapping from triplet keys to HyDe output lists.
    hyb_dic : dict
        Mapping from hybrid taxa to triplet key lists.
    node : object
        Internal node defining the clade of interest.
    t : object
        Tree object for context.
    filename : str
        Output file prefix.

    Returns
    -------
    None

    Assumptions
    -----------
    Heatmap matrices are square and indexed by leaf names.
    """

    node_s = node.get_leaf_names()
    leafs = t.get_leaf_names()
    tup_result_df, gamma_result_df = pool_node_records(summary_dic, hyb_dic, node_s, leafs)

    if _all_nan(tup_result_df) or _all_nan(gamma_result_df):
        logger.warning("No valid HyDe summaries for node %s; writing a placeholder panel.", node.name)
        save_placeholder_heatmap(filename, f"No valid HyDe summaries for node {node.name}")
        return

    for leaf in node_s:
        tup_result_df.loc[:, leaf] = np.nan
        tup_result_df.loc[leaf] = np.nan
        gamma_result_df.loc[:, leaf] = np.nan
        gamma_result_df.loc[leaf] = np.nan

    mask_upper = np.triu(np.ones_like(gamma_result_df, dtype=bool), k=1)
    tup_result_df[mask_upper] = np.nan
    gamma_result_df[mask_upper] = np.nan
    if _all_nan(gamma_result_df):
        logger.warning("Node %s: all tested parent pairs lie inside the clade; writing a placeholder panel.", node.name)
        save_placeholder_heatmap(filename, f"No parent pairs outside node {node.name}")
        return

    nan_mask = gamma_result_df.isna()
    tup_annot = tup_result_df.map(lambda x: "" if np.isnan(x) else str(int(x))).where(~nan_mask, other="")
    gamma_annot = gamma_result_df.map(lambda x: f"{x:.3f}" if not np.isnan(x) else "")

    fig = plt.figure(figsize=(30, 30))

    border_width = 0.001
    ax_size = [0 + border_width, 0 + border_width, 1 - 2 * border_width, 1 - 2 * border_width]
    ax = fig.add_axes(ax_size)

    newcmp = hyde_visual_cmap()

    sns.heatmap(
        tup_result_df,
        annot=tup_annot,
        fmt="",
        cmap="Greys",
        mask=nan_mask,
        ax=ax,
        annot_kws={"color": "#FFFFFF", "size": 60, "va": "top"},
        xticklabels=False,
        yticklabels=False,
        cbar=False,
        linewidths=1.5,
        linecolor="black",
        square=True,
    )

    sns.heatmap(
        gamma_result_df,
        annot=gamma_annot,
        fmt="",
        cmap="Greys",
        mask=nan_mask,
        ax=ax,
        annot_kws={"color": "#F5EF70", "size": 60, "va": "bottom"},
        xticklabels=False,
        yticklabels=False,
        cbar=False,
        linewidths=1.5,
        linecolor="black",
        square=True,
    )

    newcmp = hyde_visual_cmap()

    sns.heatmap(
        gamma_result_df,
        annot=False,
        cmap=newcmp,
        mask=nan_mask,
        ax=ax,
        xticklabels=False,
        yticklabels=False,
        cbar=False,
        cbar_kws={"shrink": 0.6},
        vmin=0,
        vmax=1,
        linewidths=1.5,
        linecolor="black",
        square=True,
    )

    gamma_masked = np.ma.masked_invalid(gamma_result_df.values)
    m = ax.imshow(gamma_masked, norm=colors.Normalize(vmin=0, vmax=1), cmap=newcmp)
    position = fig.add_axes([0.9, 0.2, 0.05, 0.7])
    cbar = plt.colorbar(m, cax=position)
    cbar.ax.tick_params(labelsize=40)
    plt.savefig(filename + "_hotmap.png", dpi=200)
    plt.cla()
    plt.close("all")


def create_hot_map_leaf(summary_dic, a_hyb_to_three_tup_list, t, filename):
    """
    Create a heatmap for HyDe summaries at the leaf level.

    Parameters
    ----------
    summary_dic : dict
        Mapping from triplet keys to HyDe output lists.
    a_hyb_to_three_tup_list : list
        Triplet keys for a given hybrid.
    t : object
        Tree object defining leaf order.
    filename : str
        Output file prefix.

    Returns
    -------
    None

    Assumptions
    -----------
    Leaf names in the tree match those in triplet keys.
    """
    sp = t.get_leaf_names()
    tup_df = pd.DataFrame(index=sp, columns=sp, data=np.nan, dtype=float)
    gamma_df = pd.DataFrame(index=sp, columns=sp, data=np.nan, dtype=float)
    pvalue_df = pd.DataFrame(index=sp, columns=sp, data=np.nan, dtype=float)

    for i in a_hyb_to_three_tup_list:
        p1, hyb, p2 = i
        if p1 not in sp or p2 not in sp:
            logger.warning("%s or %s is not in sp.", p1, p2)
            continue
        same_tups = summary_dic[i]
        num = len(same_tups)
        gamma = calculate_gamma(same_tups)
        pvalue = calculate_pvalue(same_tups)

        tup_df.at[p1, p2] = num
        gamma_df.at[p1, p2] = round(gamma, 3)
        pvalue_df.at[p1, p2] = pvalue

    fig = plt.figure(figsize=(30, 30))

    border_width = 0.001
    ax_size = [0 + border_width, 0 + border_width, 1 - 2 * border_width, 1 - 2 * border_width]
    ax = fig.add_axes(ax_size)

    processed_pairs = set()
    for p1 in sp:
        for p2 in sp:
            if p1 != p2:
                pair_key = tuple(sorted([p1, p2]))
                if pair_key in processed_pairs:
                    continue
                processed_pairs.add(pair_key)

                pvalue_p1_p2 = pvalue_df.loc[p1, p2]
                pvalue_p2_p1 = pvalue_df.loc[p2, p1]

                if np.isnan(pvalue_p1_p2) and np.isnan(pvalue_p2_p1):
                    continue
                elif np.isnan(pvalue_p1_p2):
                    gamma_df.loc[p1, p2] = np.nan
                elif np.isnan(pvalue_p2_p1):
                    gamma_df.loc[p2, p1] = np.nan
                elif pvalue_p1_p2 > pvalue_p2_p1:
                    gamma_df.loc[p1, p2] = np.nan
                else:
                    gamma_df.loc[p2, p1] = np.nan

    nan_mask = gamma_df.isna()
    if nan_mask.all().all():
        hybrid_name = "unknown"
        if a_hyb_to_three_tup_list:
            hybrid_name = a_hyb_to_three_tup_list[0][1]
        logger.warning("No valid HyDe summaries for hybrid %s; writing a placeholder panel.", hybrid_name)
        save_placeholder_heatmap(filename, f"No valid HyDe summaries for hybrid {hybrid_name}")
        return

    newcmp = hyde_visual_cmap()

    sns.heatmap(
        gamma_df,
        annot=False,
        cmap=newcmp,
        mask=nan_mask,
        ax=ax,
        xticklabels=False,
        yticklabels=False,
        cbar=False,
        cbar_kws={"shrink": 0.6},
        vmin=0,
        vmax=1,
        linewidths=1.5,
        linecolor="black",
        square=True,
    )

    # Keep the original white/yellow text semantics, but separate the two
    # labels vertically so they stay readable in small cells.
    count_font_size = max(10, int(300 / max(len(sp), 1)))
    gamma_font_size = max(9, int(270 / max(len(sp), 1)))
    for row_idx, p1 in enumerate(sp):
        for col_idx, p2 in enumerate(sp):
            if nan_mask.loc[p1, p2]:
                continue
            count_val = tup_df.loc[p1, p2]
            gamma_val = gamma_df.loc[p1, p2]
            if np.isnan(count_val) or np.isnan(gamma_val):
                continue
            ax.text(
                col_idx + 0.50,
                row_idx + 0.30,
                f"{int(count_val)}",
                ha="center",
                va="center",
                fontsize=count_font_size,
                fontweight="bold",
                color="#FFFFFF",
            )
            ax.text(
                col_idx + 0.50,
                row_idx + 0.74,
                f"{gamma_val:.3f}",
                ha="center",
                va="center",
                fontsize=gamma_font_size,
                fontweight="bold",
                color="#F5EF70",
            )

    norm = colors.Normalize(vmin=0, vmax=1)
    m = plt.cm.ScalarMappable(norm=norm, cmap=newcmp)
    m.set_array([])
    position = fig.add_axes([0.9, 0.2, 0.05, 0.7])
    cbar = plt.colorbar(m, cax=position)
    cbar.ax.tick_params(labelsize=40)
    cbar.set_label("Heatmap of y Values", fontsize=20, labelpad=2)

    plt.savefig(filename + "_hotmap.png", dpi=300)
    plt.cla()
    plt.close("all")


def combine_fig(prefix, mode="leaf"):
    """
    Combine tree and heatmap images into a single figure.

    Parameters
    ----------
    prefix : str
        Output file prefix including directory and basename.

    Returns
    -------
    None

    Assumptions
    -----------
    Required image files exist and can be loaded by PIL.
    """
    treepic = Image.open(f"{prefix}_img_faces.png")
    treepic_size = treepic.size

    treepic_rotate = treepic.rotate(90, expand=1)
    rotate_size = treepic_rotate.size

    min_width = max(
        treepic_size[0] + treepic_size[1] + 60,
        treepic_size[0] + rotate_size[0] + 60,
    )
    min_height = max(
        treepic_size[1] + rotate_size[1] + 60,
        treepic_size[0] + treepic_size[1] + 60,
    )
    combine_fig_size = max(min_width, min_height)

    combine = Image.new("RGB", (combine_fig_size, combine_fig_size), "#FFFFFF")

    combine.paste(treepic, (40, 40))

    rotate_x = min(treepic_size[0] + 20, combine_fig_size - rotate_size[0] - 20)
    rotate_y = min(treepic_size[1] + 20, combine_fig_size - rotate_size[1] - 20)
    combine.paste(treepic_rotate, (rotate_x, rotate_y))

    hotpic = Image.open(f"{prefix}_hotmap.png")
    hotpic.thumbnail((treepic_size[1], treepic_size[1]))
    hotmap_x = min(treepic_size[0] + 20, combine_fig_size - hotpic.size[0] - 20)
    hotmap_y = 40
    combine.paste(hotpic, (hotmap_x, hotmap_y))

    draw = ImageDraw.Draw(combine)

    base_font_size = max(16, int(combine_fig_size / 50))
    title_font_size = max(18, int(combine_fig_size / 45))
    legend_font_size = max(14, int(combine_fig_size / 55))

    _font_paths = [
        "/System/Library/Fonts/Arial.ttf",
        "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
        "/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf",
        "C:/Windows/Fonts/arial.ttf",
    ]
    _loaded_font = None
    for _fp in _font_paths:
        try:
            _loaded_font = _fp
            ImageFont.truetype(_fp, base_font_size)
            break
        except (IOError, OSError):
            _loaded_font = None

    if _loaded_font:
        font_title = ImageFont.truetype(_loaded_font, title_font_size)
        font_legend = ImageFont.truetype(_loaded_font, legend_font_size)
    else:
        font_title = ImageFont.load_default()
        font_legend = ImageFont.load_default()

    max_width = combine_fig_size
    max_height = combine_fig_size

    y_text = "gamma (HyDe)"
    y_text_x = max(10, min(50, max_width - 200))
    y_text_y = 15
    draw.text((y_text_x, y_text_y), y_text, fill="black", font=font_title)

    oney_text = "1-y (complement)"
    legend_spacing = max(18, int(legend_font_size * 1.3))
    legend_lines = [
        "Red: focal hybrid" if mode == "leaf" else "Red: focal clade",
        "Yellow: gamma values",
        "White: tested combinations",
    ]
    if mode == "node":
        legend_lines.insert(1, "Blue: target node label")

    legend_box_height = int((len(legend_lines) + 1) * legend_spacing + 24)
    legend_x = 24
    legend_y = max_height - legend_box_height - 24

    draw.text((legend_x + 14, legend_y + 10), oney_text, fill="black", font=font_title)

    line_y = legend_y + 10 + legend_spacing * 1.4
    for line in legend_lines:
        color = "black"
        if line.startswith("Red:"):
            color = "red"
        elif line.startswith("Blue:"):
            color = "blue"
        elif line.startswith("Yellow:"):
            color = "yellow"
        draw.text((legend_x + 14, line_y), line, fill=color, font=font_legend)
        line_y += legend_spacing

    from phylotracer.figure_io import save_pil_png_and_svg

    save_pil_png_and_svg(combine, prefix)


# ======================================================
# Section 6: Main Visualization Pipelines
# ======================================================


def hyde_visual_leaf_main(out_file_name, sptree, output_dir=None):
    """
    Generate HyDe-summary visualizations centered on leaves.

    Parameters
    ----------
    out_file_name : str
        Path to HyDe output file.
    sptree : object
        Species tree object.
    output_dir : str or None
        Output directory (default: current working directory).

    Returns
    -------
    None

    Assumptions
    -----------
    Output files are writable in the specified output directory.
    """
    if output_dir is None:
        output_dir = os.getcwd()
    out1 = parse_hyde_out(out_file_name)
    check_rows_to_draw(out1, sptree, out_file_name, "leaf")
    warn_rows_not_in_tree(out1, sptree, out_file_name)
    result1 = calculate_three_tup(out1)
    hybrid_dic1 = get_hybrid_dic(result1)
    for k, v in hybrid_dic1.items():
        logger.info("%s is processing", k)
        prefix = os.path.join(output_dir, k)
        t1 = sptree.copy()
        generate_tree_leaf(t1, k, prefix)
        create_hot_map_leaf(result1, v, t1, prefix)
        combine_fig(prefix, mode="leaf")
        if os.path.exists(f"{prefix}_hotmap.png"): os.remove(f"{prefix}_hotmap.png")  # guard
        if os.path.exists(f"{prefix}_img_faces.png"): os.remove(f"{prefix}_img_faces.png")  # guard


def hyde_visual_node_main(out_file_name, sptree, output_dir=None):
    """
    Generate HyDe-summary visualizations centered on internal nodes.

    Parameters
    ----------
    out_file_name : str
        Path to HyDe output file.
    sptree : object
        Species tree object.
    output_dir : str or None
        Output directory (default: current working directory).

    Returns
    -------
    None

    Assumptions
    -----------
    Internal nodes are numbered prior to visualization.
    """
    if output_dir is None:
        output_dir = os.getcwd()
    out1 = parse_hyde_out(out_file_name)
    check_rows_to_draw(out1, sptree, out_file_name, "node")
    warn_rows_not_in_tree(out1, sptree, out_file_name)
    result1 = calculate_three_tup(out1)
    hybrid_dic1 = get_hybrid_dic(result1)

    num_tre_node(sptree)
    nodes = [i for i in sptree.traverse() if not i.is_leaf()]

    for node in nodes:
        if node.is_root():
            continue
        else:
            logger.info("%s is processing", node.name)
            prefix = os.path.join(output_dir, node.name)
            t1 = sptree.copy()
            generate_tree_node(t1, node, prefix)
            create_hot_map_node(result1, hybrid_dic1, node, t1, prefix)
            combine_fig(prefix, mode="node")
            if os.path.exists(f"{prefix}_hotmap.png"): os.remove(f"{prefix}_hotmap.png")  # guard
            if os.path.exists(f"{prefix}_img_faces.png"): os.remove(f"{prefix}_img_faces.png")  # guard


# ======================================================
# Section 7: CLI Entry Point
# ======================================================

if __name__ == "__main__":
    # One interface: running this module directly is the same as `PhyloTracer Hybrid_Visualizer ...`
    # (input checks, skipped_trees.tsv, run_info.json and exit codes included).
    import sys

    from phylotracer.Phylo_Tracer import main

    sys.argv = [sys.argv[0], "Hybrid_Visualizer"] + sys.argv[1:]
    main()


def plot_integrated(rows, tests, focal):
    """Draw one vector heatmap and one group plot per sampled trio."""
    from pathlib import Path
    from matplotlib.patches import Rectangle
    from phylotracer.hybrid_workflow import valid

    by_trio = defaultdict(dict)
    for row in rows:
        trio = tuple(sorted((row["P1"], row["Hybrid"], row["P2"])))
        by_trio[trio][row["Hybrid"]] = row
    folder = Path("figures")
    folder.mkdir(exist_ok=True)
    ink, muted, accent = "#18354A", "#627886", "#AF4825"
    with plt.rc_context({"svg.fonttype": "none", "pdf.fonttype": 42, "font.size": 9,
                         "text.color": ink, "axes.edgecolor": muted, "axes.labelcolor": ink,
                         "xtick.color": muted, "ytick.color": ink, "text.parse_math": False}):
        for i, (trio, entries) in enumerate(sorted(by_trio.items()), 1):
            suffix = f"_{i:04d}" if len(by_trio) > 1 else ""
            tree = focal.copy("deepcopy")
            tree.prune(trio)
            order = tree.get_leaf_names()
            width = max(8, 6 + .19 * max(map(len, trio)))
            for kind in ("hybrid_gamma", "group_consistency"):
                heat = kind == "hybrid_gamma"
                k = entries[order[0]]["groups"]
                fig, (labels, ax) = plt.subplots(1, 2, figsize=(width, 2.85),
                    gridspec_kw={"width_ratios": [1.25, 1], "wspace": .05})
                fig.subplots_adjust(top=.77, bottom=.26, left=.04, right=.95)
                fig.text(.04, .91, "Grouped HyDe" if heat else "Variation across gene groups",
                         size=13, weight="bold")
                fig.text(.95, .91, "Outgroup   " + entries[order[0]]["outgroup"], ha="right", color=muted)
                labels.set(xlim=(0, 1), ylim=(2.5, -.5))
                labels.axis("off")
                labels.text(.17, -.58, "Candidate H", color=muted)
                labels.text(.51, -.58, "P1  ×  P2", color=muted)
                xy = {}
                for node in tree.traverse("postorder"):
                    if node.is_leaf():
                        xy[node] = (.14, order.index(node.name))
                    else:
                        children = [xy[c] for c in node.children]
                        x = min(a for a, _ in children) - .055
                        y = np.mean([b for _, b in children])
                        xy[node] = x, y
                        for a, b in children:
                            labels.plot([a, x, x], [b, b, y], color=muted, lw=1)
                ax.set(ylim=(2.5, -.5), xlim=(0, k+1 if heat else 1), yticks=[])
                if heat:
                    ax.axis("off")
                    for j in range(k):
                        if j % max(1, (k+9)//10) == 0:
                            ax.text(j+.5, -.58, f"G{j+1}", ha="center", color=muted, size=8)
                    ax.text(k+.5, -.58, "Med.", ha="center", weight="bold", size=8)
                else:
                    ax.spines[["top", "left", "right"]].set_visible(False)
                    ax.set_xticks(np.linspace(0, 1, 5))
                    ax.grid(axis="x", color="#E1E7EB", lw=.7)
                for y, h in enumerate(order):
                    row = entries[h]
                    p, q = row["P1"], row["P2"]
                    hit = row["p_adjusted"] is not None and row["p_adjusted"] <= .05
                    labels.text(.17, y, h + (" *" if hit else ""), va="center", weight="bold",
                                color=accent if hit else ink)
                    labels.text(.51, y, p+" × "+q, va="center")
                    values = [t["Gamma"] if valid(t) else None for t in tests[p, h, q]]
                    for j, g in enumerate(values + [row["gamma_median"]]):
                        if heat:
                            color = "#E7EBED" if g is None else plt.get_cmap("viridis")(.1+.82*g)
                            ax.add_patch(Rectangle((j+.02, y-.465), .96, .93, fc=color, lw=0))
                            if k <= 8:
                                ax.text(j+.5, y, "–" if g is None else f"{g:.2f}", ha="center",
                                        va="center", color="white" if g is not None and g < .56 else ink,
                                        size=8, weight="bold" if j == k else "normal")
                        elif g is not None:
                            offset = 0 if j == k else .5*((j+.5)/k-.5)
                            ax.scatter(g, y+offset, s=36 if j == k else 21, marker="D" if j == k else "o",
                                       color=accent if j == k else "#167D81", ec="white", lw=.6, zorder=3)
                note = ("γ by group and median   ·   Grey = unavailable   ·   Dark to light = 0 to 1"
                        if heat else "γ   ·   Circles = valid groups   ·   Diamonds = medians")
                fig.text(.04, .06, note, color=muted, size=8)
                fig.text(.95, .06, "* Holm P ≤ 0.05", ha="right", color=accent, size=8)
                from phylotracer.figure_io import save_matplotlib_figure

                save_matplotlib_figure(fig, folder / f"{kind}{suffix}", dpi=300, bbox_inches="tight", pad_inches=.12)
                plt.close(fig)
