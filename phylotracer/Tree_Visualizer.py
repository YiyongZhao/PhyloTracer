"""
Tree rendering and annotation utilities for the PhyloTracer pipeline.

This module provides visualization helpers for gene and species trees,
including branch-length realignment, duplication annotation, and
multi-category tip labeling for publication-quality figures.
"""
from __future__ import annotations

import logging
import math
import multiprocessing
import os
import re
import string

import numpy as np
import pandas as pd
from ete3 import Tree
try:
    from ete3 import NodeStyle, RectFace, TextFace, TreeStyle
except ImportError:
    NodeStyle = None
    RectFace = None
    TextFace = None
    TreeStyle = None
from tqdm import tqdm

from phylotracer import (
    annotate_gene_tree,
    find_dup_node,
    is_rooted,
    num_tre_node,
    read_phylo_tree,
    rename_input_tre,
    root_tre_with_midpoint_outgroup,
    get_species_list,
    stable_color_for_label,
    strip_unknown_supports,
)
from phylotracer.parallel import map_ordered, set_worker_context, worker_context


# ======================================================
# Section 2: Duplication and TreeStyle Utilities
# ======================================================


def dup_nodeids_from_numbered_gfs(
    phylo_t: object,
    species_tree: object,
    gd_support: int = 50,
    subclade_support: int = 0,
    dup_species_num: int = 2,
    dup_species_proportion: float = 0,
    deepvar: int = 1,
) -> tuple:
    """
    Number nodes and infer duplication events in a gene tree.

    Parameters
    ----------
    phylo_t : object
        ETE gene tree to be rooted and numbered.
    species_tree : object
        ETE species tree used for duplication inference.

    Returns
    -------
    tuple
        A tuple of (numbered_tree, duplication_node_list).

    Assumptions
    -----------
    Midpoint rooting is appropriate if the tree is not rooted.
    """
    if not is_rooted(phylo_t):
        phylo_t = root_tre_with_midpoint_outgroup(phylo_t)
    phylo_t = num_tre_node(phylo_t)
    annotate_gene_tree(phylo_t, species_tree)
    dup_node_list = find_dup_node(
        phylo_t,
        species_tree,
        gd_support,
        subclade_support,
        dup_species_num,
        dup_species_proportion,
        deepvar,
        support_scale_mode="auto",
    )
    phylo_t1 = plain_tree_copy(phylo_t)
    num_tre_node(phylo_t1)
    return phylo_t1, dup_node_list


def plain_tree_copy(tree: object) -> Tree:
    """A plain ete3 ``Tree`` with the topology, branch lengths and supports of ``tree``.

    Written and re-parsed (not ``copy()``: a ``PhyloTree`` copy would be drawn with
    ete3's PhyloTree layout). An unknown (NaN) support is written without a label,
    which ete3 can read back, and set to NaN again (WD2-02: ``nan`` could not be
    re-parsed and stopped the run).
    """
    copy = Tree(strip_unknown_supports(tree.write()))
    for src, dst in zip(tree.traverse(), copy.traverse()):
        if math.isnan(src.support):
            dst.support = src.support
    return copy


def create_tree_style(tree_style: str, tree_id: str, visual: bool = False) -> object:
    """
    Create a TreeStyle configuration for gene tree rendering.

    Parameters
    ----------
    tree_style : str
        Display mode for the tree (e.g., "circular", "rectangular").
    tree_id : str
        Tree identifier displayed in the title.
    visual : bool, optional
        Whether to include duplication event legend entries.

    Returns
    -------
    object
        Configured TreeStyle object.

    Assumptions
    -----------
    TreeStyle and TextFace are available from the ETE toolkit.
    """
    ts = TreeStyle()
    ts.title.add_face(TextFace("★", fgcolor="white", ftype="Arial"), column=0)
    ts.title.add_face(TextFace(tree_id, ftype="Arial"), column=1)
    if visual:
        ts.title.add_face(TextFace("★", fgcolor="red", ftype="Arial"), column=0)
        ts.title.add_face(
            TextFace("Gene duplication event", ftype="Arial"),
            column=1,
        )
    ts.mode = tree_style
    ts.scale = 20
    ts.show_border = True
    ts.margin_bottom = 20
    ts.margin_left = 20
    ts.margin_right = 50
    ts.margin_top = 20
    ts.show_leaf_name = False
    ts.show_branch_support = True
    ts.extra_branch_line_type = 0
    ts.extra_branch_line_color = "black"
    ts.complete_branch_lines_when_necessary = True
    ts.draw_guiding_lines = False
    ts.guiding_lines_type = 0
    ts.guiding_lines_color = "black"
    ts.branch_vertical_margin = -1

    return ts


def set_node_style(
    node: object,
    dup_node_name_list: list,
    visual: bool = False,
) -> object:
    """
    Configure node styling and optionally mark duplication events.

    Parameters
    ----------
    node : object
        ETE node to be styled.
    dup_node_name_list : list
        List of node names that represent duplication events.
    visual : bool, optional
        Whether to add duplication event markers.

    Returns
    -------
    object
        Configured NodeStyle object.

    Assumptions
    -----------
    Species labels can be extracted by ``get_species_list``.
    """
    nstyle = NodeStyle()
    nstyle["vt_line_width"] = 1
    nstyle["hz_line_width"] = 1
    nstyle["vt_line_type"] = 0
    nstyle["hz_line_type"] = 0
    nstyle["size"] = 0
    nstyle["shape"] = "circle"
    nstyle["fgcolor"] = "black"

    if visual:
        if node.name in dup_node_name_list:
            node.add_face(
                TextFace("★", fsize=7, fgcolor="red", ftype="Arial"),
                column=1,
                position="branch-top",
            )

    node.set_style(nstyle)


# ======================================================
# Section 3: TreeStyle Assembly
# ======================================================


def get_treestyle(
    Phylo_t: object,
    tree_style: str,
    tre_ID: str,
    visual: bool = False,
    species_tree: object = None,
    gd_support: int = 50,
    subclade_support: int = 0,
    dup_species_num: int = 2,
    dup_species_proportion: float = 0,
    deepvar: int = 1,
) -> object:
    """
    Build a styled tree and TreeStyle for rendering.

    Parameters
    ----------
    Phylo_t : object
        ETE gene tree object to be styled.
    tree_style : str
        Display mode for the tree.
    tre_ID : str
        Tree identifier for labeling.
    visual : bool, optional
        Whether to include duplication event markers.
    species_tree : object, optional
        Species tree used for duplication inference.

    Returns
    -------
    object
        A tuple of (styled_tree, tree_style_object).

    Assumptions
    -----------
    Duplication inference requires a valid species tree.
    """
    if visual:
        Phylo_t1, dup_node_list = dup_nodeids_from_numbered_gfs(
            Phylo_t,
            species_tree,
            gd_support=gd_support,
            subclade_support=subclade_support,
            dup_species_num=dup_species_num,
            dup_species_proportion=dup_species_proportion,
            deepvar=deepvar,
        )
    else:
        Phylo_t1 = plain_tree_copy(Phylo_t)
        num_tre_node(Phylo_t1)
        dup_node_list = []
    ts = create_tree_style(tree_style, tre_ID, visual)
    dup_node_name_list = [node.name for node in dup_node_list]
    for node in Phylo_t1.traverse():
        set_node_style(node, dup_node_name_list, visual)

    return Phylo_t1, ts


# ======================================================
# Section 4: Color Mapping Utilities
# ======================================================


def get_color_dict(dictionary: dict) -> dict:
    """
    Generate a color dictionary for categorical labels.

    Parameters
    ----------
    dictionary : dict
        Mapping from identifiers to category labels.

    Returns
    -------
    dict
        Mapping from identifiers to ``category@hexcolor`` strings.

    Assumptions
    -----------
    Categories are finite and can be mapped to a rainbow colormap.
    """
    sps_color_list = {
        k: f"{v}@{stable_color_for_label(v)}"
        for k, v in dictionary.items()
    }
    return sps_color_list


def generate_color_dict(gene_categories: list[dict]) -> list[dict]:
    """
    Generate color dictionaries for multiple gene category mappings.

    Parameters
    ----------
    gene_categories : list[dict]
        List of dictionaries mapping gene identifiers to categories.

    Returns
    -------
    list[dict]
        List of color-mapped dictionaries corresponding to each input.

    Assumptions
    -----------
    Each category dictionary is compatible with ``get_color_dict``.
    """
    return [get_color_dict(category_dict) for category_dict in gene_categories]


def generate_string(index: int) -> str:
    """
    Generate a short suffix label for categorical legends.

    Parameters
    ----------
    index : int
        Index to convert into an alphanumeric suffix.

    Returns
    -------
    str
        Generated suffix string.

    Assumptions
    -----------
    Alphabetic labels are used up to 52 entries before reuse.
    """
    letters = list(string.ascii_uppercase) + list(string.ascii_lowercase)
    if index < len(letters):
        return "@" + letters[index]
    else:
        first_letter = letters[(index - len(letters)) // 52]
        second_letter = letters[(index - len(letters)) % 52]
        return "@" + first_letter + second_letter


def get_new_sorted_dict(gene2fam: dict) -> dict:
    """
    Create a sorted family-to-color mapping with unique suffixes.

    Parameters
    ----------
    gene2fam : dict
        Mapping from gene identifiers to family labels.

    Returns
    -------
    dict
        Mapping from family labels to ``hexcolor@suffix`` strings.

    Assumptions
    -----------
    Family labels are suitable for deterministic sorting.
    """
    uniq_fam = set(get_color_dict(gene2fam).values())
    fam2color = {i.split("@")[0]: i.split("@")[-1] for i in uniq_fam}
    sorted_dict = dict(sorted(fam2color.items(), key=lambda x: x[0], reverse=False))
    for index, key in enumerate(sorted_dict.keys()):
        suffix = generate_string(index)
        sorted_dict[key] += suffix
    return sorted_dict


def fuzzy_match(search_string: str, key: str) -> re.Match:
    """
    Perform a regex-based fuzzy match between a pattern and a key.

    Kept for API compatibility only; Tree_Visualizer no longer uses it
    (gene IDs are matched exactly).

    Parameters
    ----------
    search_string : str
        Regex pattern used for matching.
    key : str
        Candidate string to match.

    Returns
    -------
    re.Match
        Match object if found, otherwise None.

    Assumptions
    -----------
    Regex patterns are valid for the Python ``re`` module.
    """
    return re.search(search_string, key)


# ======================================================
# Section 5: Tip Annotation and Heatmap Rendering
# ======================================================


def tips_mark(
    Phylo_t1: object,
    voucher2taxa_dic: dict,
    color_dicts: list,
    sps_color_dict: dict,
    tre_ID,
    ts,
    new_named_gene2gene_dic: dict,
    dir_path,
    gene_color_dict=None,
    df=None,
    keep_branch: object = "1",
    category_headers: list | None = None,
) -> object:
    """
    Annotate tree tips with categorical colors and optional heatmap values.

    Parameters
    ----------
    Phylo_t1 : object
        ETE tree object to annotate.
    voucher2taxa_dic : dict
        Mapping from voucher identifiers to taxa labels.
    color_dicts : list
        List of color dictionaries for gene categories.
    sps_color_dict : dict
        Color dictionary for species labels.
    tre_ID : object
        Tree identifier used in output filenames.
    ts : object
        TreeStyle configuration for rendering.
    new_named_gene2gene_dic : dict
        Mapping from renamed gene identifiers to original gene identifiers.
    dir_path : object
        Output directory for rendered PDFs.
    gene_color_dict : dict, optional
        Color dictionary for gene families.
    df : object, optional
        DataFrame containing heatmap values for tips.

    Returns
    -------
    object
        Rendered tree output from ``Tree.render``.

    Assumptions
    -----------
    The tree is compatible with ETE faces and rendering APIs.
    """

    def add_face_to_node(
        node: object,
        face: object,
        column: int,
        position: str = "aligned",
    ) -> None:
        """
        Add a face to a node only once at a given column and position.

        Parameters
        ----------
        node : object
            Tree node receiving the face.
        face : object
            Face object to be attached.
        column : int
            Column index for aligned faces.
        position : str, optional
            Face position relative to the node.

        Returns
        -------
        None

        Assumptions
        -----------
        Face identity can be tracked by node, column, and position.
        """
        if (node, column, position) not in faces_added:
            node.add_face(face, column=column, position=position)
            faces_added.add((node, column, position))

    def generate_face_mark(
        node: object,
        species: str,
        column: int,
        color_dict: dict,
    ) -> None:
        """
        Add a colored categorical face for a given species.

        Parameters
        ----------
        node : object
            Tree node to annotate.
        species : str
            Species label for the node.
        column : int
            Column index for the face.
        color_dict : dict
            Mapping from species to color-coded labels.

        Returns
        -------
        None

        Assumptions
        -----------
        Color dictionary values follow the ``label@hexcolor`` format.
        """
        if (node, column, "aligned") not in faces_added:
            if species in color_dict:
                color = color_dict[species].split("@")[ -1]
                face = TextFace(
                    "  ▐" + "  " + color_dict[species].split("@")[0],
                    fgcolor=color,
                    ftype="Arial",
                )
                add_face_to_node(node, face, column, position="aligned")
            else:
                color = "white"
                face = TextFace(
                    "  ▐" + "  " + "" * len(species),
                    fgcolor=color,
                    ftype="Arial",
                )
                add_face_to_node(node, face, column, position="aligned")

    def add_species_face(
        node: object,
        gene: str,
        species: str,
        sps_color_dict: dict,
    ) -> None:
        """
        Add gene and species labels with species-based coloring.

        Parameters
        ----------
        node : object
            Tree node to annotate.
        gene : str
            Gene label for the node.
        species : str
            Species label for the node.
        sps_color_dict : dict
            Species color dictionary.

        Returns
        -------
        None

        Assumptions
        -----------
        Species labels are present in ``sps_color_dict``.
        """
        if species in sps_color_dict:
            color = sps_color_dict[species].split("@")[ -1]
            gene_face = TextFace(
                " " + gene,
                fgcolor=color,
                ftype="Arial",
                fstyle="italic",
            )
            gene_pos = "aligned" if str(keep_branch) != "1" else "branch-right"
            # ete3 does not support negative column indices.
            node.add_face(gene_face, column=0, position=gene_pos)
        if species in sps_color_dict:
            color = sps_color_dict[species].split("@")[ -1]
            species_face = TextFace(
                "  ▐" + "  " + sps_color_dict[species].split("@")[0],
                fgcolor=color,
                ftype="Arial",
                fstyle="italic",
            )
            add_face_to_node(node, species_face, 0, position="aligned")

    def add_gene_face(node: object, gene: str, column: int) -> None:
        """
        Add a gene family face for matched gene patterns.

        Parameters
        ----------
        node : object
            Tree node to annotate.
        gene : str
            Gene label for matching.
        column : int
            Column index for the face.

        Returns
        -------
        None

        Assumptions
        -----------
        ``gene_color_dict`` uses ``label@hexcolor`` values.
        """
        # Exact gene IDs only: a regex/prefix search gave gene Aa_10 the entry of Aa_1.
        matched_value = gene_color_dict.get(gene)
        if matched_value:
            color = matched_value.split("@")[ -1]
            face5 = TextFace(
                "  ▐" + "  " + matched_value.split("@")[0],
                fgcolor=color,
                ftype="Arial",
            )
            add_face_to_node(node, face5, column, position="aligned")

    def get_color(value: float) -> str:
        """
        Map a numeric value to a discrete heatmap color.

        Parameters
        ----------
        value : float
            Numeric value for color mapping.

        Returns
        -------
        str
            Hex color code for the given value.

        Assumptions
        -----------
        Values outside defined bins use the highest intensity color.
        """
        if np.isnan(value):
            return "white"
        else:
            if 0 <= value <= 10:
                return "#006599"
            elif 10 < value <= 20:
                return "#408ca6"
            elif 20 < value <= 30:
                return "#7fb2b2"
            elif 30 < value <= 40:
                return "#bfd9bf"
            elif 40 < value <= 50:
                return "#ffffcc"
            elif 50 < value <= 60:
                return "#f7deab"
            elif 60 < value <= 70:
                return "#eebc88"
            elif 70 < value <= 80:
                return "#e69966"
            elif 80 < value <= 90:
                return "#dc7845"
            elif 90 < value <= 100:
                return "#d55623"
            else:
                return "#cc3300"

    def add_heat_map_to_node(
        tree: object,
        df: pd.DataFrame,
        new_named_gene2gene_dic: dict,
        start_col: int,
    ) -> None:
        """
        Add heatmap faces to tree tips based on a DataFrame.

        Parameters
        ----------
        tree : object
            Tree whose tips are annotated.
        df : pd.DataFrame
            DataFrame with rows keyed by gene labels.
        new_named_gene2gene_dic : dict
            Mapping from node names to gene names.
        start_col : int
            Starting column for heatmap faces.

        Returns
        -------
        None

        Assumptions
        -----------
        Rows are matched to genes by exact ID. A gene that is not a row of the
        matrix is drawn with empty (#F5F5F5) cells; earlier versions searched
        the row IDs as regular expressions in the gene name, so gene Aa_10
        received the values of row Aa_1.
        """
        columns = df.columns.tolist()
        df_index_set = set(df.index)
        for node in tree:
            gene = new_named_gene2gene_dic[node.name]
            matched_key = gene if gene in df_index_set else None
            for ind, col_name in enumerate(columns):
                col_idx = start_col + ind
                if node.is_leaf() and matched_key in df.index:
                    color = get_color(df[col_name][matched_key])
                else:
                    color = "#F5F5F5"
                face = RectFace(width=10, height=10, fgcolor=color, bgcolor=color)
                node.add_face(face, column=col_idx, position="aligned")

    def add_header_to_tree(ts: any, df: pd.DataFrame, new_start: int) -> None:
        """
        Add rotated column headers for heatmap values.

        Parameters
        ----------
        ts : any
            TreeStyle object receiving the header.
        df : pd.DataFrame
            DataFrame providing column labels.
        new_start : int
            Starting column for header placement.

        Returns
        -------
        None

        Assumptions
        -----------
        Column labels are short enough to be displayed vertically.
        """
        labels = df.columns.to_list()
        for ind, i in enumerate(labels):
            face = TextFace(" " + i, fgcolor="black", ftype="Arial", fsize=9)
            face.rotation = -90
            face.vt_align = 2
            ts.aligned_header.add_face(face, new_start + ind)

    def add_category_headers_to_tree(ts: any, headers: list[str], start_col: int = 1) -> None:
        """
        Add plain-text headers for --gene_categories columns.

        Parameters
        ----------
        ts : any
            TreeStyle object receiving aligned headers.
        headers : list[str]
            Header labels in the same order as category files.
        start_col : int, optional
            Starting aligned column index for category markers.
        """
        def _header_face(label: str) -> TextFace:
            # Match the same visual left anchor used by label faces ("  ▐  <label>")
            # so headers and labels start at the same horizontal position.
            face = TextFace("    " + str(label), fgcolor="black", ftype="Arial", fsize=9)
            face.hz_align = 0
            face.margin_left = 0
            face.margin_right = 0
            return face

        if not headers:
            # Keep species header even when no extra category file is provided.
            ts.aligned_header.add_face(_header_face("Species"), 0)
            return
        ts.aligned_header.add_face(_header_face("Species"), 0)
        for idx, label in enumerate(headers):
            ts.aligned_header.add_face(_header_face(str(label)), start_col + idx)

    def add_color_bar(ts: any) -> None:
        """
        Add a heatmap color bar legend to the tree visualization.

        Parameters
        ----------
        ts : any
            TreeStyle object receiving the legend.

        Returns
        -------
        None

        Assumptions
        -----------
        Heatmap bins are fixed to the predefined value ranges.
        """
        ts.legend.add_face(TextFace(" "), column=0)
        bar_face = TextFace("Color Bar ", ftype="Arial")
        ts.legend.add_face(bar_face, column=0)
        cols = [
            "#006599",
            "#408ca6",
            "#7fb2b2",
            "#bfd9bf",
            "#ffffcc",
            "#f7deab",
            "#eebc88",
            "#e69966",
            "#dc7845",
            "#d55623",
            "#cc3300",
        ]
        bounds = [0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100]
        col_dic = dict(zip(bounds, cols))
        n = 1
        for k, v in col_dic.items():
            colorbar_face = RectFace(width=20, height=20, fgcolor=v, bgcolor=v)
            ts.legend.add_face(TextFace(" " + str(k)), column=n)
            ts.legend.add_face(colorbar_face, column=n)
            n += 1
        ts.legend_position = 2

    faces_added = set()
    add_category_headers_to_tree(ts, category_headers or [], start_col=1)

    for node in Phylo_t1.traverse():
        if node.is_leaf():
            gene = new_named_gene2gene_dic[node.name]
            rename_species = node.name.split("_")[0]
            add_species_face(node, gene, rename_species, sps_color_dict)
            column = 1
            for color_dict in color_dicts:
                generate_face_mark(node, gene, column, color_dict)
                column += 1

            if gene_color_dict is not None and gene in gene_color_dict:
                add_gene_face(node, gene, column)
            else:
                face_placeholder = TextFace("  ▐", fgcolor="white", ftype="Arial")
                add_face_to_node(node, face_placeholder, column, position="aligned")
            column += 1
    if df is not None:
        add_heat_map_to_node(Phylo_t1, df, new_named_gene2gene_dic, column if "column" in dir() else 1)  # guard against unbound column
        add_header_to_tree(ts, df, column)
        add_color_bar(ts)

    from phylotracer.figure_io import render_ete_tree

    return render_ete_tree(
        Phylo_t1,
        os.path.join(dir_path, tre_ID),
        w=210,
        units="mm",
        tree_style=ts,
    )


# ======================================================
# Section 6: Gene Family and Species Tree Mapping
# ======================================================


def get_matched_value(gene: str, gene2fam: dict, match_cache: dict = None) -> tuple:
    """
    Match a gene to a family by exact gene ID.

    Parameters
    ----------
    gene : str
        Gene identifier to match.
    gene2fam : dict
        Mapping from gene identifiers to family names.

    Returns
    -------
    tuple
        (matched_gene, matched_family) if found, otherwise (None, None).

    Assumptions
    -----------
    Only exact IDs match. Earlier versions fell back to searching every key
    as a regular expression in the gene name, so gene Aa_10 (absent from the
    map) received the family of Aa_1.
    """
    if match_cache is not None and gene in match_cache:
        return match_cache[gene]
    result = (gene, gene2fam[gene]) if gene in gene2fam else (None, None)
    if match_cache is not None:
        match_cache[gene] = result
    return result


def get_fam_dic(t: any, gene2fam: dict, new_named_gene2gene_dic: dict) -> dict:
    """
    Map gene families to lists of node names in a tree.

    Parameters
    ----------
    t : any
        Tree object to iterate.
    gene2fam : dict
        Mapping from gene identifiers to family names.
    new_named_gene2gene_dic : dict
        Mapping from node names to gene identifiers.

    Returns
    -------
    dict
        Mapping from family names to node name lists.

    Assumptions
    -----------
    Each tree node name is present in ``new_named_gene2gene_dic``.
    """
    fam_dic = {}
    match_cache = {}
    for i in t:
        gene = new_named_gene2gene_dic[i.name]
        match_gene, match_family = get_matched_value(gene, gene2fam, match_cache)
        if match_family and match_family in gene2fam.values():
            fam_dic.setdefault(match_family, []).append(i.name)
    return fam_dic


def find_combinations(my_list: list) -> list:
    """
    Generate all pairwise combinations from a list.

    Parameters
    ----------
    my_list : list
        Input list for combination generation.

    Returns
    -------
    list
        List of tuple pairs representing combinations.

    Assumptions
    -----------
    The list length is finite and combinable.
    """
    combinations = []
    for i in range(len(my_list)):
        for j in range(i + 1, len(my_list)):
            combinations.append((my_list[i], my_list[j]))
    return combinations


def get_dup_family_dic(
    t: any,
    gene2fam: dict,
    new_named_gene2gene_dic: dict,
    dup_nodes: list | None = None,
) -> dict:
    """
    Identify duplication nodes for each gene family.

    Parameters
    ----------
    t : any
        Gene tree object.
    gene2fam : dict
        Mapping from gene identifiers to family labels.
    new_named_gene2gene_dic : dict
        Mapping from node names to gene identifiers.
    dup_nodes : list, optional
        Gene-duplication nodes of ``t`` (``find_dup_node``). A family is
        assigned to a duplication node when it has genes in at least two
        child clades of that node, i.e. the family itself was duplicated there.
        Without ``dup_nodes`` (legacy behaviour, kept for the API only) every
        common ancestor of two family members is returned, which includes
        speciation nodes.

    Returns
    -------
    dict
        Mapping from family labels to sets of duplication node names.
    """
    fam_node_dic = {}
    fam_dic = get_fam_dic(t, gene2fam, new_named_gene2gene_dic)
    if dup_nodes is None:
        for k, v in fam_dic.items():
            nodes = set()
            com = find_combinations(v)
            for i in com:
                clade = t.get_common_ancestor(i)
                nodes.add(clade.name)
            fam_node_dic[k] = nodes
        return fam_node_dic

    fam_of_leaf = {leaf: fam for fam, leaves in fam_dic.items() for leaf in leaves}
    for node in dup_nodes:
        child_families = [
            {fam_of_leaf[leaf] for leaf in child.get_leaf_names() if leaf in fam_of_leaf}
            for child in node.get_children()
        ]
        for fam in set().union(*child_families):
            if sum(fam in fams for fams in child_families) >= 2:
                fam_node_dic.setdefault(fam, set()).add(node.name)
    return fam_node_dic


def mapping_sptree(
    t: any,
    sptree: any,
    sp_node_dic: dict,
    gene2fam: dict,
    new_named_gene2gene_dic: dict,
    gd_support: int = 50,
    subclade_support: int = 0,
    dup_species_num: int = 2,
    dup_species_proportion: float = 0,
    deepvar: int = 1,
) -> None:
    """
    Map gene family duplications onto a species tree.

    Gene duplications are found with the GD rule used by GD_Detector and by
    ``--visual_gd`` (``annotate_gene_tree`` + ``find_dup_node`` with the same
    thresholds; an unrooted gene tree is midpoint-rooted first). A family is
    marked at the species-tree node of a GD (the LCA of the GD clade's
    species) when it has genes in both child clades of the GD. Speciation
    nodes and families without a duplication are never marked.

    Parameters
    ----------
    t : any
        Gene tree object (leaf names renamed to ``voucher_N``).
    sptree : any
        Species tree object (leaf names are vouchers).
    sp_node_dic : dict
        Mapping from species tree node names to gene family sets (updated).
    gene2fam : dict
        Mapping from gene identifiers to family labels.
    new_named_gene2gene_dic : dict
        Mapping from node names to gene identifiers.
    gd_support, subclade_support, dup_species_num, dup_species_proportion, deepvar
        GD thresholds, same meaning and defaults as for ``--visual_gd``.

    Returns
    -------
    None
    """
    if not is_rooted(t):
        t = root_tre_with_midpoint_outgroup(t)
    num_tre_node(t)
    annotate_gene_tree(t, sptree)
    dup_nodes = find_dup_node(
        t,
        sptree,
        gd_support,
        subclade_support,
        dup_species_num,
        dup_species_proportion,
        deepvar,
        support_scale_mode="auto",
    )
    fam_node_dic = get_dup_family_dic(t, gene2fam, new_named_gene2gene_dic, dup_nodes=dup_nodes)
    for k, v in fam_node_dic.items():
        for i in v:
            clade = t & i
            sps = get_species_list(clade)
            uniq_sps = set(sps)
            clade2sptree = sptree.get_common_ancestor(uniq_sps)
            sp_node_dic.setdefault(clade2sptree.name, set()).add(k)


def get_sptree_style(sorted_dict: dict) -> any:
    """
    Create a TreeStyle for species tree rendering with a legend.

    Parameters
    ----------
    sorted_dict : dict
        Mapping from family labels to color and suffix strings.

    Returns
    -------
    any
        Configured TreeStyle object.

    Assumptions
    -----------
    The TreeStyle legend API is available.
    """
    ts = TreeStyle()
    ts.legend_position = 1
    ts.mode = "r"
    ts.scale = 30
    ts.show_scale = False
    ts.force_topology = False
    ts.show_border = True
    ts.margin_bottom = 20
    ts.margin_left = 20
    ts.margin_right = 50
    ts.margin_top = 20
    ts.show_leaf_name = False
    ts.extra_branch_line_type = 0
    ts.extra_branch_line_color = "black"
    ts.complete_branch_lines_when_necessary = True
    ts.draw_guiding_lines = True
    ts.guiding_lines_type = 0
    ts.guiding_lines_color = "black"
    ts.branch_vertical_margin = 4
    for k, v in sorted_dict.items():
        ts.legend.add_face(
            TextFace(v.split("@")[1] + " " + k, fsize=20, fgcolor=v.split("@")[0]),
            column=0,
        )
    return ts


def create_species_mappings(dict_list: list[dict[str, str]]) -> list[dict[str, str]]:
    """
    Derive species-level mappings from gene-level annotations.

    Parameters
    ----------
    dict_list : list[dict[str, str]]
        List of gene-level mappings where the first item is gene2sps and any
        remaining items are optional category mappings.

    Returns
    -------
    list[dict[str, str]]
        Species-level mappings corresponding to each optional category mapping.

    Assumptions
    -----------
    Gene identifiers are shared across the input dictionaries.
    """
    gene2sps = dict_list[0]
    category_maps = dict_list[1:]
    species_maps = []
    for category_map in category_maps:
        species_map = {}
        for gene, sps in gene2sps.items():
            if gene in category_map:
                species_map[sps] = category_map[gene]
        species_maps.append(species_map)
    return species_maps


def mark_gene_to_sptree(
    sptree,
    sp_node_dic: dict,
    gene_categories: list,
    sorted_dict: dict,
    gene2sps: dict,
) -> None:
    """
    Mark gene categories on a species tree using colored faces.

    Parameters
    ----------
    sptree : object
        Species tree object to annotate.
    sp_node_dic : dict
        Mapping from species node names to gene family sets.
    gene_categories : list
        List of gene category dictionaries.
    sorted_dict : dict
        Mapping from family labels to color and suffix strings.
    gene2sps : dict
        Mapping from gene identifiers to species names.
    Returns
    -------
    None

    Assumptions
    -----------
    Species names in the tree match those in gene category dictionaries.
    """
    gene_categories_1 = gene_categories.copy()
    gene_categories_1.insert(0, gene2sps)
    gene_categories_2 = create_species_mappings(gene_categories_1)
    color_dicts = generate_color_dict(gene_categories_2)
    faces_added = set()

    def add_face_to_node(node, face, column, position="aligned"):
        if (node, column, position) not in faces_added:
            node.add_face(face, column=column, position=position)
            faces_added.add((node, column, position))

    def generate_face_mark(node, species, column, color_dict):
        if (node, column, "aligned") not in faces_added:
            if species in color_dict:
                color = color_dict[species].split("@")[ -1]
                face = TextFace(
                    "   ▐" + "  " + color_dict[species].split("@")[0],
                    fgcolor=color,
                    ftype="Arial",
                    fstyle="normal",
                )
                add_face_to_node(node, face, column, position="aligned")
        else:
            entry = color_dict.get(species)
            color = entry.split("@")[-1] if entry else "black"
            face = TextFace("   ▐" + "  ", fgcolor=color, ftype="Arial", fstyle="normal")
            add_face_to_node(node, face, column, position="aligned")

    for i in sptree.traverse():
        if not i.is_leaf():
            for k, v in sp_node_dic.items():
                if i.name == k:
                    n = len(v)
                    for index, value in enumerate(sorted(v)):
                        position = (
                            "branch-top" if n == 1 or index < n / 2 else "branch-bottom"
                        )
                        column = int(index if n == 1 or index < n / 2 else index - n / 2)  # ete3 expects int column

                        entry = sorted_dict.get(value)
                        if entry is not None:
                            i.add_face(
                                TextFace(
                                    entry.split("@")[1],
                                    fgcolor=entry.split("@")[0],
                                ),
                                column=column,
                                position=position,
                            )
        else:
            i.add_face(
                TextFace(i.name, fsize=10, fgcolor="black", ftype="Arial", fstyle="italic"),
                column=0,
                position="aligned",
            )
            column = 1
            species = i.name
            for color_dict in color_dicts:
                generate_face_mark(i, species, column, color_dict)
                column += 1


# ======================================================
# Section 7: Species Tree Styling
# ======================================================


def rename_sptree(sptree) -> None:
    """
    Apply consistent node styling for species tree visualization.

    Parameters
    ----------
    sptree : object
        Species tree object to be styled.

    Returns
    -------
    None

    Assumptions
    -----------
    The tree uses ETE node style settings.
    """
    for i in sptree.traverse():
        nstyle = NodeStyle()
        nstyle["vt_line_width"] = 1
        nstyle["hz_line_width"] = 1
        nstyle["vt_line_type"] = 0
        nstyle["hz_line_type"] = 0
        nstyle["size"] = 0
        nstyle["shape"] = "circle"
        nstyle["fgcolor"] = "black"
        i.set_style(nstyle)


# ======================================================
# Section 8: Main Pipelines (Orchestration)
# ======================================================


def view_main(
    tre_dic,
    sptree,
    gene2new_named_gene_dic,
    voucher2taxa_dic,
    gene_categories,
    tree_style,
    keep_branch,
    new_named_gene2gene_dic,
    category_headers=None,
    gene2fam=None,
    df=None,
    visual: bool = False,
    gd_support: int = 50,
    subclade_support: int = 0,
    dup_species_num: int = 2,
    dup_species_proportion: float = 0,
    deepvar: int = 1,
    threads: int = 1,
):
    """
    Render annotated gene trees with categorical tip markings.

    Parameters
    ----------
    tre_dic : dict
        Mapping from tree IDs to file paths.
    sptree : object
        Species tree used for duplication annotation.
    gene2new_named_gene_dic : dict
        Mapping from gene identifiers to renamed identifiers.
    voucher2taxa_dic : dict
        Mapping from voucher identifiers to taxa labels.
    gene_categories : list
        List of gene category dictionaries for coloring.
    tree_style : str
        Tree display mode.
    keep_branch : object
        Flag controlling whether to keep original branch lengths.
    new_named_gene2gene_dic : dict
        Mapping from renamed identifiers to gene identifiers.
    gene2fam : dict, optional
        Mapping from gene identifiers to family labels.
    df : object, optional
        DataFrame with heatmap values to render.
    visual : bool, optional
        Whether to display duplication events.
    threads : int, optional
        Number of worker processes (started with "spawn"); every tree is
        drawn into its own file, so the files do not depend on this value.

    Returns
    -------
    None

    Assumptions
    -----------
    Input trees are valid and consistent with identifier mappings.
    """
    cwd = os.getcwd()
    explicit_output_dir = os.environ.get("PHYLTR_OUTPUT_DIR_EXPLICIT", "0") == "1"
    default_dir = "tree_visualizer"
    dir_path = cwd if explicit_output_dir else (
        cwd
        if os.path.basename(os.path.normpath(cwd)) == default_dir
        else os.path.join(cwd, default_dir)
    )
    if dir_path != cwd and os.path.exists(dir_path) and os.listdir(dir_path):
        raise FileExistsError(dir_path)
    os.makedirs(dir_path, exist_ok=True)
    color_dicts = generate_color_dict(gene_categories)
    sps_color_dict = get_color_dict(voucher2taxa_dic)
    gene_color_dict = None
    if gene2fam is not None:
        gene_color_dict = get_color_dict(gene2fam)
    context = {
        "sptree": sptree,
        "gene2new_named_gene_dic": gene2new_named_gene_dic,
        "voucher2taxa_dic": voucher2taxa_dic,
        "new_named_gene2gene_dic": new_named_gene2gene_dic,
        "color_dicts": color_dicts,
        "sps_color_dict": sps_color_dict,
        "gene_color_dict": gene_color_dict,
        "tree_style": tree_style,
        "keep_branch": keep_branch,
        "category_headers": category_headers,
        "df": df,
        "visual": visual,
        "gd_options": dict(
            gd_support=gd_support,
            subclade_support=subclade_support,
            dup_species_num=dup_species_num,
            dup_species_proportion=dup_species_proportion,
            deepvar=deepvar,
        ),
        "dir_path": dir_path,
        "logging": _logging_setup(),
    }
    # Every tree is drawn into its own PDF. Worker processes are started with
    # "spawn", not "fork": the drawing library (Qt) cannot be used in a forked
    # copy of a process that has drawn already (the species-tree family map).
    pbar = tqdm(total=len(tre_dic), desc="Processing trees", unit="tree")
    results = map_ordered(
        _view_tree_task,
        list(tre_dic.items()),
        threads=threads,
        initializer=_init_view_worker,
        initargs=(context,),
        mp_context=multiprocessing.get_context("spawn"),
    )
    for tre_ID in results:
        pbar.set_description(f"Processed {tre_ID}")
        pbar.update(1)
    pbar.close()


def _logging_setup():
    """Level and format of the root logger, for worker processes started with "spawn"."""
    root = logging.getLogger()
    formatter = root.handlers[0].formatter if root.handlers else None
    return (root.level, getattr(formatter, "_fmt", None), getattr(formatter, "datefmt", None))


def _init_view_worker(context):
    """Store the shared values; a spawned worker also gets the logging set-up of the main process."""
    level, fmt, datefmt = context["logging"]
    root = logging.getLogger()
    if fmt and not root.handlers:
        logging.basicConfig(level=level, format=fmt, datefmt=datefmt)
    set_worker_context(__name__, context)


def view_one_tree(tre_ID, tre_path, context):
    """Draw one gene tree into ``<dir_path>/<tre_ID>.png`` and ``.svg``."""
    Phylo_t0 = read_phylo_tree(tre_path)
    Phylo_t0 = rename_input_tre(Phylo_t0, context["gene2new_named_gene_dic"])
    Phylo_t1, ts = get_treestyle(
        Phylo_t0,
        context["tree_style"],
        tre_ID,
        context["visual"],
        species_tree=context["sptree"],
        **context["gd_options"],
    )
    Phylo_t1.ladderize()
    Phylo_t1.resolve_polytomy(recursive=True)
    Phylo_t1.sort_descendants("support")
    keep_branch = context["keep_branch"]
    if str(keep_branch) != "1":
        Phylo_t1.convert_to_ultrametric(tree_length=1)
        ts.draw_guiding_lines = True

    tips_mark(
        Phylo_t1,
        context["voucher2taxa_dic"],
        context["color_dicts"],
        context["sps_color_dict"],
        tre_ID,
        ts,
        context["new_named_gene2gene_dic"],
        context["dir_path"],
        context["gene_color_dict"],
        context["df"],
        keep_branch=keep_branch,
        category_headers=context["category_headers"],
    )


def _view_tree_task(item):
    """One tree in a worker process. An error stops the command, as in one process."""
    tre_ID, tre_path = item
    view_one_tree(tre_ID, tre_path, worker_context(__name__))
    return tre_ID

def mark_gene_to_sptree_main(
    tre_dic,
    gene_categories,
    sptree,
    gene2fam,
    gene2sps,
    gene2new_named_gene_dic,
    new_named_gene2gene_dic,
    voucher2taxa_dic,
    gd_support: int = 50,
    subclade_support: int = 0,
    dup_species_num: int = 2,
    dup_species_proportion: float = 0,
    deepvar: int = 1,
):
    """
    Render a species tree with mapped gene family annotations.

    Each family is marked at the species-tree nodes of the gene duplications
    (GD_Detector rule, thresholds as for ``--visual_gd``) at which the family
    has genes in both GD child clades.

    Parameters
    ----------
    tre_dic : dict
        Mapping from tree IDs to file paths.
    gene_categories : list
        List of gene category dictionaries.
    sptree : object
        Species tree to annotate.
    gene2fam : dict
        Mapping from gene identifiers to family labels.
    gene2sps : dict
        Mapping from gene identifiers to species names.
    gene2new_named_gene_dic : dict
        Mapping from gene identifiers to renamed identifiers.
    new_named_gene2gene_dic : dict
        Mapping from renamed identifiers to gene identifiers.
    voucher2taxa_dic : dict
        Mapping from voucher identifiers to taxa labels.

    Returns
    -------
    None

    Assumptions
    -----------
    Species tree and gene trees share compatible species labels.
    """
    sorted_dict = get_new_sorted_dict(gene2fam)
    num_tre_node(sptree)
    sp_node_dic = {}
    for k, v in tre_dic.items():
        t = read_phylo_tree(v)
        num_tre_node(t)
        t1 = rename_input_tre(t, gene2new_named_gene_dic)
        mapping_sptree(
            t1, sptree, sp_node_dic, gene2fam, new_named_gene2gene_dic,
            gd_support=gd_support,
            subclade_support=subclade_support,
            dup_species_num=dup_species_num,
            dup_species_proportion=dup_species_proportion,
            deepvar=deepvar,
        )

    sp2 = rename_input_tre(sptree, voucher2taxa_dic)

    mark_gene_to_sptree(
        sp2,
        sp_node_dic,
        gene_categories,
        sorted_dict,
        gene2sps,
    )

    rename_sptree(sp2)
    sp2.sort_descendants("support")
    ts = get_sptree_style(sorted_dict)
    sp2.convert_to_ultrametric()
    from phylotracer.figure_io import render_ete_tree

    render_ete_tree(sp2, "genefamily_map2_sptree", tree_style=ts)


# ======================================================
# Section 9: CLI Entry Point
# ======================================================

if __name__ == "__main__":
    # One interface: running this module directly is the same as `PhyloTracer Tree_Visualizer ...`
    # (input checks, skipped_trees.tsv, run_info.json and exit codes included).
    import sys

    from phylotracer.Phylo_Tracer import main

    sys.argv = [sys.argv[0], "Tree_Visualizer"] + sys.argv[1:]
    main()
