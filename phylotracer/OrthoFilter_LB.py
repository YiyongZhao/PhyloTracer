"""
Long-branch pruning and visualization for gene trees in the PhyloTracer pipeline.

This module identifies outlier terminal branches in gene trees, optionally
produces before/after visualizations, and writes pruned trees for downstream
orthology-aware analyses.
"""

import os
import shutil
from typing import Dict, Optional, TextIO

try:
    from ete3 import NodeStyle, TextFace, TreeStyle
except ImportError:
    NodeStyle = None
    TextFace = None
    TreeStyle = None
try:
    from pypdf import PdfReader, PdfWriter
except ImportError:
    PdfReader = None
    PdfWriter = None
from tqdm import tqdm

from phylotracer.input_checks import (
    extend_skipped_trees,
    record_skipped_tree,
    skip_if_unrooted,
)
from phylotracer.parallel import map_ordered, run_one_tree, set_worker_context, worker_context
from phylotracer import (
    read_tree,
    get_species_set,
    num_tre_node,
    rename_input_tre,
    serialize_tree_by_input_branch_length_style,
    source_has_no_branch_lengths,
    stable_color_for_label,
)
from phylotracer.BranchLength_NumericConverter import (
    write_tree_to_newick,
)

# ======================================================
# Section 1: Tree Property Utilities
# ======================================================


def has_multiple_copies(tree: object) -> bool:
    """
    Determine whether a gene tree contains multiple gene copies.

    Parameters
    ----------
    tree : object
        ETE tree object representing a gene tree.

    Returns
    -------
    bool
        True if the number of leaves differs from the number of unique species.

    Assumptions
    -----------
    Leaf names encode species identifiers that can be parsed by
    ``get_species_set`` from the project utilities.
    """
    return len(tree.get_leaf_names()) != len(get_species_set(tree))


def get_average_tip_root_distance(tree: object) -> float:
    """
    Compute the mean root-to-tip distance across all leaves.

    Parameters
    ----------
    tree : object
        ETE tree object representing a gene tree.

    Returns
    -------
    float
        Mean root-to-tip path length across all leaves.

    Assumptions
    -----------
    The tree contains at least one leaf and branch lengths are defined.
    """
    n = len(tree)
    if n == 0:
        return 0.0
    return sum(tree.get_distance(leaf) for leaf in tree) / n


def get_average_node_length(subtree: object) -> float:
    """
    Compute the mean distance from a subtree root to its descendant leaves.

    Parameters
    ----------
    subtree : object
        ETE tree object representing a subtree.

    Returns
    -------
    float
        Mean distance from the subtree root to each descendant leaf.

    Assumptions
    -----------
    Branch lengths are defined for all relevant edges.
    """
    total_distance = sum(
        subtree.get_distance(leaf) for leaf in subtree
    )
    n = len(subtree)
    if n == 0:
        return subtree.dist
    return total_distance / n + subtree.dist


# ======================================================
# Section 2: Visualization Utilities
# ======================================================

def create_color_mapping(voucher2taxa: Dict[str, str]) -> Dict[str, str]:
    """
    Assign distinct colors to taxa labels for tree visualization.

    Parameters
    ----------
    voucher2taxa : Dict[str, str]
        Mapping from voucher identifiers to taxa names.

    Returns
    -------
    Dict[str, str]
        Mapping from voucher identifiers to color-annotated taxa labels.

    Assumptions
    -----------
    Taxa names are finite and can be uniquely mapped to colors.
    """
    return {k: f"{v}*{stable_color_for_label(v)}" for k, v in voucher2taxa.items()}


def style_tree(
    tree: object,
    color_map: Dict[str, str],
    renamed2gene: Dict[str, str],
) -> object:
    """
    Apply node styles and colored gene labels to a tree.

    Parameters
    ----------
    tree : object
        ETE tree object to be styled.
    color_map : Dict[str, str]
        Mapping from species identifiers to color-annotated taxa labels.
    renamed2gene : Dict[str, str]
        Mapping from renamed gene identifiers to original gene names.

    Returns
    -------
    object
        Styled ETE tree object.

    Assumptions
    -----------
    Leaf names encode species identifiers separated by underscores.
    """
    for node in tree.traverse():
        style = NodeStyle()
        style["size"] = 0
        style["shape"] = "circle"
        style["fgcolor"] = "black"
        node.set_style(style)

        if node.is_leaf():
            species = node.name.split("_")[0]
            gene_name = renamed2gene.get(node.name, node.name)

            if species in color_map:
                color = color_map[species].split("*")[-1]
                node.add_face(
                    TextFace(gene_name, fgcolor=color, fstyle="italic"),
                    column=0,
                )
    return tree


def generate_tree_pdf(tree_id: str, tree: object, suffix: str) -> None:
    """
    Render a tree into a single-page PDF file.

    Parameters
    ----------
    tree_id : str
        Identifier of the gene tree.
    tree : object
        ETE tree object to be rendered.
    suffix : str
        Suffix appended to the output filename for disambiguation.

    Returns
    -------
    None

    Assumptions
    -----------
    The ETE rendering backend is available in the runtime environment.
    """
    ts = TreeStyle()
    ts.show_leaf_name = False
    ts.title.add_face(TextFace(f"{tree_id}_{suffix}", fsize=10), column=0)
    tree.render(file_name=f"{tree_id}_{suffix}.pdf", tree_style=ts)


def merge_pdfs(left_pdf: str, right_pdf: str, output_pdf: str) -> None:
    """
    Merge two single-page PDFs into a single horizontal layout.

    Parameters
    ----------
    left_pdf : str
        Path to the left PDF file.
    right_pdf : str
        Path to the right PDF file.
    output_pdf : str
        Path to the merged output PDF.

    Returns
    -------
    None

    Assumptions
    -----------
    Each input PDF contains at least one page.
    """
    writer = PdfWriter()

    with open(left_pdf, "rb") as f1, open(right_pdf, "rb") as f2:
        pdf1, pdf2 = PdfReader(f1), PdfReader(f2)
        page1, page2 = pdf1.pages[0], pdf2.pages[0]

        width = float(page1.mediabox.width) + float(page2.mediabox.width)
        height = max(float(page1.mediabox.height), float(page2.mediabox.height))

        new_page = writer.add_blank_page(width, height)
        new_page.merge_translated_page(page1, 0, 0)
        new_page.merge_translated_page(page2, float(page1.mediabox.width), 0)

        with open(output_pdf, "wb") as out:
            writer.write(out)


# ======================================================
# Section 3: Long Branch Pruning Logic (Core)
# ======================================================

#: Floor of the SRBR denominator, as a fraction of the tree's mean root-to-tip
#: distance. A sister at (almost) the root, e.g. a sequence identical to the
#: ancestor, made SRBR of an ordinary tip arbitrarily large (25,000 in a toy);
#: a sister at exactly zero skipped the tip altogether. 0.1 changed none of 57
#: removals in 303 real trees (folder 77); the mean itself as the floor would
#: switch SRBR off for every sister shallower than average (10 of 57). (Duet R3-02)
SRBR_SISTER_FLOOR = 0.1

#: SRBR counts only for a tip whose RRBR is at least this value (root-to-tip
#: distance >= 1.25 x the tree mean). A sister close to the root made SRBR of a
#: tip of average or below-average length >= 2.5, so the tip was removed for its
#: sister's shortness (Duet R4-03). Pre-registered choice among 0 / 0.25 / 0.5 / 1
#: (folder 85): 0 still removed an average tip (RRBR 0.12); 0.25 changed nothing
#: on the folder-33 held-out sets (recall and clean removals identical) and none of
#: 57 removals in 303 real trees; 1 lost most 2x grafts (clock recall 0.20 -> 0.002).
SRBR_MIN_RRBR = 0.25


def _sister_root_to_tip(tree: object, sisters: list) -> float:
    """Mean root-to-tip distance of the leaves of all sisters of a leaf.

    The sisters are all other children of the leaf's parent: at a polytomy every
    other child, not one picked by an arbitrary resolution (Duet R3-04).
    """
    if len(sisters) == 1:
        sister = sisters[0]
        if sister.is_leaf():
            return tree.get_distance(sister)
        # subtract sister.dist to avoid double-counting
        return get_average_node_length(sister) + tree.get_distance(sister) - sister.dist
    leaves = [leaf for sister in sisters for leaf in sister]
    return sum(tree.get_distance(leaf) for leaf in leaves) / len(leaves)


def remove_long_branches(
    tree: object,
    rrbr_cutoff: float,
    srbr_cutoff: float,
    lb_mode: str,
    delete_handle: Optional[TextIO],
    tree_id: str,
    renamed2gene: Dict[str, str],
) -> object:
    """
    Prune leaves whose branch lengths exceed absolute and relative thresholds.

    Parameters
    ----------
    tree : object
        ETE tree object representing a gene tree.
    rrbr_cutoff : float
        Threshold on Root Relative Branch Ratio (RRBR), based on root-to-tip distance.
    srbr_cutoff : float
        Threshold on Sister Relative Branch Ratio (SRBR), based on terminal branch comparison;
        SRBR counts only for tips with RRBR >= ``SRBR_MIN_RRBR``.
    delete_handle : object
        File handle for recording removed genes only.
    tree_id : str
        Identifier of the gene tree.
    renamed2gene : Dict[str, str]
        Mapping from renamed gene identifiers to original gene names.

    Returns
    -------
    object
        Pruned ETE tree object.

    Assumptions
    -----------
    Tree is rooted and branch lengths are comparable across leaves.
    """
    pruned_tree = tree.copy()
    max_rounds = len(pruned_tree.get_leaf_names())
    use_and = str(lb_mode).lower() == "and"

    for _ in range(max_rounds):
        to_remove = set()
        avg_tip_root_distance = get_average_tip_root_distance(pruned_tree)

        pending_rows = []
        for leaf in pruned_tree:
            leaf_name = leaf.name
            tip_root_distance = pruned_tree.get_distance(leaf)
            gene_name = renamed2gene.get(leaf_name, leaf_name)
            sisters = leaf.get_sisters()
            if not sisters:
                continue

            if tip_root_distance == 0 or avg_tip_root_distance == 0:
                continue

            rrbr_value = (
                tip_root_distance - avg_tip_root_distance
            ) / avg_tip_root_distance

            sister_avg = _sister_root_to_tip(pruned_tree, sisters)

            # SRBR is also defined on root-to-tip distances.
            srbr_denominator = max(sister_avg, SRBR_SISTER_FLOOR * avg_tip_root_distance)
            srbr_value = (tip_root_distance - srbr_denominator) / srbr_denominator
            is_rrbr = rrbr_value >= rrbr_cutoff
            is_srbr = srbr_value >= srbr_cutoff and rrbr_value >= SRBR_MIN_RRBR
            should_remove = (is_rrbr and is_srbr) if use_and else (is_rrbr or is_srbr)

            if should_remove:
                to_remove.add(leaf_name)
                pending_rows.append(f"{tree_id}\t{gene_name}\t{rrbr_value}\t{srbr_value}\n")

        if not to_remove:
            break

        keep_leaves = set(pruned_tree.get_leaf_names()) - to_remove
        if len(keep_leaves) < 2:
            break  # not pruned, so nothing is logged as deleted
        pruned_tree.prune(keep_leaves, preserve_branch_length=True)
        if delete_handle is not None:
            delete_handle.writelines(pending_rows)
    return pruned_tree


# ======================================================
# Section 4: Main Pipeline (Orchestration)
# ======================================================

def prune_main_LB(
    tree_dict: Dict[str, str],
    voucher2taxa: Dict[str, str],
    gene2renamed: Dict[str, str],
    renamed2gene: Dict[str, str],
    rrbr_cutoff: float = 5,
    srbr_cutoff: float = 2.5,
    lb_mode: str = "or",
    visual: bool = False,
    threads: int = 1,
) -> None:
    """
    Run the long-branch pruning workflow across a set of gene trees.

    Parameters
    ----------
    tree_dict : Dict[str, str]
        Mapping from tree identifiers to Newick file paths.
    voucher2taxa : Dict[str, str]
        Mapping from voucher identifiers to taxa names.
    gene2renamed : Dict[str, str]
        Mapping from original gene identifiers to renamed identifiers.
    renamed2gene : Dict[str, str]
        Mapping from renamed gene identifiers to original gene names.
    rrbr_cutoff : float, optional
        Threshold for Root Relative Branch Ratio (RRBR).
    srbr_cutoff : float, optional
        Threshold for Sister Relative Branch Ratio (SRBR).
    lb_mode : str, optional
        Decision mode for combining RRBR and SRBR (or|and).
    visual : bool, optional
        Whether to generate before/after tree visualization PDFs.
    threads : int, optional
        Number of worker processes; the output files are byte-identical for
        any value.

    Returns
    -------
    None

    Assumptions
    -----------
    Input trees are valid Newick files and names can be mapped by the provided
    gene identifier dictionaries.
    """
    color_map = create_color_mapping(voucher2taxa)

    base_dir = os.getcwd()
    explicit_output_dir = os.environ.get("PHYLTR_OUTPUT_DIR_EXPLICIT", "0") == "1"
    module_root = (
        base_dir
        if explicit_output_dir or os.path.basename(os.path.normpath(base_dir)) == "orthofilter_lb"
        else os.path.join(base_dir, "orthofilter_lb")
    )
    pruned_dir = os.path.join(module_root, "pruned_tree")
    delete_gene_dir = os.path.join(module_root, "delete_gene")
    if visual:
        # Keep visualization directory name consistent with OrthoFilter_Mono.
        pdf_dir = os.path.join(module_root, "visual")
        # Backward-compat cleanup for legacy directory name.
        shutil.rmtree(os.path.join(module_root, "pruned_tree_pdf"), ignore_errors=True)
    else:
        pdf_dir = None

    for d in (pruned_dir, delete_gene_dir, pdf_dir):
        if d is not None:
            shutil.rmtree(d, ignore_errors=True)
            os.makedirs(d, exist_ok=True)

    # Each tree is filtered and written on its own; skipped trees are listed in
    # input order, so the output does not depend on ``threads``.
    context = {
        "color_map": color_map,
        "gene2renamed": gene2renamed,
        "renamed2gene": renamed2gene,
        "rrbr_cutoff": rrbr_cutoff,
        "srbr_cutoff": srbr_cutoff,
        "lb_mode": lb_mode,
        "visual": visual,
        "pruned_dir": pruned_dir,
        "delete_gene_dir": delete_gene_dir,
        "pdf_dir": pdf_dir,
    }
    pbar = tqdm(total=len(tree_dict), desc="Processing trees", unit="tree")
    results = map_ordered(
        _lb_tree_task,
        list(tree_dict.items()),
        threads=threads,
        initializer=set_worker_context,
        initargs=(__name__, context),
    )
    for tree_id, rows in results:
        extend_skipped_trees(rows)
        pbar.set_description(f"Processed {tree_id}")
        pbar.update(1)
    pbar.close()


def prune_one_tree_LB(tree_id: str, tree_path: str, context: dict) -> None:
    """Filter one tree; writes its pruned tree, delete-gene table and (``visual``) PDF."""
    if source_has_no_branch_lengths(tree_path):
        # ete3 would read every branch as length 1, so RRBR/SRBR would
        # measure node depth, not branch length
        record_skipped_tree(
            tree_id, tree_path, "OrthoFilter_LB",
            "the tree has no branch lengths; RRBR and SRBR need them",
            category="no_branch_lengths",
        )
        return
    visual = context["visual"]
    renamed2gene = context["renamed2gene"]
    tree = read_tree(tree_path)
    if skip_if_unrooted(tree, tree_id, tree_path, "OrthoFilter_LB"):
        return
    # Polytomies are kept: SRBR compares a leaf with all its sisters (Duet R3-04).
    tree.ladderize()
    tree.sort_descendants("support")

    tree = rename_input_tre(tree, context["gene2renamed"])
    num_tre_node(tree)

    delete_path = os.path.join(context["delete_gene_dir"], f"{tree_id}.delete_gene.tsv")
    with open(delete_path, "w") as delete_gene:
        delete_gene.write(
            "tre_ID\tgene\troot_relative_branch_ratio\t"
            "sister_relative_branch_ratio\n"
        )

        if visual:
            styled = style_tree(tree, context["color_map"], renamed2gene)
            generate_tree_pdf(tree_id, styled, "before")

        pruned_tree = remove_long_branches(
            tree,
            context["rrbr_cutoff"],
            context["srbr_cutoff"],
            context["lb_mode"],
            delete_gene,
            tree_id,
            renamed2gene,
        )

    if visual:
        generate_tree_pdf(tree_id, pruned_tree, "after")
        merge_pdfs(
            f"{tree_id}_before.pdf",
            f"{tree_id}_after.pdf",
            os.path.join(context["pdf_dir"], f"{tree_id}.pdf"),
        )
        os.remove(f"{tree_id}_before.pdf")
        os.remove(f"{tree_id}_after.pdf")

    restored_tree = rename_input_tre(pruned_tree, renamed2gene)
    tree_str = serialize_tree_by_input_branch_length_style(
        restored_tree,
        source_tree_path=tree_path,
        fmt=0,
    )
    write_tree_to_newick(tree_str, tree_id, context["pruned_dir"])


def _lb_tree_task(item):
    """One tree in a worker process: ``(tree_id, skipped-tree rows)``."""
    tree_id, tree_path = item
    context = worker_context(__name__)
    _, rows = run_one_tree(
        lambda: prune_one_tree_LB(tree_id, tree_path, context),
        tree_id, tree_path, "OrthoFilter_LB",
        cleanup=(
            os.path.join(context["delete_gene_dir"], f"{tree_id}.delete_gene.tsv"),
            os.path.join(context["pruned_dir"], f"{tree_id}.nwk"),
            f"{tree_id}_before.pdf",
            f"{tree_id}_after.pdf",
        ),
    )
    return tree_id, rows

# ======================================================
# Section 5: CLI Entry Point
# ======================================================

if __name__ == "__main__":
    # One interface: running this module directly is the same as `PhyloTracer OrthoFilter_LB ...`
    # (input checks, skipped_trees.tsv, run_info.json and exit codes included).
    import sys

    from phylotracer.Phylo_Tracer import main

    sys.argv = [sys.argv[0], "OrthoFilter_LB"] + sys.argv[1:]
    main()
