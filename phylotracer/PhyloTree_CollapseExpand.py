"""
Phylogenetic tree collapse and optional polytomy expansion for the PhyloTracer pipeline.

This module provides utilities to simplify phylogenetic trees by collapsing
low-support internal nodes and to optionally resolve polytomies after collapsing.
"""

import logging
import os

logger = logging.getLogger(__name__)

from tqdm import tqdm

from phylotracer.input_checks import extend_skipped_trees
from phylotracer.parallel import map_ordered, run_one_tree, set_worker_context, worker_context
from phylotracer import (
    read_tree,
    serialize_tree_by_input_branch_length_style,
    infer_support_scale,
    support_passes,
    source_has_no_supports,
)
from phylotracer.BranchLength_NumericConverter import write_tree_to_newick

# =========================
# Low-Level Tree Utilities
# =========================


def collapse_nodes(phylo_tree: object, node_support_value: int) -> object:
    """Collapse low-support internal nodes in a phylogenetic tree.

    This function removes internal nodes whose support value is below a specified
    threshold while preserving branch lengths, which is commonly used to simplify
    poorly supported topologies before downstream analysis.

    Args:
        phylo_tree (object): Phylogenetic tree object that provides ``copy`` and
            ``traverse`` methods and includes ``support`` on internal nodes.
        node_support_value (int): Minimum support threshold required to retain
            an internal node. A value of 0 (or below) collapses nothing; with a
            positive value a node whose support is unknown (NaN) is collapsed.

    Returns:
        object: A modified copy of the input tree with low-support nodes collapsed.

    Raises:
        AttributeError: If the input object lacks required tree methods.

    Assumptions:
        Support values are stored as ``node.support`` and represent confidence
        in the corresponding internal node (e.g., bootstrap support).
    """
    if not hasattr(phylo_tree, "copy") or not hasattr(phylo_tree, "traverse"):
        raise AttributeError("phylo_tree must have 'copy' and 'traverse' methods.")
    phylo_tree_copy = phylo_tree.copy()
    # Supports are compared on the tree's own scale (0-1 or 0-100, decided once
    # per tree); a cutoff strictly between 0 and 1 is read as a fraction. The shared
    # rule (``support_passes``): a cutoff <= 0 checks nothing, so no node is collapsed,
    # also none with an unknown support (Duet R4-02, as watchdog 81 M1); a positive
    # cutoff never accepts an unknown (NaN) support, so such a node is collapsed.
    scale = infer_support_scale(phylo_tree_copy)
    # The two children of a bifurcating root carry one split (its support is written on
    # both); collapsing them would make the rooted tree multifurcating at the root, i.e.
    # unrooted, so they are kept (WD2-01). The children of a multifurcating root are
    # separate splits and are collapsed like any other node.
    keep = set(phylo_tree_copy.children) if len(phylo_tree_copy.children) == 2 else set()
    # collect nodes first to avoid mutate-during-traverse (ete3 skips nodes)
    nodes_to_delete = [node for node in phylo_tree_copy.traverse()
                       if not node.is_leaf() and not node.is_root() and node not in keep
                       and not support_passes(node, node_support_value, scale)]
    for node in nodes_to_delete:
        # Move the collapsed branch onto each child so every root-to-tip
        # distance is unchanged (ete3's preserve_branch_length adds it to the
        # parent's branch instead, lengthening sister lineages).
        for child in node.children:
            child.dist += node.dist
        node.delete(preserve_branch_length=False)
    return phylo_tree_copy


# =========================
# Batch Processing & Orchestration
# =========================


def collapse_expand_main(
    tree_dict: dict,
    support_value: int,
    revert: bool = False,
    output_dir: str = None,
    threads: int = 1,
) -> None:
    """Batch-collapse low-support nodes across multiple trees.

    This routine reads multiple trees, collapses internal nodes below a support
    threshold, and optionally resolves polytomies to produce a deterministic
    bifurcating topology for visualization and downstream analyses.

    Args:
        tree_dict (dict): Mapping from tree identifiers to Newick file paths.
        support_value (int): Minimum support threshold for retaining internal nodes.
        revert (bool): If True, resolves polytomies (arbitrary binary order,
            inserted branches with length 0 and support 0) and sorts descendants
            after collapsing nodes. This does not restore the input tree.
        threads (int): Number of worker processes; the output files are
            byte-identical for any value.

    Raises:
        ValueError: If ``tree_dict`` is not a dictionary.
        OSError: If output directory creation or cleanup fails.

    Assumptions:
        Tree paths point to valid Newick files and identifiers are unique.
    """
    if not isinstance(tree_dict, dict):
        raise ValueError("tree_dict must be a dictionary.")

    base = output_dir if output_dir else os.getcwd()
    explicit_output_dir = os.environ.get("PHYLTR_OUTPUT_DIR_EXPLICIT", "0") == "1"
    default_dir = "collapse_expand_tree"
    dir_path = base if explicit_output_dir else (
        base
        if os.path.basename(os.path.normpath(base)) == default_dir
        else os.path.join(base, f"{default_dir}/")
    )
    try:
        if dir_path != base and os.path.exists(dir_path) and os.listdir(dir_path):
            raise FileExistsError(dir_path)
        os.makedirs(dir_path, exist_ok=True)
    except Exception as exc:
        raise OSError(f"Failed to prepare output directory: {exc}") from exc

    # Each tree is read, collapsed and written on its own; skipped trees are
    # listed in input order, so the output does not depend on ``threads``.
    pbar = tqdm(total=len(tree_dict), desc="Processing trees", unit="tree")
    results = map_ordered(
        _collapse_tree_task,
        list(tree_dict.items()),
        threads=threads,
        initializer=set_worker_context,
        initargs=(__name__, {"support_value": support_value, "revert": revert, "dir_path": dir_path}),
    )
    for tree_id, rows in results:
        extend_skipped_trees(rows)
        pbar.set_description(f"Processed {tree_id}")
        pbar.update(1)
    pbar.close()


def collapse_one_tree(tree_id: str, tree_path: str, support_value, revert: bool, dir_path: str) -> None:
    """Collapse one tree and write ``<dir_path>/<tree_id>.nwk``."""
    tree = read_tree(tree_path)
    if source_has_no_supports(tree_path):
        logger.warning("%s: the tree has no support values; no node is collapsed and "
                       "the tree is written without supports.", tree_id)
    collapsed_tree = collapse_nodes(tree, support_value)
    if revert:
        collapsed_tree.resolve_polytomy(recursive=True)
        collapsed_tree.sort_descendants("support")
    tree_str = serialize_tree_by_input_branch_length_style(
        collapsed_tree,
        source_tree_path=tree_path,
        fmt=0,
        omit_supports_if_source_has_none=True,
    )
    write_tree_to_newick(tree_str, tree_id, dir_path)


def _collapse_tree_task(item):
    """One tree in a worker process: ``(tree_id, skipped-tree rows)``."""
    tree_id, tree_path = item
    context = worker_context(__name__)
    _, rows = run_one_tree(
        lambda: collapse_one_tree(tree_id, tree_path, context["support_value"], context["revert"],
                                  context["dir_path"]),
        tree_id, tree_path, "PhyloTree_CollapseExpand",
    )
    return tree_id, rows

if __name__ == "__main__":
    # One interface: running this module directly is the same as `PhyloTracer PhyloTree_CollapseExpand ...`
    # (input checks, skipped_trees.tsv, run_info.json and exit codes included).
    import sys

    from phylotracer.Phylo_Tracer import main

    sys.argv = [sys.argv[0], "PhyloTree_CollapseExpand"] + sys.argv[1:]
    main()
