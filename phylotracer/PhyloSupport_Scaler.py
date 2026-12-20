"""
Support-value scaling utilities for the PhyloTracer pipeline.

This module rescales node support values to a consistent numeric range and
writes standardized Newick outputs for downstream analyses.
"""

import logging
import os

logger = logging.getLogger(__name__)

from tqdm import tqdm

from phylotracer import (
    infer_support_scale,
    read_tree,
    serialize_tree_by_input_branch_length_style,
    source_has_no_supports,
)
from phylotracer.BranchLength_NumericConverter import write_tree_to_newick
from phylotracer.input_checks import extend_skipped_trees
from phylotracer.parallel import map_ordered, run_one_tree, set_worker_context, worker_context

# =========================
# Low-Level Tree Utilities
# =========================


def scale_support(phylo_tree: object, scale: str = "100") -> object:
    """Scale support values across all nodes in a phylogenetic tree.

    Args:
        phylo_tree (object): Phylogenetic tree object with ``traverse`` and
            ``support`` attributes.
        scale (str or int): Target scale; ``100`` scales values to [1, 100],
            otherwise values are scaled down to [0, 1] when appropriate.

    Returns:
        object: The same tree object with rescaled support values.

    Raises:
        AttributeError: If the tree does not provide a ``traverse`` method.
        RuntimeError: If support values cannot be evaluated.

    Assumptions:
        Support values are either in [0, 1] or [0, 100], and rescaling preserves
        their relative magnitudes.
    """
    if not hasattr(phylo_tree, "traverse"):
        raise AttributeError("phylo_tree must have a 'traverse' method.")
    try:
        # same rule as every other command: non-root internal nodes only (leaves
        # carry ete3's default 1.0, and a root label is not a branch support)
        source_scale = infer_support_scale(phylo_tree)
    except Exception as exc:
        raise RuntimeError(f"Failed to get support values: {exc}") from exc

    if isinstance(scale, str) and scale.replace(".", "", 1).isdigit():  # accept decimal strings like "0.5"
        scale = int(scale)

    if source_scale == 1.0:
        if scale == 100:
            for node in phylo_tree.traverse():
                if hasattr(node, "support"):
                    node.support *= 100
        else:
            logger.info(
                "No need to scale down support, as all tree node supports are already < 1."
            )
    else:
        if scale != 100:
            for node in phylo_tree.traverse():
                if hasattr(node, "support"):
                    node.support /= 100
        else:
            logger.info(
                "No need to scale support, as tree node supports are already in the range [1, 100]."
            )
    return phylo_tree


# =========================
# Batch Processing & Orchestration
# =========================


def support_scaler_main(tree_dict: dict, scale: str = "100", threads: int = 1) -> None:
    """Batch-scale support values and write Newick outputs.

    Args:
        tree_dict (dict): Mapping from tree identifiers to tree file paths.
        scale (str or int): Target scale for support values.
        threads (int): Number of worker processes; the output files are
            byte-identical for any value.

    Raises:
        ValueError: If ``tree_dict`` is not a dictionary.
        OSError: If output directory creation or cleanup fails.

    Assumptions:
        Tree paths are valid and refer to Newick-readable trees.
    """
    if not isinstance(tree_dict, dict):
        raise ValueError("tree_dict must be a dictionary.")

    cwd = os.getcwd()
    explicit_output_dir = os.environ.get("PHYLTR_OUTPUT_DIR_EXPLICIT", "0") == "1"
    default_dir = "support_scaler_tree"
    dir_path = cwd if explicit_output_dir else (
        cwd
        if os.path.basename(os.path.normpath(cwd)) == default_dir
        else os.path.join(cwd, f"{default_dir}/")
    )
    try:
        if dir_path != cwd and os.path.exists(dir_path) and os.listdir(dir_path):
            raise FileExistsError(dir_path)
        os.makedirs(dir_path, exist_ok=True)
    except Exception as exc:
        raise OSError(f"Failed to prepare output directory: {exc}") from exc

    # Each tree is read, scaled and written on its own; skipped trees are
    # listed in input order, so the output does not depend on ``threads``.
    pbar = tqdm(total=len(tree_dict), desc="Processing trees", unit="tree")
    results = map_ordered(
        _scale_tree_task,
        list(tree_dict.items()),
        threads=threads,
        initializer=set_worker_context,
        initargs=(__name__, {"scale": scale, "dir_path": dir_path}),
    )
    for tree_id, rows in results:
        extend_skipped_trees(rows)
        pbar.set_description(f"Processed {tree_id}")
        pbar.update(1)
    pbar.close()


def scale_one_tree(tree_id: str, tree_path: str, scale, dir_path: str) -> None:
    """Scale the supports of one tree and write ``<dir_path>/<tree_id>.nwk``."""
    tree = read_tree(tree_path)
    if source_has_no_supports(tree_path):
        # nothing to scale; ete3's default 1.0 would become 100
        logger.warning("%s: the tree has no support values; it is written without supports.", tree_id)
        scaled_tree = tree
    else:
        scaled_tree = scale_support(tree, scale)
    tree_str = serialize_tree_by_input_branch_length_style(
        scaled_tree,
        source_tree_path=tree_path,
        fmt=0,
        omit_supports_if_source_has_none=True,
    )
    write_tree_to_newick(tree_str, tree_id, dir_path)


def _scale_tree_task(item):
    """One tree in a worker process: ``(tree_id, skipped-tree rows)``."""
    tree_id, tree_path = item
    context = worker_context(__name__)
    _, rows = run_one_tree(
        lambda: scale_one_tree(tree_id, tree_path, context["scale"], context["dir_path"]),
        tree_id, tree_path, "PhyloSupport_Scaler",
    )
    return tree_id, rows

if __name__ == "__main__":
    # One interface: running this module directly is the same as `PhyloTracer PhyloSupport_Scaler ...`
    # (input checks, skipped_trees.tsv, run_info.json and exit codes included).
    import sys

    from phylotracer.Phylo_Tracer import main

    sys.argv = [sys.argv[0], "PhyloSupport_Scaler"] + sys.argv[1:]
    main()
