"""
Branch-length formatting and export utilities for the PhyloTracer pipeline.

This module converts branch lengths to fixed decimal precision and writes
standardized Newick outputs for downstream analyses and visualization.
"""

import logging
import os

logger = logging.getLogger(__name__)

from tqdm import tqdm

from phylotracer.input_checks import extend_skipped_trees
from phylotracer.parallel import map_ordered, run_one_tree, set_worker_context, worker_context
from phylotracer import newick_format_for_source, read_tree, strip_lengths_if_source_has_none, strip_unknown_supports

# =========================
# Low-Level Tree Utilities
# =========================


def trans_branch_length(phylo_tree: object, decimal_places: int = 10, fmt: int = 0) -> str:
    """Convert a phylogenetic tree to a Newick string with formatted branch lengths.

    Args:
        phylo_tree (object): Phylogenetic tree object that provides a ``write`` method.
        decimal_places (int): Number of decimal places for branch lengths.
        fmt (int): ete3 Newick format (0: with supports; 5: without supports).

    Returns:
        str: Newick string representation of the tree with formatted branch lengths.

    Raises:
        ValueError: If ``decimal_places`` is not a non-negative integer.
        AttributeError: If ``phylo_tree`` does not provide a ``write`` method.
        RuntimeError: If tree serialization fails.

    Assumptions:
        The tree object supports ``write(format=0, dist_formatter=...)`` as in ete3.
    """
    if not isinstance(decimal_places, int) or decimal_places < 0:
        raise ValueError("decimal_places must be a non-negative integer.")
    if not hasattr(phylo_tree, "write"):
        raise AttributeError("phylo_tree must have a 'write' method.")
    try:
        tree_str = strip_unknown_supports(phylo_tree.write(
            format=fmt,
            dist_formatter="%.{}f".format(decimal_places),
        ))
    except Exception as exc:
        raise RuntimeError(f"Failed to convert tree to Newick string: {exc}") from exc
    return tree_str


def count_lengths_written_as_zero(phylo_tree: object, decimal_places: int) -> tuple:
    """Count non-zero branch lengths that become zero with ``decimal_places`` decimals.

    The converter always writes fixed-point decimals, so a length such as
    ``1e-05`` is written as ``0.0000`` with 4 decimals. The root branch is not
    written in Newick format 0 and is not counted.

    Returns:
        tuple: (number of such branches, smallest absolute non-zero length among them or None).
    """
    formatter = "%.{}f".format(decimal_places)
    lengths = [abs(node.dist) for node in phylo_tree.traverse()
               if not node.is_root() and node.dist and float(formatter % node.dist) == 0]
    return len(lengths), (min(lengths) if lengths else None)


def write_tree_to_newick(tree_str: str, tree_id: str, dir_path: str) -> None:
    """Write a Newick tree string to disk.

    Args:
        tree_str (str): Newick tree string to write.
        tree_id (str): Tree identifier used as the output filename stem.
        dir_path (str): Output directory path.

    Raises:
        ValueError: If ``tree_str`` is not a string.
        OSError: If file creation or writing fails.

    Assumptions:
        The output directory is writable; a trailing newline is appended.
    """
    if not isinstance(tree_str, str):
        raise ValueError("tree_str must be a string.")
    os.makedirs(dir_path, exist_ok=True)
    try:
        with open(os.path.join(dir_path, tree_id + ".nwk"), "w") as f:
            f.write(tree_str + "\n")
    except Exception as exc:
        raise OSError(f"Failed to write tree to file: {exc}") from exc


# =========================
# Batch Processing & Orchestration
# =========================


def branch_length_numeric_converter_main(
    tree_dict: dict,
    decimal_places: int = 10,
    threads: int = 1,
) -> None:
    """Batch-convert branch lengths to fixed precision and write Newick files.

    Args:
        tree_dict (dict): Mapping from tree identifiers to tree file paths.
        decimal_places (int): Number of decimal places for branch lengths.
        threads (int): Number of worker processes; the output files are
            byte-identical for any value.

    Raises:
        ValueError: If ``tree_dict`` is not a dict or ``decimal_places`` is invalid.
        OSError: If output directory creation or cleanup fails.

    Assumptions:
        Tree paths are valid and refer to Newick-readable trees.
    """
    if not isinstance(tree_dict, dict):
        raise ValueError("tree_dict must be a dictionary.")
    if decimal_places is not None and (
        not isinstance(decimal_places, int) or decimal_places < 0
    ):
        raise ValueError("decimal_places must be a non-negative integer or None.")

    cwd = os.getcwd()
    explicit_output_dir = os.environ.get("PHYLTR_OUTPUT_DIR_EXPLICIT", "0") == "1"
    default_dir = "converter_tree"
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

    # Each tree is read, converted and written on its own; skipped trees are
    # listed in input order, so the output does not depend on ``threads``.
    pbar = tqdm(total=len(tree_dict), desc="Processing trees", unit="tree")
    results = map_ordered(
        _convert_tree_task,
        list(tree_dict.items()),
        threads=threads,
        initializer=set_worker_context,
        initargs=(__name__, {"decimal_places": decimal_places, "dir_path": dir_path}),
    )
    for tree_id, rows in results:
        extend_skipped_trees(rows)
        pbar.set_description(f"Processed {tree_id}")
        pbar.update(1)
    pbar.close()


def convert_one_tree(tree_id: str, tree_path: str, decimal_places, dir_path: str) -> None:
    """Write one tree with fixed-precision branch lengths to ``<dir_path>/<tree_id>.nwk``."""
    tree = read_tree(tree_path)
    # a tree without support values is written without them (ete3
    # would write its default support 1 on every internal node)
    fmt = newick_format_for_source(tree_path, 0)
    places = 10 if decimal_places is None else decimal_places
    n_zero, smallest = count_lengths_written_as_zero(tree, places)
    if n_zero:
        # the numbers are written as asked; the warning names what is lost
        logger.warning(
            "%s: %d non-zero branch length(s) are written as 0 with %d decimal places "
            "(smallest such length %.3g); use a larger --decimal_place to keep them.",
            tree_id, n_zero, places, smallest)
    tree_str = trans_branch_length(tree, places, fmt=fmt)
    write_tree_to_newick(strip_lengths_if_source_has_none(tree_str, tree_path), tree_id, dir_path)


def _convert_tree_task(item):
    """One tree in a worker process: ``(tree_id, skipped-tree rows)``."""
    tree_id, tree_path = item
    context = worker_context(__name__)
    _, rows = run_one_tree(
        lambda: convert_one_tree(tree_id, tree_path, context["decimal_places"], context["dir_path"]),
        tree_id, tree_path, "BranchLength_NumericConverter",
    )
    return tree_id, rows

if __name__ == "__main__":
    # One interface: running this module directly is the same as `PhyloTracer BranchLength_NumericConverter ...`
    # (input checks, skipped_trees.tsv, run_info.json and exit codes included).
    import sys

    from phylotracer.Phylo_Tracer import main

    sys.argv = [sys.argv[0], "BranchLength_NumericConverter"] + sys.argv[1:]
    main()
