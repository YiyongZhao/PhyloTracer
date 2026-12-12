"""
Branch-length formatting and export utilities for the PhyloTracer pipeline.

This module converts branch lengths to fixed decimal precision and writes
standardized Newick outputs for downstream analyses and visualization.
"""

import logging
import os
import shutil

logger = logging.getLogger(__name__)

from tqdm import tqdm

from phylotracer.input_checks import describe_exception, record_skipped_tree
from phylotracer import newick_format_for_source, read_tree, strip_lengths_if_source_has_none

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
        tree_str = phylo_tree.write(
            format=fmt,
            dist_formatter="%.{}f".format(decimal_places),
        )
    except Exception as exc:
        raise RuntimeError(f"Failed to convert tree to Newick string: {exc}")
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
        raise OSError(f"Failed to write tree to file: {exc}")


# =========================
# Batch Processing & Orchestration
# =========================


def branch_length_numeric_converter_main(
    tree_dict: dict,
    decimal_places: int = 10,
) -> None:
    """Batch-convert branch lengths to fixed precision and write Newick files.

    Args:
        tree_dict (dict): Mapping from tree identifiers to tree file paths.
        decimal_places (int): Number of decimal places for branch lengths.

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
        if dir_path != cwd and os.path.exists(dir_path):
            shutil.rmtree(dir_path)
        os.makedirs(dir_path, exist_ok=True)
    except Exception as exc:
        raise OSError(f"Failed to prepare output directory: {exc}")

    pbar = tqdm(total=len(tree_dict), desc="Processing trees", unit="tree")
    for tree_id, tree_path in tree_dict.items():
        try:
            pbar.set_description(f"Processing {tree_id}")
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
        except Exception as exc:
            record_skipped_tree(tree_id, tree_path, "BranchLength_NumericConverter", describe_exception(exc))
        pbar.update(1)
    pbar.close()


if __name__ == "__main__":
    # One interface: running this module directly is the same as `PhyloTracer BranchLength_NumericConverter ...`
    # (input checks, skipped_trees.tsv, run_info.json and exit codes included).
    import sys

    from phylotracer.Phylo_Tracer import main

    sys.argv = [sys.argv[0], "BranchLength_NumericConverter"] + sys.argv[1:]
    main()
