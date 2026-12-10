"""Shared input validation for the PhyloTracer command line.

Every check raises :class:`InputError` with a message that names the file (and,
where it applies, the line) so that a wrong input stops the run before any
analysis starts. ``Phylo_Tracer.main`` turns an ``InputError`` into a logged
error and exit code 2.
"""
from __future__ import annotations

import os

from phylotracer import read_phylo_tree

# Commands whose analysis reconciles gene trees with the species tree (LCA
# mapping, duplication detection, A/B child lineages). They need a rooted,
# strictly bifurcating species tree. MulRF_Distance mode 2 only compares species
# clusters and accepts polytomies; the visualizers only draw the tree.
COMMANDS_REQUIRING_BIFURCATING_SPECIES_TREE = (
    "Phylo_Rooter",
    "OrthoFilter_Mono",
    "GD_Detector",
    "GD_Loss_Tracker",
    "Hybrid_Tracer",
    "HaploFinder",
    "Tree_Visualizer",
)

EXIT_INPUT_ERROR = 2


class InputError(Exception):
    """A problem with user input; the message names the file and the cause."""


def _short_leaf_list(node, limit: int = 6) -> str:
    names = sorted(node.get_leaf_names())
    shown = ", ".join(names[:limit])
    return shown if len(names) <= limit else f"{shown}, ... ({len(names)} species)"


def check_readable_file(path: str, option: str) -> None:
    """Raise ``InputError`` unless ``path`` is an existing, non-empty file."""
    if not os.path.exists(path):
        raise InputError(f"{option}: file not found: {path}")
    if not os.path.isfile(path):
        raise InputError(f"{option}: not a regular file: {path}")
    if os.path.getsize(path) == 0:
        raise InputError(f"{option}: file is empty: {path}")


def load_species_tree(path: str, option: str = "--input_sps_tree"):
    """Read a species tree, turning any parser failure into ``InputError``."""
    check_readable_file(path, option)
    try:
        return read_phylo_tree(path)
    except Exception as exc:  # ete3 raises several exception types
        first_line = str(exc).strip().splitlines()[0] if str(exc).strip() else type(exc).__name__
        raise InputError(f"{option}: cannot parse {path} as a Newick tree ({first_line})") from exc


def check_species_tree(tree, path: str, command: str, require_bifurcating: bool = True) -> None:
    """Validate a species tree.

    Always required: at least two leaves and unique leaf names. With
    ``require_bifurcating`` every internal node, the root included, must have
    exactly two children; a trifurcating (unrooted) root is rejected as well.
    """
    option = "--input_sps_tree"
    leaf_names = tree.get_leaf_names()
    if len(leaf_names) < 2:
        raise InputError(f"{option}: {path} has {len(leaf_names)} species; at least 2 are required")
    seen, repeated = set(), []
    for name in leaf_names:
        if name in seen and name not in repeated:
            repeated.append(name)
        seen.add(name)
    if repeated:
        raise InputError(
            f"{option}: {path} lists species more than once: {', '.join(sorted(repeated)[:10])}"
        )
    if not require_bifurcating:
        return
    for node in tree.traverse("preorder"):
        if node.is_leaf():
            continue
        n_children = len(node.children)
        if n_children == 2:
            continue
        where = "the root" if node.is_root() else "an internal node"
        if n_children > 2:
            children = "; ".join(f"[{_short_leaf_list(child, 3)}]" for child in node.children[:5])
            hint = (
                " A root with three children is an unrooted tree: root the species tree first."
                if node.is_root() and n_children == 3 else ""
            )
            raise InputError(
                f"{option}: {path}: {where} has {n_children} children ({children}"
                f"{'; ...' if n_children > 5 else ''}). {command} needs a rooted, strictly "
                f"bifurcating species tree; resolve the polytomy and run again.{hint}"
            )
        raise InputError(
            f"{option}: {path}: {where} above [{_short_leaf_list(node)}] has a single child. "
            f"{command} needs a rooted, strictly bifurcating species tree."
        )


def preflight(args) -> None:
    """Checks that run before any command starts; raises ``InputError``."""
    command = getattr(args, "command", None)
    species_tree_path = getattr(args, "input_sps_tree", None)
    needs_bifurcating = command in COMMANDS_REQUIRING_BIFURCATING_SPECIES_TREE
    if command == "Tree_Visualizer" and not getattr(args, "visual_gd", False):
        # without --visual_gd the species tree is only used to place families on it
        needs_bifurcating = False
    if species_tree_path and needs_bifurcating:
        tree = load_species_tree(species_tree_path)
        check_species_tree(tree, species_tree_path, command, require_bifurcating=True)
