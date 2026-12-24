"""
Shared utilities and common imports for the PhyloTracer phylogenomics pipeline.

This module centralizes mapping, tree-processing, and duplication-detection
helpers used across the project to improve reproducibility and traceability.
"""

import csv
import logging
logger = logging.getLogger(__name__)
import hashlib
import math
import os
import random
import shutil
import re
from typing import Dict, List, Optional, Set, Tuple

import numpy as np
import pandas as pd
from ete3 import PhyloTree, Tree
from ete3.coretype.tree import TreeError
try:
    from ete3 import NodeStyle, TextFace, TreeStyle
except ImportError:
    NodeStyle = None
    TextFace = None
    TreeStyle = None
from tqdm import tqdm

from phylotracer._version import __version__

__all__ = [
    "__version__",
    "read_and_return_dict",
    "generate_sps_voucher",
    "gene_id_transfer",
    "rename_input_tre",
    "read_tree",
    "strip_lengths_if_source_has_none",
    "strip_unknown_supports",
    "mark_missing_supports",
    "read_phylo_tree",
    "suppress_unary_nodes",
    "is_rooted",
    "root_tre_with_midpoint_outgroup",
    "num_sptree",
    "num_tre_node",
    "calculate_depth",
    "calculate_deepvar",
    "get_species_list",
    "get_species_set",
    "calculate_species_num",
    "species_sets_by_node",
    "SpeciesTreeLookup",
    "annotate_gene_tree",
    "compute_tip_to_root_branch_length_variance",
    "realign_branch_length",
    "get_max_deepth",
    "judge_support",
    "infer_support_scale",
    "source_has_no_supports",
    "newick_format_for_source",
    "get_node_support",
    "get_node_support_percent",
    "support_passes",
    "normalize_support_threshold",
    "sps_dup_num",
    "get_gene_pairs",
    "find_tre_dup",
    "map_species_set_to_node",
    "find_dup_node",
    "calculate_gd_num",
    "stable_color_for_label",
    "serialize_tree_by_input_branch_length_style",
    "parse_loss_path",
    "is_internal_node",
    "parse_node_number",
]

# Fixed qualitative palette for consistent colors across all plotting modules.
# Same label -> same color in every figure/file.
_FIXED_COLOR_PALETTE = [
    "#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd",
    "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf",
    "#393b79", "#637939", "#8c6d31", "#843c39", "#7b4173",
    "#3182bd", "#e6550d", "#31a354", "#756bb1", "#636363",
]


def stable_color_for_label(label: str) -> str:
    """Return a deterministic color for a category label.

    Args:
        label (str): Category label (species/family/clade/etc).

    Returns:
        str: Hex color code, stable across runs/files/modules.
    """
    if label is None:
        label = ""
    normalized = str(label).strip()
    if normalized == "":
        return "#9e9e9e"
    digest = hashlib.md5(normalized.encode("utf-8")).hexdigest()
    idx = int(digest[:8], 16) % len(_FIXED_COLOR_PALETTE)
    return _FIXED_COLOR_PALETTE[idx]


def _input_tree_uses_scientific_notation(tree_path: str) -> bool:
    """Detect whether branch lengths in an input Newick use scientific notation."""
    try:
        with open(tree_path, "r", encoding="utf-8") as handle:
            raw = handle.read()
    except OSError:
        return False
    # Only test branch-length tokens (numbers after ':').
    return re.search(
        r":[+-]?(?:\d+\.?\d*|\.\d+)[eE][+-]?\d+",
        raw,
    ) is not None


def _infer_input_branch_length_format(
    tree_path: str,
    default_precision: int = 10,
) -> Tuple[str, int]:
    """Infer branch-length notation style and precision from input Newick."""
    try:
        with open(tree_path, "r", encoding="utf-8") as handle:
            raw = handle.read()
    except OSError:
        return "decimal", default_precision

    # Capture branch-length number tokens appearing after ':'.
    num_tokens = re.findall(r":([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)", raw)
    if not num_tokens:
        return "decimal", default_precision

    sci_tokens = [tok for tok in num_tokens if re.search(r"[eE]", tok)]
    if sci_tokens:
        mantissa_precisions = []
        for tok in sci_tokens:
            mantissa = re.split(r"[eE]", tok, maxsplit=1)[0]
            if "." in mantissa:
                mantissa_precisions.append(len(mantissa.split(".", 1)[1]))
            else:
                mantissa_precisions.append(0)
        return "scientific", max(mantissa_precisions) if mantissa_precisions else default_precision

    decimal_precisions = []
    for tok in num_tokens:
        if "." in tok:
            decimal_precisions.append(len(tok.split(".", 1)[1]))
        else:
            decimal_precisions.append(0)
    return "decimal", max(decimal_precisions) if decimal_precisions else default_precision


def serialize_tree_by_input_branch_length_style(
    tree: Tree,
    source_tree_path: Optional[str] = None,
    fmt: int = 0,
    precision: int = 15,
    omit_supports_if_source_has_none: bool = True,
) -> str:
    """Serialize a tree without losing branch-length precision.

    Each branch length is written with 15 significant digits (``%.15g``), which
    keeps every digit an inference program reports while hiding floating-point
    noise from processing (0.43043299999999995 -> 0.430433). The precision
    parameter does not override this numeric format. Source metadata determines
    whether branch lengths and supports are available.

    If ``source_tree_path`` names a Newick file without any branch length, the
    output has none either: ete3 gives such branches its default length 1.0,
    and writing it would invent lengths (zero lengths are kept).

    With ``omit_supports_if_source_has_none`` (the default), a source file
    without any numeric internal label is written without support values (see
    ``newick_format_for_source``); ete3 would otherwise write its default
    support 1.0 on every internal node.

    A support that is unknown (NaN, see ``mark_missing_supports``) is written as
    no label, as in the input.
    """
    _ = precision
    if omit_supports_if_source_has_none:
        fmt = newick_format_for_source(source_tree_path, fmt)
    return strip_lengths_if_source_has_none(
        strip_unknown_supports(tree.write(format=fmt, dist_formatter="%.15g")), source_tree_path
    )


_UNKNOWN_SUPPORT_TOKEN = re.compile(r"\)nan(?=[:,;)\[]|$)")


def strip_unknown_supports(tree_str: str) -> str:
    """Write an unknown support (NaN, ete3 writes ``nan``) as no label: ``)nan:`` -> ``):``."""
    return _UNKNOWN_SUPPORT_TOKEN.sub(")", tree_str)


_NEWICK_QUOTED = re.compile(r"'[^']*'")
_NEWICK_COMMENT = re.compile(r"\[[^\]]*\]")
_NEWICK_INTERNAL_LABEL = re.compile(r"\)\s*([^:,;()\[\]]*)")
_NEWICK_NUMBER = re.compile(r"^[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?$")


def source_has_no_supports(source_tree_path: Optional[str]) -> bool:
    """True if ``source_tree_path`` is a readable Newick file with no support value.

    A support value is a numeric label after a closing parenthesis, including
    each field of a multi-value label such as ``88.5/95`` (SH-aLRT/UFBoot).
    The decision is made on the file text, because ete3 gives every internal
    node of a tree without supports its default support 1.0, which cannot be
    told apart from a real support of 1. Non-numeric internal names do not
    count as supports. Returns False for anything that is not a readable file.
    """
    if not isinstance(source_tree_path, str) or not os.path.isfile(source_tree_path):
        return False
    try:
        with open(source_tree_path, "r", encoding="utf-8", errors="replace") as handle:
            raw = handle.read()
    except OSError:
        return False
    text = _NEWICK_COMMENT.sub("", _NEWICK_QUOTED.sub("''", raw))
    if not text.strip():
        return False
    for label in _NEWICK_INTERNAL_LABEL.findall(text):
        if any(_NEWICK_NUMBER.match(field.strip()) for field in label.split("/")):
            return False
    return True


def newick_format_for_source(source_tree_path: Optional[str], fmt: int = 0) -> int:
    """Return the ete3 write format that does not invent supports.

    Format 0 writes a support on every internal node; for a source without any
    support value (``source_has_no_supports``) format 5 is returned instead,
    which writes the same leaf names and branch lengths without supports. Any
    other format, or a source with supports, is returned unchanged.
    """
    if fmt == 0 and source_has_no_supports(source_tree_path):
        return 5
    return fmt


_BRANCH_LENGTH_TOKEN = re.compile(r":\s*[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?")


def source_has_no_branch_lengths(source_tree_path: Optional[str]) -> bool:
    """True if ``source_tree_path`` is a readable Newick file with no ``:length`` token."""
    if not isinstance(source_tree_path, str) or not os.path.isfile(source_tree_path):
        return False
    try:
        with open(source_tree_path, "r", encoding="utf-8", errors="replace") as handle:
            raw = handle.read()
    except OSError:
        return False
    return bool(raw.strip()) and _BRANCH_LENGTH_TOKEN.search(raw) is None


def strip_lengths_if_source_has_none(tree_str: str, source_tree_path: Optional[str]) -> str:
    """Remove the branch lengths ete3 filled in when the input tree had none."""
    if source_has_no_branch_lengths(source_tree_path):
        return _BRANCH_LENGTH_TOKEN.sub("", tree_str)
    return tree_str


def read_and_return_dict(filename: str, separator: str = "\t") -> Dict[str, str]:
    """Parse a two-column mapping file into a dictionary.

    Args:
        filename (str): Path to a delimiter-separated file containing key/value
            pairs in the first two columns.
        separator (str): Column delimiter used in the file.

    Returns:
        Dict[str, str]: Mapping from column-1 keys to column-2 values.

    Raises:
        FileNotFoundError: If the file does not exist.
        ValueError: If the file is empty.
        Exception: If parsing fails for any other reason.

    Assumptions:
        The file has no header and at least two columns per row. Keys and
        values are returned as text exactly as written (no numeric conversion;
        double quotes are kept as part of the text).
    """
    if not os.path.exists(filename):
        raise FileNotFoundError(f"File not found: {filename}")

    try:
        # Every field is text: without dtype=str a column holding only numbers
        # became int/float (gene "001" -> 1, species "3702" -> 3702) and "NA"
        # became NaN, so leaves no longer matched the map (audit 2026-12-11).
        # QUOTE_NONE: a double quote is part of the text, as in the input checks
        # (input_checks.read_two_columns); pandas stripped "OG4" to OG4 and failed
        # on an unbalanced quote.
        df = pd.read_csv(filename, sep=separator, header=None, dtype=str, keep_default_na=False,
                         quoting=csv.QUOTE_NONE)
        if df.empty:
            raise ValueError("Mapping file is empty")
        if 1 not in df.columns and separator == "\t":
            # Fallback for legacy mapping files using generic whitespace
            # delimiters instead of tabs.
            df = pd.read_csv(filename, sep=r"\s+", header=None, engine="python",
                             dtype=str, keep_default_na=False, quoting=csv.QUOTE_NONE)
        if 1 not in df.columns:
            raise ValueError(
                "Mapping file must contain at least two columns "
                "(key and value)."
            )
        return df.set_index(0)[1].to_dict()
    except Exception as exc:
        logging.error("Failed to parse mapping file %s: %s", filename, exc)
        raise


_SPECIES_NODE_NAME = re.compile(r"^S[1-9][0-9]$")


def generate_sps_voucher(sps_num: int) -> List[str]:
    """Generate unique three-character vouchers for species labeling.

    Args:
        sps_num (int): Number of species vouchers required.

    Returns:
        List[str]: Sorted list of unique voucher strings.

    Assumptions:
        Vouchers are sampled without replacement from 62 alphanumeric
        characters; the maximum available unique vouchers is 62P3.
    """
    characters = (
        [chr(i) for i in range(65, 91)]
        + [chr(i) for i in range(97, 123)]
        + [str(i) for i in range(10)]
    )

    vouchers: Set[str] = set()
    # "S" + digit 1-9 + another digit (81 codes) is excluded: num_sptree names
    # species-tree internal nodes S0, S1, ..., and a species voucher such as
    # "S74" would be read as that node (wrong GD levels for >= 335 species).
    max_possible = len(characters) * (len(characters) - 1) * (len(characters) - 2) - 81
    if sps_num > max_possible:  # prevent infinite loop
        raise ValueError(f"Cannot generate {sps_num} unique vouchers from {len(characters)} characters (max={max_possible})")
    while len(vouchers) < sps_num:
        voucher = "".join(random.sample(characters, 3))
        if _SPECIES_NODE_NAME.match(voucher):
            continue
        vouchers.add(voucher)

    return sorted(vouchers)


def gene_id_transfer(
    gene2taxa_list: str,
) -> Tuple[Dict[str, str], Dict[str, str], Dict[str, str], Dict[str, str]]:
    """Construct voucher-based gene identifiers and mapping dictionaries.

    Args:
        gene2taxa_list (str): Path to a mapping file with gene IDs in column 1
            and species names in column 2.

    Returns:
        Tuple[Dict[str, str], Dict[str, str], Dict[str, str], Dict[str, str]]:
            gene2new: Map from original gene IDs to voucher-based gene IDs.
            new2gene: Inverse map from voucher-based gene IDs to originals.
            voucher2taxa: Map from voucher codes to species names.
            taxa2voucher: Map from species names to voucher codes.

    Assumptions:
        The input file contains one gene per row and species names are
        consistent. Voucher assignment is random and therefore non-deterministic
        unless external seeding is applied.
    """
    from phylotracer.input_checks import read_gene_to_species  # noqa: PLC0415 (import cycle)

    random.seed(0)
    # the parser of the input checks (fields stripped), so the names match the checked ones
    gene2taxa = read_gene_to_species(gene2taxa_list, warn_repeats=False)
    gene2taxa_sorted = dict(sorted(gene2taxa.items(), key=lambda x: x[1]))

    taxa_list = sorted(set(gene2taxa_sorted.values()))
    taxa2voucher = dict(zip(taxa_list, generate_sps_voucher(len(taxa_list))))
    voucher2taxa = {v: k for k, v in taxa2voucher.items()}

    gene_counter: Dict[str, int] = {}
    new_gene_names: List[str] = []

    for species in gene2taxa_sorted.values():
        gene_counter[species] = gene_counter.get(species, 0) + 1
        new_gene_names.append(f"{taxa2voucher[species]}_{gene_counter[species]}")

    gene2new = dict(zip(gene2taxa_sorted.keys(), new_gene_names))
    new2gene = {v: k for k, v in gene2new.items()}

    return gene2new, new2gene, voucher2taxa, taxa2voucher


def rename_input_tre(tree: Tree, gene2new: Dict[str, str]) -> Tree:
    """Create a renamed copy of a tree using a gene ID mapping.

    Args:
        tree (Tree): ete3 Tree with leaf names as original gene IDs.
        gene2new (Dict[str, str]): Mapping from original gene IDs to new IDs.

    Returns:
        Tree: Copy of the input tree with renamed leaf nodes.

    Assumptions:
        Only leaf names present in gene2new are replaced; others remain unchanged.
    """
    tree_copy = tree.copy()
    for node in tree_copy.traverse():
        if node.name in gene2new:
            node.name = gene2new[node.name]
    return tree_copy


# =========================
# Tree Reading & Rooting
# =========================


_MULTI_SUPPORT_LABEL = re.compile(
    r"^\s*[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?(?:/[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)+\s*$"
)


def _apply_internal_label_supports(tree, tree_path) -> None:
    """Interpret internal labels after a format-1 fallback read.

    Labels such as ``88.5/95`` (IQ-TREE SH-aLRT/UFBoot) become ``support`` =
    first value, with a warning. Other non-numeric labels are kept as node names.
    In a tree where another non-root internal node has a numeric support, a named
    node has no support value: its support is unknown (NaN, as for an unlabelled
    node, see ``mark_missing_supports``) and never passes a cutoff. ete3's default
    1.0 read as 1 % on a 0-100 scale, so such a node failed every cutoff while the
    warning said it counted as fully supported. A tree without any
    numeric support keeps ete3's default 1.0 on every node, like every tree
    without support values. The root label is not used.
    """
    multi = 0
    named_nodes = []
    has_support = False
    number = re.compile(r"^[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?$")
    for node in tree.traverse():
        if node.is_leaf() or not node.name:
            continue
        label = node.name.strip()
        fields = label.split("/")
        values = [f for f in fields if number.match(f)]
        if number.match(label):
            node.support = float(label)            # plain numeric label
            node.name = ""
            has_support = has_support or not node.is_root()
        elif len(fields) > 1 and values and all(number.match(f) or f == "" for f in fields):
            node.support = float(values[0])        # e.g. 88.5/95 or /95: first available value
            node.name = ""
            multi += 1
            has_support = has_support or not node.is_root()
        elif not node.is_root():
            named_nodes.append(node)
    named = len(named_nodes)
    if has_support:
        for node in named_nodes:
            node.support = float("nan")
    src = tree_path if isinstance(tree_path, str) and len(tree_path) < 300 else "<newick string>"
    if multi:
        logging.warning(
            "%s: %d internal labels hold several support values (e.g. SH-aLRT/UFBoot); "
            "the first value is used as node support.", src, multi)
    if named and has_support:
        logging.warning(
            "%s: %d internal nodes carry non-numeric names and no support value; their support "
            "is unknown and never passes a support cutoff.", src, named)
    elif named:
        logging.warning(
            "%s: %d internal nodes carry non-numeric names and the tree has no support values; "
            "as in every tree without support values, support cutoffs keep all nodes.", src, named)


def _newick_text(tree_path) -> Optional[str]:
    """The Newick text of ``tree_path`` (a file path or a Newick string), or None."""
    if not isinstance(tree_path, str):
        return None
    if os.path.isfile(tree_path):
        try:
            with open(tree_path, "r", encoding="utf-8", errors="replace") as handle:
                return handle.read()
        except OSError:
            return None
    return tree_path


def _is_support_label(label: str) -> bool:
    return any(_NEWICK_NUMBER.match(field.strip()) for field in label.split("/"))


def mark_missing_supports(tree, tree_path) -> int:
    """Set the support of internal nodes written without a label to NaN (unknown).

    ete3 gives an internal node without a label its default support 1.0, which on a
    0-1 scale reads as 100 %: in ``((A_1,B_1)0.3,(A_2,B_2));`` the root edge got
    max(0.3, 1.0) = 1.0 and passed every cutoff. The labels are read from the Newick
    text (one per closing parenthesis, in the order of a postorder traversal). Only
    trees in which at least one non-root internal node has a numeric support are
    changed; a tree without any support value keeps ete3's default 1.0 on every
    node (and every support cutoff keeps its nodes), as before. Named nodes (a
    non-numeric label) are handled by ``_apply_internal_label_supports`` (unknown
    support in a tree with supports). The root label is never used.

    Returns the number of non-root internal nodes set to NaN.
    """
    raw = _newick_text(tree_path)
    if raw is None:
        return 0
    text = _NEWICK_COMMENT.sub("", _NEWICK_QUOTED.sub("''", raw))
    labels = [label.strip() for label in _NEWICK_INTERNAL_LABEL.findall(text)]
    internal = [node for node in tree.traverse("postorder") if not node.is_leaf()]
    if len(labels) != len(internal):
        return 0
    pairs = [(node, label) for node, label in zip(internal, labels) if not node.is_root()]
    if not any(label and _is_support_label(label) for _, label in pairs):
        return 0
    missing = 0
    for node, label in pairs:
        if not label:
            node.support = float("nan")
            missing += 1
    if missing:
        # nodes with one child are removed by the readers (``suppress_unary_nodes``)
        unknown = sum(
            1 for node in tree.traverse()
            if not node.is_leaf() and not node.is_root() and len(node.children) != 1
            and math.isnan(get_node_support(node, 1.0))
            and math.isnan(_support_after_unary_removal(node))
        )
        if unknown:
            src = tree_path if isinstance(tree_path, str) and len(tree_path) < 300 else "<newick string>"
            logging.warning(
                "%s: %d internal node(s) have no support value while others have one; their support "
                "is unknown and never passes a support cutoff.", src, unknown)
    return missing


def _support_unknown(node) -> bool:
    return math.isnan(float(node.support))


def _support_after_unary_removal(node) -> float:
    """The support ``node`` has after ``suppress_unary_nodes`` removed the unary nodes above it."""
    support, up = node.support, node.up
    while math.isnan(float(support)) and up is not None and up.up is not None and len(up.children) == 1:
        support, up = up.support, up.up
    return support


def suppress_unary_nodes(tree):
    """Remove nodes with a single child; return the (possibly new) root.

    The child takes the node's place among its parent's children and its
    branch length grows by the node's (ete3 ``delete(preserve_branch_length=True)``,
    but without moving the child to the end); the child keeps its own name.
    The node and its child define the same bipartition, so the child keeps its
    own support, and only if that is unknown (NaN, no label) does it take the
    removed node's support. For example, ``((a,b))90`` gives the clade (a,b) support 90.
    A root with a single child is replaced by that child (the root
    support is never used). A tree without such nodes is returned unchanged.

    Shared readers suppress unary nodes because they add no bipartition.
    """
    for node in list(tree.traverse("postorder")):
        if len(node.children) != 1 or node.up is None:
            continue
        child, parent = node.children[0], node.up
        child.dist += node.dist
        if _support_unknown(child) and not _support_unknown(node):
            child.support = node.support
        siblings = parent.children
        siblings[next(i for i, n in enumerate(siblings) if n is node)] = child
        child.up = parent
        node.children = []
        node.up = None
    while len(tree.children) == 1:
        tree = tree.children[0]
        tree.up = None
        tree.dist = 0.0  # as the root of a parsed tree
    return tree


def read_tree(tree_path: str) -> Tree:
    """Read a Newick tree as an ete3.Tree, with format fallback.

    Args:
        tree_path (str): Path to a Newick file or a Newick string.

    Returns:
        Tree: Parsed ete3 Tree. Internal nodes without a support label in a tree
        that has support values elsewhere get support NaN (``mark_missing_supports``).
        Nodes with a single child are removed (``suppress_unary_nodes``).

    Assumptions:
        The Newick string is valid; format fallback handles common variants.
    """
    try:
        tree = Tree(tree_path, format=0)
    except Exception:
        tree = Tree(tree_path, format=1)
        _apply_internal_label_supports(tree, tree_path)
    mark_missing_supports(tree, tree_path)
    return suppress_unary_nodes(tree)


def read_phylo_tree(tree_path: str) -> PhyloTree:
    """Read a Newick tree as an ete3.PhyloTree, with format fallback.

    Args:
        tree_path (str): Path to a Newick file or a Newick string.

    Returns:
        PhyloTree: Parsed ete3 PhyloTree; supports as in ``read_tree``, nodes
        with a single child removed (``suppress_unary_nodes``).

    Raises:
        Exception: Propagates parsing errors after logging.

    Assumptions:
        The Newick string is valid; format fallback handles common variants.
    """
    try:
        tree = PhyloTree(tree_path, format=0)
    except Exception:
        try:
            tree = PhyloTree(tree_path, format=1)
            _apply_internal_label_supports(tree, tree_path)
        except Exception as exc:
            logging.error("Failed to read tree: %s", tree_path)
            raise exc
    mark_missing_supports(tree, tree_path)
    return suppress_unary_nodes(tree)


def is_rooted(tree: Tree) -> bool:
    """Determine whether a tree is treated as rooted.

    Args:
        tree (Tree): ete3 Tree to evaluate.

    Returns:
        bool: True if the root has exactly two children.

    Assumptions:
        Binary root structure is used as the criterion for rootedness.
    """
    return len(tree.get_children()) == 2


def root_tre_with_midpoint_outgroup(tree: Tree) -> Tree:
    """Root an unrooted tree using midpoint rooting with a safe fallback.

    Args:
        tree (Tree): ete3 Tree to be rooted.

    Returns:
        Tree: A copy of the tree that is rooted if possible.

    Assumptions:
        Trees with fewer than three leaves are returned unchanged because
        midpoint rooting is undefined.
    """
    # copy() keeps full float precision; copy("newick") rounded lengths to 6 digits
    tree_copy = tree.copy()

    if is_rooted(tree_copy):
        return tree_copy

    leaves = tree_copy.get_leaves()
    if len(leaves) < 3:
        return tree_copy

    try:
        mid = tree_copy.get_midpoint_outgroup()
        tree_copy.set_outgroup(mid if not mid.is_root() else leaves[0])
    except Exception as exc:
        logging.warning("Midpoint rooting failed (%s); using first leaf", exc)
        tree_copy.set_outgroup(leaves[0])

    return tree_copy


# =========================
# Tree Structure Utilities
# =========================


def num_sptree(sptree):
    idx = 0
    num=1
    for i in sptree.traverse("postorder"):
        i.add_feature("num", num)
        num += 1
        if not i.is_leaf():
            i.name = f"S{idx}"
            idx += 1

    return sptree


def num_tre_node(tree: Tree) -> Tree:
    """Assign deterministic internal-node identifiers in postorder.

    Args:
        tree (Tree): ete3 Tree to label.

    Returns:
        Tree: The same tree with internal nodes named N0, N1, ...

    Assumptions:
        Leaf names are preserved; only internal node names are overwritten.
    """
    idx = 0
    num=1
    for node in tree.traverse("postorder"):
        node.add_feature("num", num)
        num+=1
        if not node.is_leaf():
            node.name = f"N{idx}"
            idx += 1
    return tree


def calculate_depth(node_a, node_b) -> int:
    """Compute a legacy topological distance between two nodes.

    Args:
        node_a: ete3 node.
        node_b: ete3 node.

    Returns:
        int: Topological distance measured in edges, with a +2 offset when
        one node is an ancestor of the other (legacy behavior).

    Assumptions:
        Nodes belong to the same tree.
    """
    if node_a in node_b.iter_ancestors() or node_b in node_a.iter_ancestors():
        return node_a.get_distance(node_b, topology_only=True) + 2

    ca = node_a.get_common_ancestor(node_b)
    return abs(
        node_a.get_distance(ca, topology_only=True)
        - node_b.get_distance(ca, topology_only=True)
    )


def calculate_deepvar(node_a, node_b) -> int:
    """Compute topological distance between two nodes without legacy offset.

    Args:
        node_a: ete3 node.
        node_b: ete3 node.

    Returns:
        int: Absolute difference of the two nodes' depths (edges from the root);
        for an ancestor-descendant pair, the number of edges between them.

    Assumptions:
        Nodes belong to the same tree.
    """
    def depth(node) -> int:
        return sum(1 for _ in node.iter_ancestors())

    # |d(a, lca) - d(b, lca)| equals the depth difference for every pair,
    # including ancestor-descendant pairs (R59-B1).
    return abs(depth(node_a) - depth(node_b))


# =========================
# Species Utilities
# =========================


def get_species_list(node) -> List[str]:
    """Extract species labels from leaf names under a node.

    Args:
        node: ete3 node or tree.

    Returns:
        List[str]: Species identifiers parsed as the prefix before the first
        underscore in each leaf name.

    Assumptions:
        Leaf names follow the ``Species_Gene`` convention.
    """
    if node is None:
        return []
    return [leaf.name.split("_")[0] for leaf in node.iter_leaves()]


def get_species_set(node) -> Set[str]:
    """Return unique species labels under a node.

    Args:
        node: ete3 node or tree.

    Returns:
        Set[str]: Unique species identifiers derived from leaf names.

    Assumptions:
        Leaf names follow the ``Species_Gene`` convention.
    """
    return set(get_species_list(node))


def calculate_species_num(node) -> int:
    """Count unique species represented under a node.

    Args:
        node: ete3 node or tree.

    Returns:
        int: Number of unique species under the node.
    """
    return len(get_species_set(node))


def species_sets_by_node(tree) -> Dict[object, Set[str]]:
    """Species below every node of a tree, from one post-order pass.

    ``species_sets_by_node(tree)[node] == get_species_set(node)`` for every
    node (species = leaf-name prefix before the first ``_``), without walking
    all leaves below each node again. The sets are shared with the caller's
    dictionary only; do not modify them.
    """
    sets = {}
    for node in tree.traverse("postorder"):
        children = node.children
        if children:
            species = set()
            for child in children:
                species |= sets[child]
        else:
            species = {node.name.split("_")[0]}
        sets[node] = species
    return sets


class _NodeIndex:
    """Nodes of an unchanged tree by name, and common ancestors, without a tree search per call.

    Use the first level-order match for single-name lookups. Multiple distinct
    names require an unambiguous match for each. Return None on a missing
    or ambiguous target. Rebuild after any topology or label change.
    """

    def __init__(self, tree):
        self.tree = tree
        self._first, self._repeated, self._depth = {}, set(), {}
        for node in tree.traverse("levelorder"):
            self._depth[node] = 0 if node is tree else self._depth[node.up] + 1
            if node.name in self._first:
                self._repeated.add(node.name)
            else:
                self._first[node.name] = node

    def find(self, name):
        """The node, or ``None`` when there is no such name."""
        return self._first.get(str(name))

    def ancestor(self, nodes):
        nodes = list(nodes)
        if not nodes:
            return None
        depth = self._depth
        top = nodes[0]
        below = {top}  # nodes known to lie at or below ``top``
        for node in nodes[1:]:
            path = []
            while node not in below:
                if depth[node] > depth[top]:
                    path.append(node)
                    node = node.up
                else:           # not below ``top``: the common ancestor is higher
                    top = top.up
                    below.add(top)
            below.update(path)
        return top

    def ancestor_of_names(self, names):
        names = tuple(names)
        nodes = [self._first.get(name) for name in names]
        if None in nodes or (len(nodes) > 1 and not self._repeated.isdisjoint(names)):
            return None
        return self.ancestor(nodes)


class SpeciesTreeLookup:
    """Memo of the species-tree lookups made by GD detection.

    ``annotate_gene_tree`` and ``find_dup_node`` look up the species-tree node
    of a species set (``species_tree & name`` or ``get_common_ancestor``), a
    node by name and the species below it, once per gene-tree node. The answers
    depend only on the species tree, so they are kept here: a lookup made with
    one instance returns exactly what the direct call returns. One instance
    may serve many gene trees (Phylo_Rooter scores every candidate root of a
    tree with one), but only while the species tree is not changed; the
    functions make a new one per call when none is given.
    """

    _FAILED = object()

    def __init__(self, species_tree):
        self.tree = species_tree
        self._index = None      # built on first use
        self._lca = {}
        self._species_below = {}
        self._overlap_map = {}
        # free memo for other results that depend only on the species tree (key chosen by the caller)
        self.memo = {}

    @property
    def index(self):
        """``_NodeIndex`` of the species tree."""
        if self._index is None:
            self._index = _NodeIndex(self.tree)
        return self._index

    def find(self, name):
        """``species_tree & name`` (same node, same error)."""
        hit = self.index.find(name)
        return hit if hit is not None else self.tree & name

    def for_family(self):
        """Share only the fixed tree index. Each family owns its query results."""
        lookup = SpeciesTreeLookup(self.tree)
        lookup._index = self.index
        return lookup

    def mapped_node(self, species):
        """Species-tree node of a species set as ``annotate_gene_tree`` maps it, or None if that raises."""
        key = frozenset(species)
        hit = self._lca.get(key, self._FAILED)
        if hit is self._FAILED:
            if len(key) == 1:
                hit = self.index.find(next(iter(key)))
            elif all(type(name) is str for name in key):
                hit = self.index.ancestor_of_names(key)
            else:
                try:
                    hit = self.tree.get_common_ancestor(list(key))
                except Exception:
                    hit = None
            self._lca[key] = hit
        return hit

    def node_by_name(self, name):
        """``species_tree & name``; raises as that does (TreeError) when there is no such node."""
        hit = self.index.find(name)
        if hit is None:
            raise TreeError(f"Node not found: {name!r}")
        return hit

    def species_below(self, name) -> Set[str]:
        """``get_species_set(species_tree & name)``; raises when there is no such node. Do not modify the set."""
        species = self._species_below.get(name)
        if species is None:
            species = get_species_set(self.node_by_name(name))
            self._species_below[name] = species
        return species

    def overlap_node(self, species):
        """``map_species_set_to_node(species_tree, species)``."""
        key = frozenset(species)
        hit = self._overlap_map.get(key, self._FAILED)
        if hit is self._FAILED:
            nodes = [node for node in map(self.index.find, key) if node is not None]
            hit = self.index.ancestor(nodes)
            self._overlap_map[key] = hit
        return hit


def _lookup_for(species_tree, lookup):
    if lookup is None or lookup.tree is not species_tree:
        return SpeciesTreeLookup(species_tree)
    return lookup


def annotate_gene_tree(gene_tree, species_tree, lookup=None):
    """Annotate a gene tree with species mapping and duplication features.

    This function attaches four features to each node: ``map`` (species-tree
    LCA name), ``depth`` (topological depth of the mapped node in the species
    tree), ``overlap`` (species overlap between child clades), and ``is_gd``
    (duplication flag).

    Args:
        gene_tree: ete3 PhyloTree representing a gene family.
        species_tree: ete3 PhyloTree representing the species phylogeny.
        lookup: optional ``SpeciesTreeLookup`` of ``species_tree`` to reuse
            across gene trees (results are the same without it).

    Returns:
        The same ``gene_tree`` with added node features.

    Assumptions:
        Leaf names encode species as the prefix before ``_`` and the species
        tree contains matching leaf labels. Duplication is flagged when the
        overlap between child species sets is at least one (legacy criterion).
        The ``depth`` feature is defined on the species tree (root = 0) and
        reflects the evolutionary depth of the mapped LCA. ``map`` holds the
        species-tree node's name, so the internal nodes of the species tree
        need unique names (``num_sptree``) for ``find_dup_node``.
    """
    lookup = _lookup_for(species_tree, lookup)
    for s_node in species_tree.traverse("preorder"):
        if s_node.up is None:
            s_node.add_feature("depth", 0)
        else:
            s_node.add_feature("depth", s_node.up.depth + 1)

    species_of = species_sets_by_node(gene_tree)
    for node in gene_tree.traverse("postorder"):
        curr_sps = species_of[node]

        if not curr_sps:
            continue

        mapped_node = lookup.mapped_node(curr_sps)
        if mapped_node is None:
            node.add_feature("map", "unknown")
            node.add_feature("depth", None)
        else:
            node.add_feature("map", mapped_node.name)
            node.add_feature("depth", mapped_node.depth)

        children = node.children
        if children and len(children) == 2:
            overlap_num = len(species_of[children[0]] & species_of[children[1]])
            node.add_feature("overlap", overlap_num)
            node.add_feature("is_gd", overlap_num >= 1)
        else:
            node.add_feature("overlap", 0)
            node.add_feature("is_gd", False)

    return gene_tree


# =========================
# Branch Length Utilities
# =========================


def compute_tip_to_root_branch_length_variance(tree: Tree) -> float:
    """Compute variance of tip-to-root distances.

    Args:
        tree (Tree): ete3 Tree with branch lengths.

    Returns:
        float: Variance of distances from each leaf to the root, or 0.0 for
        fewer than two leaves.

    Assumptions:
        Branch lengths are defined and non-negative.
    """
    distances = [tree.get_distance(leaf) for leaf in tree.iter_leaves()]
    return float(np.var(distances)) if len(distances) > 1 else 0.0


def realign_branch_length(tree: Tree) -> Tree:
    """Re-scale branch lengths so every tip is equidistant from the root.

    A copy of the input tree is returned with each leaf's branch length
    adjusted so that the root-to-tip distance equals the maximum observed
    root-to-tip distance in the original tree.

    Args:
        tree (Tree): ete3 Tree with branch lengths.

    Returns:
        Tree: A new tree with adjusted branch lengths.

    Assumptions:
        Branch lengths are defined and non-negative.
    """
    t = tree.copy()
    max_dist = max((t.get_distance(leaf) for leaf in t.iter_leaves()), default=0.0)
    for leaf in t.iter_leaves():
        current = t.get_distance(leaf)
        leaf.dist += max_dist - current
    return t


def get_max_deepth(tree) -> int:
    """Return the maximum topological depth of a tree.

    Depth is counted as the number of levels from root to deepest leaf,
    inclusive (root counts as level 1, its children as level 2, etc.).

    Args:
        tree: ete3 Tree, or ``None``.

    Returns:
        int: Maximum depth.  Returns 0 when *tree* is ``None``.
    """
    if tree is None:
        return 0
    depths = {}
    for node in tree.traverse("levelorder"):
        if node.is_root():
            depths[node] = 1
        else:
            depths[node] = depths[node.up] + 1
    return max(depths.values()) if depths else 0


# =========================
# Duplication Detection
# =========================


def judge_support(support: float, threshold: float) -> bool:
    """Evaluate whether a support value meets a threshold.

    Args:
        support (float): Node support, either in [0, 1] or [0, 100].
        threshold (float): Support cutoff, either in [0, 1] or [0, 100].

    Returns:
        bool: True if support >= threshold after normalization.

    Assumptions:
        Values <= 1 are interpreted as fractions and converted to percent.
    """
    if 0 < support <= 1:
        support = support * 100
    if 0 < threshold <= 1:
        threshold = threshold * 100
    return support >= threshold


def infer_support_scale(tree) -> float:
    """Return the support scale of one tree: 100.0 or 1.0.

    The scale is decided once per tree, never per value: if any non-root internal
    node carries a support value above 1 the tree is on a 0-100 scale (bootstrap,
    UFBoot, SH-aLRT); otherwise it is on a 0-1 scale (posterior probabilities,
    local supports) or carries no supports at all. Leaves and the root are
    excluded because ete3 fills them with the default value 1.0.
    """
    for node in tree.traverse():
        if node.is_leaf() or node.is_root():
            continue
        if node.support > 1:
            return 100.0
    return 1.0


def get_node_support(node, scale: float) -> float:
    """Return the support of the bipartition defined by ``node``, in the tree's own scale.

    * Leaf: a terminal edge is always present; returns ``scale`` (100 %).
    * Root: the root of a rooted tree sits on one edge of the unrooted tree,
      so its support is that edge's support. Rerooting stores it on both root
      children, but trees rooted by other tools often carry it on one child
      only (the other holds ete3's default 1.0), so the larger child value is
      used. ``root.support`` itself (ete3 default 1.0) is never used. A child
      whose support is unknown (NaN: no label, see ``mark_missing_supports``) is
      ignored; if neither child has a value the root-edge support is NaN.
    * A child of a bifurcating root whose sibling is a leaf: its bipartition is
      that terminal edge; returns ``scale`` (100 %). Under a multifurcating
      (unrooted) root every child keeps its own support.
    * A child of a bifurcating root whose sibling is internal: both root
      children define the same bipartition (the root edge), so it gets the
      root-edge support, i.e. the larger of the two children's values.
    * Any other node: its own support; NaN (unknown) stays NaN, and NaN never
      passes ``support_passes``.
    """
    if node.is_leaf():
        return scale
    if node.is_root():
        children = node.get_children()
        if not children or any(child.is_leaf() for child in children):
            return scale
        return _root_edge_support(children)
    parent = node.up
    if parent is not None and parent.is_root() and len(parent.get_children()) == 2:
        # Only a bifurcating root makes its two children share one bipartition;
        # under a multifurcating root each child is its own split (WD2-06).
        siblings = parent.get_children()
        if any(sibling.is_leaf() for sibling in siblings if sibling is not node):
            return scale
        return _root_edge_support(siblings)
    return node.support


def _root_edge_support(children) -> float:
    """Support of the root edge: the larger labelled value of the two root children, else NaN."""
    values = [child.support for child in children if not math.isnan(child.support)]
    return max(values) if values else float("nan")


def support_passes(node, cutoff: float, scale: float) -> bool:
    """True if the bipartition support of ``node`` reaches ``cutoff`` (an unknown support never does).

    ``cutoff`` is on the documented 0-100 scale (a value strictly between 0 and
    1 is read as a fraction); ``scale`` comes from ``infer_support_scale`` of
    the tree that contains ``node``.

    A nonpositive cutoff disables the support filter. A positive cutoff rejects unknown support.
    """
    threshold = normalize_support_threshold(cutoff)
    return threshold <= 0 or get_node_support_percent(node, scale) >= threshold


# Supports and cutoffs are compared in percent after rounding to this many
# decimals. Converting a 0-1 value to percent is a binary floating-point
# multiplication (0.29 * 100 = 28.999999999999996), so without rounding a
# support equal to an integer cutoff (0.29 vs 29) was read as below it and,
# for example, collapsed by PhyloTree_CollapseExpand (smoke test 2026-12-12).
# Both sides are rounded here, so every caller (support_passes, find_dup_node,
# PhyloTree_CollapseExpand, OrthoFilter_Mono, HaploFinder, ...) is covered.
SUPPORT_PERCENT_DECIMALS = 9


def get_node_support_percent(node, scale: float) -> float:
    """Return ``get_node_support`` converted to percent using the tree-level scale.

    The value is rounded to ``SUPPORT_PERCENT_DECIMALS`` decimals (0.29 -> 29.0,
    not 28.999999999999996).
    """
    value = get_node_support(node, scale)
    percent = value * 100.0 if scale == 1.0 else value
    return round(float(percent), SUPPORT_PERCENT_DECIMALS)


def normalize_support_threshold(threshold: float) -> float:
    """Return a support cutoff in percent.

    Cutoffs are documented on a 0-100 scale; a value strictly between 0 and 1
    (e.g. 0.5) is read as a fraction and converted (0.5 -> 50). A cutoff of
    exactly 1 means 1 %. The result is rounded to ``SUPPORT_PERCENT_DECIMALS``
    decimals, like ``get_node_support_percent``.
    """
    if 0 < threshold < 1:
        threshold = threshold * 100.0
    return round(float(threshold), SUPPORT_PERCENT_DECIMALS)


def sps_dup_num(sps_list: List[str], unique_sps: Set[str]) -> int:
    """Count the number of duplicated species in a list of species labels.

    Args:
        sps_list (List[str]): Species labels for all leaves in a subtree.
        unique_sps (Set[str]): Unique species set used to initialize counts.

    Returns:
        int: Number of species appearing more than once.

    Assumptions:
        Species labels are consistent and comparable.
    """
    counts = dict.fromkeys(unique_sps, 0)
    duplicated = set()

    for sps in sps_list:
        counts[sps] += 1
        if counts[sps] > 1:
            duplicated.add(sps)

    return len(duplicated)


def get_gene_pairs(gd_node) -> List[Tuple[str, str, str]]:
    """Extract cross-child gene pairs grouped by species for a GD node.

    Args:
        gd_node: Duplication node with exactly two child clades.

    Returns:
        List[Tuple[str, str, str]]: ``(species, gene_left, gene_right)`` tuples.
        Missing genes on one side are represented by ``None``.

    Assumptions:
        Leaf names follow the ``Species_Gene`` convention and each child clade
        corresponds to one duplicated lineage.
    """
    children = gd_node.get_children()
    if len(children) != 2:
        return []

    def collect_genes_by_species(clade):
        species_to_genes = {}
        for leaf in clade.get_leaves():
            species = leaf.name.split("_", 1)[0]
            species_to_genes.setdefault(species, []).append(leaf.name)
        return species_to_genes

    left_map = collect_genes_by_species(children[0])
    right_map = collect_genes_by_species(children[1])
    # Sorted: iterating the set made the row order of gd_result_*.txt depend on
    # PYTHONHASHSEED. Species codes sort like the species names they stand for.
    all_species = sorted(set(left_map.keys()) | set(right_map.keys()))

    pairs: List[Tuple[str, str, str]] = []
    for species in all_species:
        left_genes = left_map.get(species, [None])
        right_genes = right_map.get(species, [None])
        for gene_left in left_genes:
            for gene_right in right_genes:
                pairs.append((species, gene_left, gene_right))

    return pairs

def find_tre_dup(tree: PhyloTree) -> Tuple[List[str], Set[str]]:
    """Extract duplication event pairs from reconciliation metadata.

    Args:
        tree (PhyloTree): ete3 PhyloTree supporting reconciliation events.

    Returns:
        Tuple[List[str], Set[str]]: A list of duplication event strings and the
        set of leaf names in the tree.

    Raises:
        ValueError: If the tree does not provide reconciliation events.

    Assumptions:
        Events of type ``D`` indicate gene duplications and contain ``in_seqs``
        and ``out_seqs`` attributes.
    """
    if not hasattr(tree, "get_descendant_evol_events"):
        raise ValueError("Tree does not support reconciliation events")

    pairs = []
    leaves = set(tree.get_leaf_names())

    for ev in tree.get_descendant_evol_events():
        if ev.etype == "D":
            pairs.append(",".join(ev.in_seqs) + "<=>" + ",".join(ev.out_seqs))

    return pairs, leaves


def map_species_set_to_node(species_tree, species_set):
    """Map a species set to the corresponding node in a species tree.

    Args:
        species_tree: ete3 PhyloTree for the species phylogeny.
        species_set: Iterable of species names.

    Returns:
        TreeNode or None: The LCA node of the provided species, or None if no
        valid species are found.

    Assumptions:
        Species names correspond to leaf labels in ``species_tree``; missing
        species are ignored.
    """
    if not species_set:
        return None

    nodes = []
    for sp in species_set:
        try:
            nodes.append(species_tree & sp)
        except Exception:
            continue

    if not nodes:
        return None

    # Single species: return the leaf node directly.
    if len(nodes) == 1:
        return nodes[0]

    # Multiple species: return their most recent common ancestor.
    return species_tree.get_common_ancestor(nodes)


def find_dup_node(
    gene_tree: PhyloTree,
    species_tree: PhyloTree,
    gd_support: int = 50,
    clade_support: int = 0,
    dup_species_num: int = 2,
    dup_species_percent: float = 0,
    max_topology_distance: int = 1,
    support_scale_mode: str = "auto",
    lookup=None,
    audit=None,
    audit_target=None,
) -> List:
    """Identify duplication nodes using reconciliation and overlap criteria.

    Args:
        gene_tree (PhyloTree): Gene tree annotated with ``map`` and ``is_gd``.
        species_tree (Tree): Species tree used for mapping and distance checks.
        gd_support (int): Minimum support for candidate duplication nodes.
        clade_support (int): Minimum support required for child clades.
        dup_species_num (int): Minimum number of overlapping species required
            to exclude small-scale duplications.
        dup_species_percent (float): Minimum fraction of overlapping species
            relative to all species under the node.
        max_topology_distance (int): Maximum allowed distance between the
            overlap LCA and the mapped duplication node in the species tree.
        support_scale_mode (str): ``"auto"`` decides the support scale once per
            tree (``infer_support_scale``) and uses ``get_node_support_percent``
            (root support = root-edge support; leaves = 100 %); this is the
            default and is used by every module. ``"legacy"`` reproduces
            PhyloTracer <= 1.0 (``judge_support``, which converts every value
            <= 1 to percent, and ete3's default 1.0 at the root) and is kept
            only for comparisons with old results.
        audit: optional counter of candidate nodes and their first exclusion reason.
        audit_target: restrict these counts to one mapped species node.
        lookup: optional ``SpeciesTreeLookup`` of ``species_tree`` to reuse
            across gene trees (results are the same without it).

    Returns:
        List: List of ete3 nodes that meet duplication criteria.

    Assumptions:
        The gene tree has been annotated with ``map`` and ``is_gd`` features and
        uses species labels compatible with ``species_tree``."""
    dup_nodes = []
    lookup = _lookup_for(species_tree, lookup)
    species_of = None  # species below each gene-tree node, computed on first use

    if support_scale_mode not in ("legacy", "auto"):
        raise ValueError(f"support_scale_mode must be 'legacy' or 'auto', got {support_scale_mode!r}")
    if support_scale_mode == "auto":
        scale = infer_support_scale(gene_tree)
        gd_cutoff = normalize_support_threshold(gd_support)
        clade_cutoff = normalize_support_threshold(clade_support)

        def passes(n, cutoff):
            # as support_passes: a cutoff <= 0 is no filter (also for an unknown support)
            return cutoff <= 0 or get_node_support_percent(n, scale) >= cutoff
    else:
        def passes(n, cutoff):
            return judge_support(n.support, cutoff)
        gd_cutoff, clade_cutoff = gd_support, clade_support

    for node in gene_tree.traverse("postorder"):
        if node.is_leaf() or not getattr(node, "is_gd", False):
            continue
        
        record = audit is not None and (audit_target is None or getattr(node, "map", None) == audit_target)
        if record:
            audit["candidates"] += 1
        if not passes(node, gd_cutoff):
            if record:
                audit["gd_support"] += 1
            continue
        
        children = node.get_children()
        if len(children) != 2:
            if record:
                audit["nonbinary"] += 1
            continue

        if any(not passes(c, clade_cutoff) for c in children):
            if record:
                audit["clade_support"] += 1
            continue

        if not hasattr(node, 'map') or node.map == "unknown":
            if record:
                audit["unmapped"] += 1
            continue

        try:  # guard against TreeError when node.map not in species_tree
            species_set = lookup.species_below(node.map)
        except Exception:
            if record:
                audit["unmapped"] += 1
            continue
        if not species_set:
            if record:
                audit["unmapped"] += 1
            continue

        if species_of is None:
            species_of = species_sets_by_node(gene_tree)
        overlap_sps = species_of[children[0]] & species_of[children[1]]
        overlap_num = len(overlap_sps)

        # Exclude small-scale duplications by enforcing a minimum overlap.
        if overlap_num < dup_species_num:
            if record:
                audit["shared_species"] += 1
            continue

        if overlap_num / len(species_set) < dup_species_percent:
            if record:
                audit["overlap_fraction"] += 1
            continue

        # Map overlap species to the species-tree LCA for topology validation.
        dup_map = lookup.overlap_node(overlap_sps)

        if dup_map is None:
            if record:
                audit["no_overlap_lca"] += 1
            continue

        clade_map = lookup.node_by_name(node.map)

        if abs(clade_map.depth - dup_map.depth) > max_topology_distance:
            if record:
                audit["deepvar"] += 1
            continue

        if record:
            audit["accepted"] += 1
        dup_nodes.append(node)

    return dup_nodes


def calculate_gd_num(tree: PhyloTree, species_tree: PhyloTree) -> int:
    """Count gene duplication events using default detection criteria.

    Args:
        tree (PhyloTree): Annotated gene tree.
        species_tree (PhyloTree): Species tree for reconciliation.

    Returns:
        int: Number of duplication nodes.

    Assumptions:
        The tree has been annotated with ``map`` and ``is_gd`` features.
    """
    gd_nodes = find_dup_node(tree, species_tree)
    return len(gd_nodes)


def parse_loss_path(path_str: str) -> List[Tuple[str, int]]:
    """Parse loss path string into list of (node_name, copy_number) tuples.

    Args:
        path_str: Path string like "S0(2)->S1(1)->S2(0)" or "NA"

    Returns:
        List of (node_name, copy_number) tuples. Empty list for invalid/NA paths.

    Example:
        >>> parse_loss_path("S0(2)->S1(1)->S2(0)")
        [('S0', 2), ('S1', 1), ('S2', 0)]
    """
    if not path_str or path_str == "NA":
        return []
    parsed = []
    for step in str(path_str).split("->"):
        match = re.search(r"(.+?)\((\d+)\)$", step.strip())
        if match:
            parsed.append((match.group(1).strip(), int(match.group(2))))
    return parsed


def is_internal_node(name: str) -> bool:
    """Check if node name is an S-numbered internal node.

    Args:
        name: Node name to check

    Returns:
        True if name matches pattern S0, S1, S2, etc.
    """
    return isinstance(name, str) and bool(re.fullmatch(r"S\d+", name))


def parse_node_number(name: str) -> Optional[int]:
    """Extract numeric ID from S-numbered internal node.

    Args:
        name: Node name like "S0", "S1", etc.

    Returns:
        Integer ID or None if not an internal node.

    Example:
        >>> parse_node_number("S42")
        42
        >>> parse_node_number("Species_A")
        None
    """
    if is_internal_node(name):
        return int(name[1:])
    return None
