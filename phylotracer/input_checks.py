"""Shared input validation and failure handling for the PhyloTracer command line.

Two rules decide what happens when an input is wrong:

* A problem in a file that every gene tree shares (the tree list, the gene to
  species map, the species tree, an annotation file) stops the run before any
  output is written. :class:`InputError` carries a message that names the
  option, the file and, where it applies, the line; the exit code is 2.
* A problem confined to one gene tree (file missing, empty or not Newick, a
  species that is not in the species tree, a failure while the tree is
  processed) skips that tree. The tree, a category and the reason are written
  to ``skipped_trees.tsv`` and the run continues. If no listed tree could be
  processed the exit code is 1.
* A tree that fails with an unexpected error (category ``unexpected_error``:
  an exception that is not one of the expected input problems, most likely a
  bug) is skipped the same way, but the exit code is then 1 unless
  ``--skip_trees_with_errors`` is given. Every run with a gene-tree list ends
  with one summary line: the number of skipped trees per category.
* Genes that are not in the gene to species map stop the run before any output
  (exit code 2), with the affected trees and genes named; a species is never
  guessed from a gene name. With ``--skip_trees_with_unmapped_genes`` the trees
  that contain such genes are skipped and recorded instead.

``Phylo_Tracer.main`` calls :func:`check_input_files` and :func:`preflight`
before a command starts and :func:`write_skipped_trees` when it ends.
"""
from __future__ import annotations

import logging
import os
import re
import sys
import tempfile
from dataclasses import dataclass, field

from ete3 import Tree

logger = logging.getLogger(__name__)

EXIT_RUN_ERROR = 1
EXIT_INPUT_ERROR = 2

SKIPPED_TREES_FILE = "skipped_trees.tsv"
SKIPPED_TREES_COLUMNS = ("tree_id", "tree_path", "stage", "category", "reason")
PREFLIGHT_STAGE = "input_check"

# Category of a skipped tree (column "category" of skipped_trees.tsv). Every
# category except UNEXPECTED_ERROR is an expected problem of the input tree.
UNEXPECTED_ERROR = "unexpected_error"
EXPECTED_SKIP_CATEGORIES = (
    "tree_file_missing",            # listed file does not exist
    "tree_file_empty",
    "not_newick",                   # cannot be parsed
    "unnamed_leaf",
    "duplicate_gene",               # a gene is a leaf twice
    "unmapped_gene",                # only with --skip_trees_with_unmapped_genes
    "species_not_in_species_tree",  # reconciling commands
    "unrooted_gene_tree",           # root with more than two children where a rooted tree is needed
    "polytomy_in_gene_tree",        # Ortho_Retriever needs bifurcating internal nodes
    "no_branch_lengths",            # OrthoFilter_LB needs branch lengths
    "not_single_copy",              # TreeTopology_Summarizer needs one gene per species
    "single_species",               # one species: no topology (TreeTopology_Summarizer), one gene: no orthologs (Ortho_Retriever)
    "unary_node_in_gene_tree",      # HaploFinder: a node with a single child
)
SKIP_ERRORS_OPTION = "--skip_trees_with_errors"

# Commands whose analysis reconciles gene trees with the species tree (LCA
# mapping, duplication detection, A/B child lineages). They need a rooted,
# strictly bifurcating species tree that contains every species of a gene tree.
# Tree_Comparator mode 2 only compares species clusters on the shared species
# and accepts polytomies; the visualizers only draw the tree.
COMMANDS_REQUIRING_BIFURCATING_SPECIES_TREE = (
    "Phylo_Rooter",
    "OrthoFilter_Mono",
    "GD_Detector",
    "GD_Loss_Tracker",
    "Hybrid_Tracer",
    "HaploFinder",
    "Tree_Visualizer",
)

# Genes missing from the gene to species map: every command that reads a gene
# tree list and a map stops before any output (exit code 2), unless this option
# is given; then the trees that contain such genes are skipped and recorded.
SKIP_UNMAPPED_OPTION = "--skip_trees_with_unmapped_genes"
# how many trees and genes the error message names (the full list is in a file)
UNMAPPED_SHOWN = 10

# HaploFinder is run with maps whose focal species are not leaves of the species
# tree (bundled example 17: arh/ari/ard in the map, ARH/ARI/ARD in the tree);
# ``annotate_gene_tree`` maps nodes with such species to "unknown". That
# behaviour is kept: the species are named in a warning, no tree is skipped.
COMMANDS_TOLERATING_SPECIES_OUTSIDE_TREE = ("HaploFinder",)

# option name -> argparse attribute, for every input given as one file
SINGLE_FILE_OPTIONS = (
    ("--input_GF_list", "input_GF_list"),
    ("--input_Seq_GF_list", "input_Seq_GF_list"),
    ("--lineage_map", "lineage_map"),
    ("--gene_blocks", "gene_blocks"),
    ("--subgenome_labels", "subgenome_labels"),
    ("--input_imap", "input_imap"),
    ("--input_sps_tree", "input_sps_tree"),
    ("--input_gene_length", "input_gene_length"),
    ("--input_taxa", "input_taxa"),
    ("--gd_result", "gd_result"),
    ("--gd_loss_result", "gd_loss_result"),
    ("--hyde_out", "hyde_out"),
    ("--heatmap_matrix", "heatmap_matrix"),
    ("--input_fasta", "input_fasta"),
    ("--species_a_gff", "species_a_gff"),
    ("--reference_panel", "reference_panel"),
    ("--panel_alignments", "panel_alignments"),
    ("--species_b_gff", "species_b_gff"),
    ("--species_a_lens", "species_a_lens"),
    ("--species_b_lens", "species_b_lens"),
    ("--visual_chr_a", "visual_chr_a"),
    ("--visual_chr_b", "visual_chr_b"),
    ("--micro_parent2_gff", "micro_parent2_gff"),
    ("--outgroup", "outgroup"),
)


class PhyloTracerError(Exception):
    """Base class of the errors that end a run with a message instead of a traceback."""

    exit_code = EXIT_RUN_ERROR


class InputError(PhyloTracerError):
    """A problem with user input; the message names the option, the file and the cause."""

    exit_code = EXIT_INPUT_ERROR


class RunError(PhyloTracerError):
    """The command could not produce its result although the inputs were accepted."""

    exit_code = EXIT_RUN_ERROR


# ----------------------------------------------------------------------
# Skipped-tree log
# ----------------------------------------------------------------------

_SKIPPED: list[tuple[str, str, str, str, str]] = []


def reset_skipped_trees() -> None:
    """Forget the skipped trees of an earlier run in the same process."""
    del _SKIPPED[:]


def record_skipped_tree(tree_id, tree_path, stage: str, reason, quiet: bool = False,
                        category: str = UNEXPECTED_ERROR) -> None:
    """Remember that ``tree_id`` was skipped, in which ``category`` and why (one line of text).

    The default category is ``unexpected_error``: callers that skip a tree for
    an expected input problem name one of ``EXPECTED_SKIP_CATEGORIES``.
    """
    text = " ".join(str(reason).split()) or "unspecified"
    _SKIPPED.append((str(tree_id), str(tree_path or ""), str(stage), str(category), text))
    if not quiet:
        logger.warning("[Skip] %s (%s, %s): %s", tree_id, stage, category, text)


def skipped_trees() -> list[tuple[str, str, str, str, str]]:
    """Skipped trees recorded so far, in the order they were recorded."""
    return list(_SKIPPED)


def skipped_counts_by_category() -> dict[str, int]:
    """Number of distinct skipped trees per category (expected categories first, in fixed order)."""
    trees: dict[str, set] = {}
    for tree_id, _, _, category, _ in _SKIPPED:
        trees.setdefault(category, set()).add(tree_id)
    order = list(EXPECTED_SKIP_CATEGORIES) + [UNEXPECTED_ERROR]
    names = sorted(trees, key=lambda name: (order.index(name) if name in order else len(order), name))
    return {name: len(trees[name]) for name in names}


def unexpected_errors() -> list[tuple[str, str, str, str, str]]:
    """Skipped-tree rows whose category is ``unexpected_error``."""
    return [row for row in _SKIPPED if row[3] == UNEXPECTED_ERROR]


def extend_skipped_trees(rows) -> None:
    """Add rows collected elsewhere (for example in worker processes)."""
    for row in rows:
        _SKIPPED.append(tuple(str(x) for x in row))


def take_skipped_trees_since(start: int) -> list[tuple[str, str, str, str, str]]:
    """Remove and return the rows recorded after the first ``start`` rows.

    A per-tree task run by ``phylotracer.parallel`` hands its rows back to the
    main process this way, which adds them with ``extend_skipped_trees`` in
    input order (in a single process the rows are taken out and put back).
    """
    rows = _SKIPPED[start:]
    del _SKIPPED[start:]
    return rows


def write_skipped_trees(path: str) -> int:
    """Write the skipped-tree table (header only when nothing was skipped)."""
    with open(path, "w", encoding="utf-8") as handle:
        handle.write("\t".join(SKIPPED_TREES_COLUMNS) + "\n")
        for row in _SKIPPED:
            handle.write("\t".join(row) + "\n")
    return len(_SKIPPED)


def remove_partial_outputs(*paths) -> None:
    """Remove the files a failed tree may have left behind (missing files are fine)."""
    for path in paths:
        try:
            if path and os.path.isfile(path):
                os.remove(path)
        except OSError as exc:
            logger.warning("Could not remove partial output %s: %s", path, exc)


def describe_exception(exc: BaseException) -> str:
    """Exception type and the first line of its message."""
    text = str(exc).strip()
    first_line = text.splitlines()[0] if text else ""
    return f"{type(exc).__name__}: {first_line}" if first_line else type(exc).__name__


# ----------------------------------------------------------------------
# File-level checks
# ----------------------------------------------------------------------


def check_readable_file(path: str, option: str) -> None:
    """Raise ``InputError`` unless ``path`` is an existing, non-empty file."""
    if not os.path.exists(path):
        raise InputError(f"{option}: file not found: {path}")
    if not os.path.isfile(path):
        raise InputError(f"{option}: not a regular file: {path}")
    if os.path.getsize(path) == 0:
        raise InputError(f"{option}: file is empty: {path}")


def check_input_files(args) -> None:
    """Every input file named on the command line must exist and hold data."""
    for option, attr in SINGLE_FILE_OPTIONS:
        value = getattr(args, attr, None)
        if isinstance(value, str) and value:
            check_readable_file(value, option)
    for value in getattr(args, "gene_categories", None) or []:
        check_readable_file(value, "--gene_categories")
    for value in getattr(args, "synteny", None) or []:
        check_readable_file(value, "--synteny")
    for value in getattr(args, "micro_synteny", None) or []:
        check_readable_file(value, "--micro_synteny")
    synteny = getattr(args, "input_synteny_blocks", None)
    if isinstance(synteny, str) and synteny and not os.path.exists(synteny):
        raise InputError(f"--input_synteny_blocks: file or directory not found: {synteny}")


def split_columns(line: str, path_column: bool = False) -> list[str]:
    """Fields of one line of a column file, stripped.

    Columns are separated by a tab; trailing empty tab fields beyond the second
    are dropped. A line without a tab is split on white space (for a path
    column only at the first white space, so paths may contain blanks).
    """
    if "\t" in line:
        fields = line.split("\t")
        while len(fields) > 2 and not fields[-1].strip():
            fields.pop()
    elif path_column:
        fields = line.split(None, 1)
    else:
        fields = line.split()
    return [f.strip() for f in fields]


def column_count_error(option: str, path: str, line_no: int, line: str, what: str, fields) -> InputError | None:
    """The error for a line that does not hold exactly two non-empty columns, or None."""
    shown = repr(line[:80])
    if len(fields) < 2:
        return InputError(f"{option}: {path}, line {line_no}: expected two tab-separated columns ({what}), "
                          f"found {shown}")
    if len(fields) > 2:
        hint = "" if "\t" in line else (
            "; a line without a tab is split at white space, so a name that contains spaces needs a tab "
            "between the two columns")
        return InputError(f"{option}: {path}, line {line_no}: expected two columns ({what}), found "
                          f"{len(fields)}: {shown}{hint}")
    if not fields[0] or not fields[1]:
        which = "first" if not fields[0] else "second"
        return InputError(f"{option}: {path}, line {line_no}: expected two tab-separated columns ({what}); "
                          f"the {which} column is empty: {shown}")
    return None


def read_two_columns(path: str, option: str, what: str, path_column: bool = False,
                     skip_comments: bool = False, skip_first_line: bool = False) -> list[tuple[int, str, str]]:
    """Read a two-column table as ``(line_number, key, value)`` triples.

    Blank lines are ignored, and with ``skip_comments`` lines starting with
    ``#`` as well (``skip_first_line``: a header line). Columns are split by
    :func:`split_columns` (fields stripped of white space); a UTF-8 byte-order
    mark is removed. This is the one parser of two-column inputs: the checks
    before a run and the commands read the same keys and values. A line with fewer or more than two columns, or with
    an empty column, stops the run (:class:`InputError` naming file and line),
    and so does a file without any entry.
    """
    check_readable_file(path, option)
    entries = []
    with open(path, "r", encoding="utf-8-sig", errors="replace") as handle:
        for line_no, raw in enumerate(handle, 1):
            if skip_first_line and line_no == 1:
                continue
            if option == "--input_imap" and raw.count("\t") == 1:
                # the usual line (two filled columns): same result as the general code below
                key, value = raw.split("\t")
                key, value = key.strip(), value.strip()
                if key and value:
                    if not (skip_comments and key.startswith("#")):
                        entries.append((line_no, key, value))
                    continue
            line = raw.rstrip("\r\n")
            if not line.strip() or (skip_comments and line.lstrip().startswith("#")):
                continue
            fields = split_columns(line, path_column)
            error = column_count_error(option, path, line_no, line, what, fields)
            if error is not None:
                raise error
            entries.append((line_no, fields[0], fields[1]))
    if not entries:
        raise InputError(f"{option}: {path} has no entries ({what})")
    return entries


def read_two_column_map(path: str, option: str, what: str, key_name: str, value_name: str,
                        skip_first_line: bool = False) -> dict[str, str]:
    """Key to value map of a two-column file (see :func:`read_two_columns`).

    A key listed twice with different values stops the run (both lines are
    named); a repeated identical line is ignored.
    """
    mapping, first_line = {}, {}
    for line_no, key, value in read_two_columns(path, option, what, skip_first_line=skip_first_line):
        if key in mapping:
            if mapping[key] != value:
                raise InputError(
                    f"{option}: {path}: {key_name} '{key}' has {value_name} '{mapping[key]}' on line "
                    f"{first_line[key]} and '{value}' on line {line_no}"
                )
            continue
        mapping[key] = value
        first_line[key] = line_no
    return mapping


def check_matrix_columns(path: str, sep: str, option: str = "--heatmap_matrix") -> None:
    """Every row of a delimited matrix has as many fields as the header (or one more: unnamed index column).

    Blank lines are ignored. A row with another number of fields stops the run
    (file and line named); pandas would fill short rows with missing values and
    stop with a traceback on long rows.
    """
    check_readable_file(path, option)
    name = "tab" if sep == "\t" else repr(sep)
    expected = None
    with open(path, "r", encoding="utf-8-sig", errors="replace") as handle:
        for line_no, raw in enumerate(handle, 1):
            line = raw.rstrip("\r\n")
            if not line.strip():
                continue
            count = len(line.split(sep))
            if expected is None:
                header = count
                expected = (header, header + 1)
                continue
            if count not in expected:
                raise InputError(
                    f"{option}: {path}, line {line_no}: {count} {name}-separated fields, but the header has "
                    f"{header}; every row needs the gene ID and one value per column"
                )
            expected = (count,)


def check_heatmap_matrix(df, path: str, option: str = "--heatmap_matrix") -> None:
    """A heat-map matrix needs data rows and one row per gene (row index = gene ID)."""
    if df is None or len(df.index) == 0:
        raise InputError(f"{option}: {path} has no data rows (genes as rows, first column = gene ID)")
    duplicated = df.index[df.index.duplicated()]
    if len(duplicated):
        gene = duplicated[0]
        rows = [i + 2 for i, name in enumerate(df.index) if name == gene]  # line 1 is the header
        raise InputError(
            f"{option}: {path}: gene '{gene}' has more than one row (lines {', '.join(map(str, rows[:5]))}); "
            f"{len(set(duplicated))} gene(s) are repeated. Give each gene one row."
        )


GENE_CATEGORY_HEADER_KEYS = {"gene", "geneid", "gene_id", "id"}


def read_gene_categories(path: str, option: str = "--gene_categories") -> tuple[dict[str, str], str | None]:
    """Gene to category map of one ``--gene_categories`` file and its optional header label.

    The first line is a header when its first column is gene / geneid / gene_id /
    id (any case) and it has a second column; that column is the layer title.
    Every other line must hold exactly two non-empty columns, and a gene listed
    twice must have the same category.
    """
    check_readable_file(path, option)
    with open(path, "r", encoding="utf-8-sig", errors="replace") as handle:
        first_line = handle.readline().rstrip("\r\n").strip()
    first_fields = split_columns(first_line)
    has_header = len(first_fields) >= 2 and first_fields[0].strip().lower() in GENE_CATEGORY_HEADER_KEYS
    mapping = read_two_column_map(path, option, "gene_id<TAB>category", "gene", "category",
                                  skip_first_line=has_header)
    return mapping, (first_fields[1].strip() if has_header else None)


def read_name_list(path: str, option: str, what: str) -> list[str]:
    """Names listed one per line (blank lines and lines starting with ``#`` are ignored).

    A name may contain spaces; a line with a tab holds more than one column and
    stops the run (file and line are named), and so does a list without names.
    """
    check_readable_file(path, option)
    names = []
    with open(path, "r", encoding="utf-8-sig", errors="replace") as handle:
        for line_no, raw in enumerate(handle, 1):
            line = raw.rstrip("\r\n")
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            fields = [f.strip() for f in line.split("\t") if f.strip()]
            if len(fields) != 1:
                raise InputError(
                    f"{option}: {path}, line {line_no}: expected one {what} per line, found "
                    f"{len(fields)} tab-separated columns: {line[:80]!r}"
                )
            names.append(fields[0])
    if not names:
        raise InputError(f"{option}: no {what} listed in {path}")
    return names


def read_gene_to_lineage(path: str, option: str = "--input_taxa") -> dict[str, str]:
    """Gene to lineage (taxon label) map for OrthoFilter_Mono.

    Every listed gene needs a non-empty label to avoid treating missing
    values as a shared lineage.
    Genes that are not listed at all stay unlabeled.
    """
    check_readable_file(path, option)
    mapping, first_line, empty = {}, {}, []
    with open(path, "r", encoding="utf-8-sig", errors="replace") as handle:
        for line_no, raw in enumerate(handle, 1):
            line = raw.rstrip("\r\n")
            if not line.strip():
                continue
            fields = split_columns(line)
            if len(fields) > 2:
                raise column_count_error(option, path, line_no, line, "gene_id<TAB>lineage", fields)
            gene = fields[0]
            label = fields[1] if len(fields) > 1 else ""
            if not label:
                empty.append((line_no, gene))
                continue
            if gene in mapping and mapping[gene] != label:
                raise InputError(
                    f"{option}: {path}: gene '{gene}' has lineage '{mapping[gene]}' on line "
                    f"{first_line[gene]} and '{label}' on line {line_no}"
                )
            mapping.setdefault(gene, label)
            first_line.setdefault(gene, line_no)
    if empty:
        shown = ", ".join(f"line {n} ({g})" for n, g in empty[:5])
        more = f" and {len(empty) - 5} more" if len(empty) > 5 else ""
        raise InputError(
            f"{option}: {path}: {len(empty)} gene(s) have an empty lineage label: {shown}{more}. "
            "Give each gene a label, or delete its line to leave the gene unlabeled."
        )
    if not mapping:
        raise InputError(f"{option}: {path} has no entries (gene_id<TAB>lineage)")
    return mapping


def read_gene_lengths(path: str, option: str = "--input_gene_length") -> dict[str, float]:
    """Gene to length map; lengths must be numbers.

    Every line holds exactly two non-empty columns; a gene listed twice must
    have the same length (``read_two_columns``; file and line are named).
    """
    lengths, first_line = {}, {}
    for line_no, gene, value in read_two_columns(path, option, "gene_id<TAB>gene_length"):
        try:
            length = float(value)
        except ValueError:
            raise InputError(
                f"{option}: {path}, line {line_no}: length of gene '{gene}' is not a number: {value!r}"
            ) from None
        if gene in lengths and lengths[gene] != length:
            raise InputError(
                f"{option}: {path}: gene '{gene}' has length {lengths[gene]:g} on line {first_line[gene]} "
                f"and {length:g} on line {line_no}"
            )
        lengths.setdefault(gene, length)
        first_line.setdefault(gene, line_no)
    return lengths


def check_figure_ids(names, directory) -> None:
    """Reject unsafe or colliding file names before any rendering starts."""
    import tempfile
    import unicodedata

    seen = {}
    for name in names:
        if not name or name in (".", "..") or any(c in name for c in ("/", "\\", "\x00")):
            raise InputError(f"Unsafe figure ID {name!r}")
        key = unicodedata.normalize("NFC", name).casefold()
        other = seen.get(key)
        if other is None:
            seen[key] = name
            continue
        if other != name:
            # Only probe ambiguous pairs, on the actual output filesystem.
            parent = os.path.abspath(directory or ".")
            while not os.path.isdir(parent):
                parent = os.path.dirname(parent)
            with tempfile.TemporaryDirectory(dir=parent) as tmp:
                with open(os.path.join(tmp, other + ".png"), "xb"):
                    pass
                if os.path.lexists(os.path.join(tmp, name + ".png")):
                    raise InputError(f"Figure IDs {other!r} and {name!r} have colliding output names")
        else:
            raise InputError(f"Duplicate figure ID {name!r}")


def check_unique_ids(entries, path: str, option: str, what: str) -> None:
    """Each key may be listed once; the error names both lines."""
    first_line = {}
    for line_no, key, _ in entries:
        if key in first_line:
            raise InputError(
                f"{option}: {path}: {what} '{key}' is listed on line {first_line[key]} and again "
                f"on line {line_no}; each {what} must appear once"
            )
        first_line[key] = line_no


def read_gene_to_species(path: str, option: str = "--input_imap", warn_repeats: bool = True) -> dict[str, str]:
    """Gene to species map; a gene mapped to two species is an error.

    Used by the checks before a run and by every command (``gene_id_transfer``), so
    both see the same names: fields are stripped (``g1<TAB>A `` is species ``A``).
    """
    entries = read_two_columns(path, option, "gene_id<TAB>species_name")
    # For unique IDs, insertion order and values are exactly the input order.
    # Re-scan duplicate rows to retain the original warnings and line numbers.
    mapping = {gene: species for _, gene, species in entries}
    if len(mapping) == len(entries):
        return mapping
    mapping, first_line, repeated = {}, {}, 0
    for line_no, gene, species in entries:
        if gene in mapping:
            if mapping[gene] != species:
                raise InputError(
                    f"{option}: {path}: gene '{gene}' is mapped to species '{mapping[gene]}' on line "
                    f"{first_line[gene]} and to '{species}' on line {line_no}"
                )
            repeated += 1
            continue
        mapping[gene] = species
        first_line[gene] = line_no
    if repeated and warn_repeats:
        logger.warning("%s: %s repeats %d gene line(s) with the same species; repeats are ignored.",
                       option, path, repeated)
    return mapping


# ----------------------------------------------------------------------
# Species tree
# ----------------------------------------------------------------------


def _short_leaf_list(node, limit: int = 6) -> str:
    names = sorted(node.get_leaf_names())
    shown = ", ".join(names[:limit])
    return shown if len(names) <= limit else f"{shown}, ... ({len(names)} species)"


def _parse_newick(path_or_string: str):
    """Parse with the same format fallback as ``phylotracer.read_tree``, without logging."""
    try:
        return Tree(path_or_string, format=0)
    except Exception:
        return Tree(path_or_string, format=1)


def load_species_tree(path: str, option: str = "--input_sps_tree"):
    """Read a species tree, turning any parser failure into ``InputError``."""
    check_readable_file(path, option)
    try:
        return _parse_newick(path)
    except Exception as exc:  # ete3 raises several exception types
        raise InputError(
            f"{option}: cannot parse {path} as a Newick tree ({describe_exception(exc)})"
        ) from exc


_RESERVED_SPECIES_NAME = re.compile(r"^S\d+$")


def check_species_names_not_reserved(tree, path: str, command: str) -> None:
    """Refuse species named ``S<number>`` for commands that number the species tree.

    Not called for Phylo_Rooter: it renames species to vouchers and uses only leaf names of
    the species tree, never node numbers.

    These commands name the internal nodes of the species tree ``S0``, ``S1``, ...
    and look nodes up by name, so a species called ``S3`` is confused with an
    internal node: GD_Detector failed with 'Node not found' and GD_Loss_Tracker
    silently lost GD events.
    """
    clashes = sorted((n for n in tree.get_leaf_names() if _RESERVED_SPECIES_NAME.match(n)),
                     key=lambda n: int(n[1:]))
    if clashes:
        raise InputError(
            f"--input_sps_tree: {path}: species named {', '.join(clashes[:10])}"
            f"{' ...' if len(clashes) > 10 else ''} have the form S<number>, which {command} uses "
            "for the internal nodes of the species tree. Rename these species (in the species "
            "tree and in --input_imap) and run again."
        )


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


# ----------------------------------------------------------------------
# Gene trees
# ----------------------------------------------------------------------


# Characters that ete3 replaces by "_" when it writes a leaf name (ete3.parser.newick
# _ILEGAL_NEWICK_CHARS). Of these only "=" (and "[", "]" outside a comment) survive reading;
# "A=1" was written as "A_1", so a tree holding A=1 and A_1 got two leaves A_1 in the output
# trees of OrthoFilter_LB / Ortho_Retriever.
NEWICK_REWRITTEN_CHARS = ":;(),[]=\t\n\r"


def rewritten_characters(name: str) -> str:
    """The characters of ``name`` that ete3 would write as ``_`` (empty if none)."""
    return "".join(sorted({c for c in name if c in NEWICK_REWRITTEN_CHARS}))


@dataclass
class TreeProblem:
    """Why one gene tree cannot be used; ``unmapped_genes`` lists genes missing from the map."""

    category: str
    reason: str
    unmapped_genes: tuple = ()
    genes_without_length: tuple = ()
    rewritten_names: tuple = ()


# Tree_Comparator compares rooted clusters with --metric species_rf (always) and
# with --metric mulrf --rooted. A gene tree whose root has more than two children
# has no unique root placement for these metrics.
UNROOTED_FOR_ROOTED_COMPARISON = (
    "the root has {n} children (unrooted tree), but --metric {metric} compares rooted clusters, so the "
    "result would depend on how the tree is written; root the tree first (e.g. PhyloTracer Phylo_Rooter)"
)

# OrthoFilter_LB (root-to-tip ratios) and OrthoFilter_Mono (sister and aunt subtrees)
# measure from the root. Hybrid_Tracer also uses the root to identify
# daughter clades and the outgroup. Skip unrooted trees for these commands.
COMMANDS_NEEDING_ROOTED_GENE_TREES = {
    "OrthoFilter_LB": "root-to-tip distances (RRBR, SRBR)",
    "OrthoFilter_Mono": "sister and aunt subtrees",
    "Hybrid_Tracer": "target copies and their direct sister clades",
    # an unrooted tree had its root polytomy resolved arbitrarily
    "HaploFinder": "duplication and speciation nodes",
}


def skip_if_unrooted(tree, tree_id, tree_path, command) -> bool:
    """Record ``unrooted_gene_tree`` and return True when the root has more than two children."""
    if len(tree.children) <= 2:
        return False
    record_skipped_tree(
        tree_id, tree_path, command,
        f"the root has {len(tree.children)} children (unrooted tree), but {command} uses "
        f"{COMMANDS_NEEDING_ROOTED_GENE_TREES[command]} measured from the root, so the result would depend "
        "on how the tree is written; root the tree first (e.g. PhyloTracer Phylo_Rooter)",
        category="unrooted_gene_tree",
    )
    return True

# Commands whose duplications are called only at bifurcating gene-tree nodes.
COMMANDS_CALLING_GDS = ("GD_Detector", "GD_Loss_Tracker")


def note_tree_values(tree, gene_to_species=None) -> dict:
    """Counts of accepted values that may change a result; ``preflight`` warns once per run.

    * ``negative_branch_length``: branches shorter than 0 (used as given by every command
      that reads branch lengths).
    * ``support_above_100``: internal nodes with a support above 100.
    * ``support_negative``: internal nodes with a support below zero.
    * ``support_mixed_scale``: in a tree on the 0-100 scale (a support above 1), internal
      nodes with a support strictly between 0 and 1. The scale is decided once per tree
      (``phylotracer.infer_support_scale``), so 0.9 is read as 0.9 %, not 90 %.
    * ``polytomy_duplicated_species`` (only with ``gene_to_species``): non-root nodes with more
      than two children in which one species occurs in two or more child subtrees. Every
      binary resolution has a duplication there, but GDs are called at bifurcating nodes only.

    The root is left out (ete3 gives it length 0 and support 1.0).
    """
    internal = [node for node in tree.traverse() if not node.is_leaf() and not node.is_root()]
    supports = [node.support for node in internal]
    notes = {
        "negative_branch_length": sum(1 for node in tree.traverse() if not node.is_root() and node.dist < 0),
        "support_above_100": sum(1 for value in supports if value > 100),
        "support_negative": sum(1 for value in supports if value < 0),
        "support_mixed_scale": (sum(1 for value in supports if 0 < value < 1)
                                if any(value > 1 for value in supports) else 0),
    }
    if gene_to_species is not None:
        polytomies = 0
        for node in internal:
            if len(node.children) <= 2:
                continue
            seen = set()
            for child in node.children:
                species = {gene_to_species[name] for name in child.get_leaf_names()}
                if species & seen:
                    polytomies += 1
                    break
                seen |= species
        notes["polytomy_duplicated_species"] = polytomies
    return notes


# preflight warnings, one per run: (key, text). {n_trees}, {n_items}, {examples} are filled in.
TREE_VALUE_WARNINGS = (
    ("negative_branch_length",
     "{n_trees} gene tree(s) have {n_items} branch(es) with a negative length (e.g. {examples}); they are "
     "used as given (root-to-tip distances, rooting scores, midpoint roots). Set them to 0 or re-infer "
     "the trees."),
    ("support_above_100",
     "{n_trees} gene tree(s) have {n_items} support value(s) above 100 (e.g. {examples}); supports are "
     "read on a 0-100 scale, so these pass every cutoff, and PhyloSupport_Scaler scales them as given "
     "(150 -> 1.5). Check the internal labels."),
    ("support_negative",
     "{n_trees} gene tree(s) have {n_items} negative support value(s) (e.g. {examples}); they fail every "
     "cutoff, and PhyloSupport_Scaler scales them as given (-5 -> -0.05). Check the internal labels."),
    ("support_mixed_scale",
     "{n_trees} gene tree(s) on the 0-100 support scale also hold {n_items} value(s) between 0 and 1 "
     "(e.g. {examples}); the scale is decided once per tree, so such a value is read as a percentage "
     "(0.9 = 0.9 %, below usual cutoffs). Put all supports of a tree on one scale "
     "(e.g. PhyloTracer PhyloSupport_Scaler)."),
    ("polytomy_duplicated_species",
     "{n_trees} gene tree(s) have {n_items} polytomous node(s) in which one species occurs in two or more "
     "child subtrees (e.g. {examples}); every binary resolution of such a node has a duplication, but GDs "
     "are called only at bifurcating nodes, so possible GDs inside these polytomies are not reported."),
)


def orthology_root_problem(tree):
    """Check the effective root without mutating the tree during preflight."""
    while len(tree.children) == 1:
        tree = tree.children[0]
    # A single gene is handled separately as a skipped family.
    if len(tree.children) > 2:
        return TreeProblem("unrooted_gene_tree", f"the root has {len(tree.children)} children")
    return None


def inspect_gene_tree(tree_path, gene_to_species=None, imap_path=None,
                      species_tree_species=None, species_tree_path=None,
                      rooted_metric=None, gene_lengths=None, notes=None, count_polytomies=False,
                      require_binary_root=False, check_orthology_root=False):
    """Return a :class:`TreeProblem` for a gene tree that cannot be used, or ``None``.

    ``rooted_metric``: name of a Tree_Comparator metric that needs a rooted tree
    (a root with more than two children is then ``unrooted_gene_tree``).
    ``gene_lengths``: genes of the tree missing from it are returned in
    ``genes_without_length`` (category ``missing_gene_length``; the run is stopped).
    ``notes``: a dict updated with :func:`note_tree_values` of a usable tree (the
    polytomy count only with ``count_polytomies`` and a gene to species map).
    """
    if not os.path.exists(tree_path):
        return TreeProblem("tree_file_missing", f"tree file not found: {tree_path}")
    if not os.path.isfile(tree_path):
        return TreeProblem("tree_file_missing", f"not a regular file: {tree_path}")
    if os.path.getsize(tree_path) == 0:
        return TreeProblem("tree_file_empty", "tree file is empty")
    try:
        tree = _parse_newick(tree_path)
    except Exception as exc:
        return TreeProblem("not_newick", f"cannot be parsed as a Newick tree ({describe_exception(exc)})")
    if require_binary_root and len(tree.children) != 2:
        return TreeProblem("unrooted_gene_tree", f"the root has {len(tree.children)} children")
    if check_orthology_root:
        problem = orthology_root_problem(tree)
        if problem:
            return problem
    names = tree.get_leaf_names()
    if not names or any(not name for name in names):
        return TreeProblem("unnamed_leaf", "tree has leaves without a name")
    if len(set(names)) != len(names):
        seen, repeated = set(), None
        for name in names:
            if name in seen:
                repeated = name
                break
            seen.add(name)
        return TreeProblem("duplicate_gene", f"gene '{repeated}' is a leaf more than once")
    rewritten = tuple(name for name in names if rewritten_characters(name))
    if rewritten:
        return TreeProblem("rewritten_gene_name", f"gene names with characters ete3 rewrites: {rewritten[0]}",
                           rewritten_names=rewritten)
    if gene_to_species is not None:
        missing = [name for name in names if name not in gene_to_species]
        if missing:
            return TreeProblem(
                "unmapped_gene",
                f"{len(missing)} of {len(names)} genes are not in --input_imap {imap_path} "
                f"(e.g. {missing[0]})",
                tuple(missing),
            )
        if species_tree_species is not None:
            for name in names:
                species = gene_to_species[name]
                if species not in species_tree_species:
                    return TreeProblem(
                        "species_not_in_species_tree",
                        f"species '{species}' (gene {name}) is not in the species tree "
                        f"{species_tree_path}",
                    )
    if rooted_metric is not None and len(tree.children) > 2:
        return TreeProblem(
            "unrooted_gene_tree",
            UNROOTED_FOR_ROOTED_COMPARISON.format(n=len(tree.children), metric=rooted_metric),
        )
    if notes is not None:
        notes.update(note_tree_values(tree, gene_to_species if count_polytomies else None))
    if gene_lengths is not None:
        without = tuple(name for name in names if name not in gene_lengths)
        if without:
            return TreeProblem(
                "missing_gene_length",
                f"{len(without)} of {len(names)} genes are not in --input_gene_length (e.g. {without[0]})",
                genes_without_length=without,
            )
    return None


def find_gene_tree_problem(tree_path, gene_to_species=None, imap_path=None,
                           species_tree_species=None, species_tree_path=None):
    """Return the reason one gene tree cannot be used, or ``None``."""
    problem = inspect_gene_tree(tree_path, gene_to_species, imap_path, species_tree_species, species_tree_path)
    return None if problem is None else problem.reason


def _write_unmapped_gene_list(unmapped) -> str | None:
    """Write ``tree_id, tree_path, gene`` rows to a new file in the temporary directory."""
    try:
        handle, path = tempfile.mkstemp(prefix="phylotracer_unmapped_genes_", suffix=".tsv")
        with os.fdopen(handle, "w", encoding="utf-8") as out:
            out.write("tree_id\ttree_path\tgene\n")
            for _, tree_id, tree_path, genes in unmapped:
                for gene in genes:
                    out.write(f"{tree_id}\t{tree_path}\t{gene}\n")
        return path
    except OSError as exc:
        logger.warning("Could not write the list of unmapped genes to a file: %s", exc)
        return None


def unmapped_genes_error(unmapped, n_trees_listed: int, imap_path: str, gf_list_user: str) -> InputError:
    """The error for trees with genes that are not in the map; the full list goes to a file.

    ``unmapped`` holds ``(line_number, tree_id, tree_path, genes)`` per tree.
    """
    genes = []
    seen = set()
    for _, _, _, tree_genes in unmapped:
        for gene in tree_genes:
            if gene not in seen:
                seen.add(gene)
                genes.append(gene)
    shown_trees = ", ".join(
        f"{tree_id} ({len(tree_genes)}: {', '.join(tree_genes[:3])}{', ...' if len(tree_genes) > 3 else ''})"
        for _, tree_id, _, tree_genes in unmapped[:UNMAPPED_SHOWN]
    )
    more_trees = f", and {len(unmapped) - UNMAPPED_SHOWN} more" if len(unmapped) > UNMAPPED_SHOWN else ""
    shown_genes = ", ".join(genes[:UNMAPPED_SHOWN])
    more_genes = f", and {len(genes) - UNMAPPED_SHOWN} more" if len(genes) > UNMAPPED_SHOWN else ""
    list_path = _write_unmapped_gene_list(unmapped)
    if list_path is None:
        # no file: the full list goes to stderr
        sys.stderr.write("tree_id\ttree_path\tgene\n")
        for _, tree_id, tree_path, tree_genes in unmapped:
            for gene in tree_genes:
                sys.stderr.write(f"{tree_id}\t{tree_path}\t{gene}\n")
        where = "the full list (tree_id, tree_path, gene) was printed above"
    else:
        where = f"full list (tree_id, tree_path, gene): {list_path}"
    return InputError(
        f"--input_imap: {len(unmapped)} of {n_trees_listed} gene trees in {gf_list_user} contain "
        f"{len(genes)} gene(s) that are not in the gene-to-species map {imap_path}. "
        "PhyloTracer does not guess a species from a gene name, and nothing was written.\n"
        f"  trees (first {UNMAPPED_SHOWN}; genes per tree): {shown_trees}{more_trees}\n"
        f"  genes (first {UNMAPPED_SHOWN}): {shown_genes}{more_genes}\n"
        f"  {where}\n"
        f"Add the genes to the map, or run again with {SKIP_UNMAPPED_OPTION} to skip these trees "
        "(they are then listed in skipped_trees.tsv)."
    )


def check_species_tree_for_comparison(species_tree, species_tree_path, args, gene_to_species, imap_path) -> None:
    """Tree_Comparator --mode 2: the species tree must be rooted for rooted distances,
    and species of the map that are not in it are named.

    A root with more than two children is an unrooted tree (ASTRAL writes species trees this
    way); read as rooted, ``(((A,B),C),D,E)`` gave species_rf 1 to a gene tree that agrees with
    it. ``--metric mulrf`` without ``--rooted`` compares unrooted splits and accepts it.
    Polytomies below the root are allowed (RF to a non-binary tree is defined).
    """
    metric = getattr(args, "metric", "species_rf") or "species_rf"
    rooted = metric == "species_rf" or bool(getattr(args, "rooted", False))
    n_root = len(species_tree.children)
    if rooted and n_root > 2:
        raise InputError(
            f"--input_sps_tree: {species_tree_path}: the root has {n_root} children (an unrooted species tree), "
            f"but --metric {metric}{' --rooted' if metric != 'species_rf' else ''} compares rooted clusters, so "
            "the distances would depend on where the file puts the root. Root the species tree (e.g. on the "
            "outgroup) and run again, or use --metric mulrf without --rooted (unrooted splits)."
        )
    if gene_to_species is None:
        return
    absent = sorted(set(gene_to_species.values()) - set(species_tree.get_leaf_names()))
    if absent:
        logger.warning(
            "%d species in --input_imap %s are not leaves of the species tree %s: %s%s. Tree_Comparator "
            "--mode 2 compares each gene tree on the species it shares with the species tree, so genes "
            "of these species are left out (see column shared_species_count). Species names must match exactly.",
            len(absent), imap_path, species_tree_path, ", ".join(absent[:UNMAPPED_SHOWN]),
            f", and {len(absent) - UNMAPPED_SHOWN} more" if len(absent) > UNMAPPED_SHOWN else "",
        )


def warn_tree_values(observed) -> None:
    """One warning per kind of value counted by :func:`note_tree_values` (``observed``:
    key -> list of ``(tree_id, count)`` of the trees that hold it)."""
    for key, text in TREE_VALUE_WARNINGS:
        trees = observed.get(key)
        if not trees:
            continue
        examples = ", ".join(f"{tree_id} ({count})" for tree_id, count in trees[:5])
        logger.warning(text.format(n_trees=len(trees), n_items=sum(count for _, count in trees),
                                   examples=examples + (", ..." if len(trees) > 5 else "")))


@dataclass
class PreflightReport:
    """What the pre-flight step found; used for the end-of-run summary."""

    n_trees_listed: int = 0
    n_trees_skipped: int = 0
    n_trees_unmapped: int = 0
    n_genes_unmapped: int = 0
    gf_list: str | None = None
    notes: list = field(default_factory=list)


def _read_tree_list(path: str, shown_path: str):
    """Entries of a gene tree list; errors name ``shown_path`` (the user's file)."""
    try:
        return read_two_columns(
            path, "--input_GF_list", "GF_ID<TAB>gene_tree_path", path_column=True, skip_comments=True,
        )
    except InputError as exc:
        raise InputError(str(exc).replace(path, shown_path)) from None


def _rewrite_tree_list(path: str, entries) -> None:
    with open(path, "w", encoding="utf-8") as handle:
        for _, key, value in entries:
            handle.write(f"{key}\t{value}\n")


def preflight(args) -> PreflightReport:
    """Checks that run before a command starts.

    Raises ``InputError`` for a problem in a shared file. Gene trees that cannot
    be used are recorded as skipped and removed from the (temporary, absolute
    path) tree list in ``args.input_GF_list``, so the command never sees them.
    ``args.input_GF_list_user`` holds the list as the user gave it and is used in
    messages; line numbers are the same in both files.
    """
    report = PreflightReport()
    command = getattr(args, "command", None)

    # gene to species map
    imap_path = getattr(args, "input_imap", None)
    gene_to_species = read_gene_to_species(imap_path) if imap_path else None

    # species tree
    species_tree_path = getattr(args, "input_sps_tree", None)
    reconciles = command in COMMANDS_REQUIRING_BIFURCATING_SPECIES_TREE
    species_tree_species = None
    if species_tree_path:
        needs_bifurcating = reconciles
        if command == "HaploFinder" and getattr(args, "reference_panel", None):
            # The panel uses species membership, never reconciles onto internal species nodes.
            needs_bifurcating = False
        if command == "Tree_Visualizer" and not getattr(args, "visual_gd", False):
            # without --visual_gd the species tree is only used to place families on it
            needs_bifurcating = False
        species_tree = load_species_tree(species_tree_path)
        check_species_tree(species_tree, species_tree_path, command, require_bifurcating=needs_bifurcating)
        if gene_to_species is not None:
            # warning only: a species without genes is accepted (it may be absent from every family)
            without_genes = sorted(set(species_tree.get_leaf_names()) - set(gene_to_species.values()))
            if without_genes:
                logger.warning(
                    "%d species of the species tree %s are not in --input_imap %s (e.g. %s); no gene is "
                    "assigned to them in this run. Check that the map is complete and that species names "
                    "match exactly.",
                    len(without_genes), species_tree_path, imap_path, ", ".join(without_genes[:5]),
                )
        if reconciles and command != "Phylo_Rooter":  # the rooter does not number the species tree
            check_species_names_not_reserved(species_tree, species_tree_path, command)
        if needs_bifurcating and gene_to_species is not None:
            species_tree_species = set(species_tree.get_leaf_names())
            imap_species = set(gene_to_species.values())
            absent = sorted(imap_species - species_tree_species)
            if len(absent) == len(imap_species):
                raise InputError(
                    f"--input_sps_tree: none of the {len(imap_species)} species in --input_imap {imap_path} "
                    f"(e.g. {absent[0]}) is a leaf of {species_tree_path} "
                    f"(e.g. {sorted(species_tree_species)[0]}); species names must match exactly"
                )
            tolerated = command in COMMANDS_TOLERATING_SPECIES_OUTSIDE_TREE
            if absent:
                logger.warning(
                    "%d species in --input_imap %s are not in the species tree %s (e.g. %s); %s",
                    len(absent), imap_path, species_tree_path, ", ".join(absent[:5]),
                    f"{command} places them at an unknown position of the species tree."
                    if tolerated else "gene trees that contain them are skipped.",
                )
            if tolerated:
                species_tree_species = None
        if command == "Tree_Comparator" and str(getattr(args, "mode", "")) == "2":
            check_species_tree_for_comparison(species_tree, species_tree_path, args, gene_to_species, imap_path)

    # alignment list (Hybrid_Tracer): only the list itself is checked here; a
    # family without an alignment is handled by the module (its GDs are skipped)
    seq_list = getattr(args, "input_Seq_GF_list", None)
    seq_entries = []
    if seq_list:
        seq_list_user = getattr(args, "input_Seq_GF_list_user", None) or seq_list
        seq_entries = read_two_columns(
            seq_list_user, "--input_Seq_GF_list", "GF_ID<TAB>alignment_path", path_column=True,
        )
        check_unique_ids(seq_entries, seq_list_user, "--input_Seq_GF_list", "family ID")

    # gene tree list
    gf_list = getattr(args, "input_GF_list", None)
    if gf_list:
        gf_list_user = getattr(args, "input_GF_list_user", None) or gf_list
        report.gf_list = gf_list_user
        # read from the temporary copy (absolute tree paths, same line numbers),
        # report with the name of the user's file
        entries = _read_tree_list(gf_list, gf_list_user)
        for line, family, _ in entries:
            if family in (".", "..") or any(c in family for c in ("/", "\\", "\x00")):
                raise InputError(f"{gf_list_user}, line {line}: unsafe family ID {family!r}")
        check_unique_ids(entries, gf_list_user, "--input_GF_list", "family ID")
        if command == "Tree_Visualizer" or (command in ("OrthoFilter_LB", "OrthoFilter_Mono") and getattr(args, "visual", False)):
            names = [family for _, family, _ in entries]
            if command == "Tree_Visualizer" and getattr(args, "gene_categories", None) and species_tree_path:
                names.append("genefamily_map2_sptree")
            check_figure_ids(names, getattr(args, "output_dir", None))
        report.n_trees_listed = len(entries)
        skip_unmapped = bool(getattr(args, "skip_trees_with_unmapped_genes", False))
        rooted_metric = None
        if command == "Tree_Comparator":
            metric = getattr(args, "metric", "species_rf") or "species_rf"
            if metric == "species_rf" or getattr(args, "rooted", False):
                rooted_metric = metric
        length_path = getattr(args, "input_gene_length", None) if command == "Ortho_Retriever" else None
        gene_lengths = read_gene_lengths(length_path) if length_path else None
        kept, unmapped, without_length, rewritten = [], [], {}, []
        unresolved_roots = []
        observed = {}
        for line_no, tree_id, tree_path in entries:
            notes = {}
            problem = inspect_gene_tree(
                tree_path,
                gene_to_species=gene_to_species,
                imap_path=imap_path,
                species_tree_species=species_tree_species,
                species_tree_path=species_tree_path,
                rooted_metric=rooted_metric,
                gene_lengths=gene_lengths,
                notes=notes,
                count_polytomies=command in COMMANDS_CALLING_GDS,
                require_binary_root=command == "GD_Loss_Tracker",
                check_orthology_root=command == "Ortho_Retriever",
            )
            if command == "Ortho_Retriever" and problem and problem.category == "unrooted_gene_tree":
                unresolved_roots.append(f"line {line_no}, family {tree_id} ({tree_path}): {problem.reason}")
                continue
            if command == "GD_Loss_Tracker" and problem and problem.category == "unrooted_gene_tree":
                raise InputError(
                    f"GD_Loss_Tracker requires rooted gene trees with exactly two children at the root. "
                    f"--input_GF_list {gf_list_user}, line {line_no}, family {tree_id} ({tree_path}): "
                    f"{problem.reason}. Check the root and supply a rooted gene tree, e.g. from Phylo_Rooter."
                )
            if problem is not None and problem.genes_without_length:
                without_length.update(dict.fromkeys(problem.genes_without_length))
                problem = None
            if problem is not None and problem.rewritten_names:
                rewritten.append((tree_id, problem.rewritten_names))
                continue  # the run is stopped below, after every tree was checked
            if problem is None:
                kept.append((line_no, tree_id, tree_path))
                for key, count in notes.items():
                    if count:
                        observed.setdefault(key, []).append((tree_id, count))
                continue
            if problem.unmapped_genes:
                unmapped.append((line_no, tree_id, tree_path, problem.unmapped_genes))
                if not skip_unmapped:
                    continue  # the run is stopped below, after every tree was checked
            record_skipped_tree(
                tree_id, tree_path, PREFLIGHT_STAGE,
                f"{problem.reason} [{gf_list_user}, line {line_no}]",
                category=problem.category,
            )
        if unresolved_roots:
            raise InputError(
                "Ortho_Retriever requires rooted gene trees with exactly two children at the root. "
                f"Check {len(unresolved_roots)} tree(s) in --input_GF_list {gf_list_user}:\n"
                + "\n".join(unresolved_roots)
                + "\nRoot the gene trees first, for example with Phylo_Rooter, then supply the rooted files."
            )
        if rewritten:
            names = [name for _, tree_names in rewritten for name in tree_names]
            chars = rewritten_characters("".join(names))
            shown = ", ".join(f"{tree_id} ({', '.join(tree_names[:3])}{', ...' if len(tree_names) > 3 else ''})"
                              for tree_id, tree_names in rewritten[:UNMAPPED_SHOWN])
            more = f", and {len(rewritten) - UNMAPPED_SHOWN} more" if len(rewritten) > UNMAPPED_SHOWN else ""
            raise InputError(
                f"--input_GF_list: {len(rewritten)} gene tree(s) in {gf_list_user} have gene names containing "
                f"{' '.join(repr(c) for c in chars)}: {shown}{more}. These characters are written as '_' in "
                "output trees (A=1 becomes A_1), so two genes could get the same name. Rename these genes "
                "(in the trees and in the maps) without any of "
                f"{' '.join(repr(c) for c in NEWICK_REWRITTEN_CHARS)}; nothing was written."
            )
        if unmapped and not skip_unmapped:
            raise unmapped_genes_error(unmapped, len(entries), imap_path, gf_list_user)
        if without_length:
            # a missing length used to count as 0 when two duplicated copies were compared
            names = list(without_length)
            more = f", and {len(names) - UNMAPPED_SHOWN} more" if len(names) > UNMAPPED_SHOWN else ""
            raise InputError(
                f"--input_gene_length: {len(names)} gene(s) of the gene trees in {gf_list_user} have no length "
                f"in {length_path}: {', '.join(names[:UNMAPPED_SHOWN])}{more}. Ortho_Retriever compares the "
                "mean length of duplicated copies; a missing length would count as 0. Add their lengths and "
                "run again; nothing was written."
            )
        warn_tree_values(observed)
        report.n_trees_unmapped = len(unmapped)
        report.n_genes_unmapped = len({gene for *_, genes in unmapped for gene in genes})
        if unmapped:
            logger.warning(
                "%s: %d of %d gene trees contain %d gene(s) that are not in --input_imap %s; "
                "these trees are SKIPPED and listed in skipped_trees.tsv. Results do not include them.",
                SKIP_UNMAPPED_OPTION, len(unmapped), len(entries), report.n_genes_unmapped, imap_path,
            )
        report.n_trees_skipped = len(entries) - len(kept)
        if getattr(args, "input_GF_list_user", None):
            # Only the temporary copy is rewritten, never the user's file. It
            # then holds exactly the usable trees, one clean line each.
            _rewrite_tree_list(gf_list, kept)
    return report
