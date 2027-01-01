"""
Gene duplication loss visualization for the PhyloTracer pipeline.

This module summarizes duplication retention and loss states (``P2_2``,
``P2_1``, ``P2_0``) from tracker tabular outputs and renders annotated
species trees with per-node pie charts, counts, and legends in PNG and SVG.
"""

from __future__ import annotations

import csv
import logging
import os
from collections import defaultdict

logger = logging.getLogger(__name__)

from phylotracer import is_internal_node, parse_loss_path

try:
    from ete3 import CircleFace, NodeStyle, PieChartFace, TextFace, TreeStyle
except ImportError:
    CircleFace = None
    NodeStyle = None
    PieChartFace = None
    TextFace = None
    TreeStyle = None


VALID_VISUALIZER_MODES = {"parsimony"}

STATE_ORDER = ("2_2", "2_1", "2_0")
STATE_LABELS = {
    "2_2": "P2_2",
    "2_1": "P2_1",
    "2_0": "P2_0",
}
STATE_LEGEND_TEXT = {
    "2_2": "P2_2 (2→2 retained)",
    "2_1": "P2_1 (2→1)",
    "2_0": "P2_0 (2→0)",
}
STATE_COLORS = {
    "2_2": "#2e8b57",
    "2_1": "#f28e2b",
    "2_0": "#d62728",
}


def _empty_state_slot() -> dict:
    return {"2_2": 0, "2_1": 0, "2_0": 0, "total": 0, "state_total": 0}


def normalize_visualizer_mode(mode, default="parsimony"):
    """Normalize one visualizer mode name.

    Formal output always uses ``parsimony`` semantics. Legacy ``accumulate``
    metadata is not rendered as a separate mode.
    """
    text = str(mode or "").strip().lower()
    if text in VALID_VISUALIZER_MODES:
        return text
    return default


def parse_path_count_summary(summary_str: str):
    """Parse one merged path-count summary field from tracker output."""
    if not summary_str or summary_str == "NA":
        return {"node_events": "NA", "types": "NA"}

    parts = [p.strip() for p in str(summary_str).split(";") if p.strip()]
    node_events = []
    types = []
    for part in parts:
        if ":" in part:
            node_name, loss_type = part.split(":", 1)
            node_name = node_name.strip()
            loss_type = loss_type.strip().replace("-", "_")
            if node_name and loss_type in {"2_0", "2_1", "1_0"}:
                node_events.append(f"{node_name}|{loss_type}")
                types.append(loss_type)
        else:
            loss_type = part.strip().replace("-", "_")
            if loss_type in {"2_0", "2_1", "1_0"}:
                types.append(loss_type)
    return {
        "node_events": ";".join(node_events) if node_events else "NA",
        "types": ";".join(types) if types else "NA",
    }


def identify_loss_detail(path_str: str):
    """Parse a loss path string and identify path-level loss transitions."""
    parsed_steps = parse_loss_path(path_str)

    if len(parsed_steps) < 2:
        return []

    losses = []
    for idx in range(1, len(parsed_steps)):
        prev_node, prev_copy = parsed_steps[idx - 1]
        curr_node, curr_copy = parsed_steps[idx]
        if curr_copy >= prev_copy:
            continue
        if prev_copy == 2 and curr_copy == 0:
            loss_type = "2_0"
        elif prev_copy == 2 and curr_copy == 1:
            loss_type = "2_1"
        elif prev_copy == 1 and curr_copy == 0:
            loss_type = "1_0"
        else:
            loss_type = "2_0" if (prev_copy - curr_copy) >= 2 else "2_1"
        losses.append((curr_node, loss_type))
    return losses


def parse_node_loss_events(node_events_str: str):
    """Parse node-aware loss events encoded as ``node|type;node|type``."""
    if not node_events_str or node_events_str == "NA":
        return []
    events = []
    for item in node_events_str.split(";"):
        item = item.strip()
        if not item or "|" not in item:
            continue
        node_name, loss_type = item.split("|", 1)
        node_name = node_name.strip()
        loss_type = loss_type.strip().replace("-", "_")
        if node_name and loss_type in {"2_0", "2_1", "1_0"}:
            events.append((node_name, loss_type))
    return events


def _read_summary_rows(filepath: str):
    delimiter = "," if str(filepath).lower().endswith(".csv") else "\t"
    with open(filepath, "r", newline="", encoding="utf-8-sig") as handle:
        reader = csv.reader(handle, delimiter=delimiter)
        header = next(reader, [])
        header_idx = {name: idx for idx, name in enumerate(header)}
        rows = []
        for cols in reader:
            if not cols:
                continue
            rows.append((cols, header_idx))
    return rows


def _find_col(idx: dict, *names: str):
    for name in names:
        if name in idx:
            return idx[name]
    return None


def find_node_summary_file(loss_result_file: str):
    """Return the tracker-generated node summary path next to ``gd_loss.csv``."""
    candidate = os.path.join(
        os.path.dirname(os.path.abspath(loss_result_file)),
        "gd_loss_node_summary.tsv",
    )
    return candidate if os.path.exists(candidate) else None


def find_loss_events_file(loss_result_file: str):
    """Return the tracker-generated ``gd_loss_events.tsv`` next to ``gd_loss.csv``."""
    candidate = os.path.join(
        os.path.dirname(os.path.abspath(loss_result_file)),
        "gd_loss_events.tsv",
    )
    return candidate if os.path.exists(candidate) else None


def load_loss_events_counts(events_file: str, requested_mode: str | None = None):
    """Rebuild node-loss counts (``2_1`` and ``2_0``) from ``gd_loss_events.tsv``.

    The events table holds copy-resolved loss events (terminal branches
    included), deduplicated by ``Tree ID + GD ID + Loss node + Loss type``.
    Retention counts (``2_2``) are not present in the events table and remain 0.
    Legacy ``1_0`` entries or ``accumulate`` rows trigger an explicit warning
    and ``1_0`` is never mapped onto ``2_2``.

    Returns
    -------
    tuple
        ``(counts, resolved_mode, used)`` where ``resolved_mode`` is always
        ``"parsimony"``.
    """
    with open(events_file, "r", newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fieldnames = set(reader.fieldnames or [])
        rows = list(reader)
    needed = {"Tree ID", "GD ID", "Count mode", "Loss node", "Loss type", "N affected species"}
    if not needed <= fieldnames or not rows:
        return {}, "parsimony", False

    saw_legacy_1_0 = False
    saw_legacy_accumulate = False
    counts = {}
    seen = set()
    for row in rows:
        raw_mode = str(row.get("Count mode", "")).strip().lower()
        if raw_mode == "accumulate":
            saw_legacy_accumulate = True
        node_name = str(row.get("Loss node", "")).strip()
        loss_type = str(row.get("Loss type", "")).strip().replace("-", "_")
        if not node_name:
            continue
        if loss_type == "1_0":
            saw_legacy_1_0 = True
            continue
        if loss_type not in {"2_1", "2_0"}:
            continue
        key = (row.get("Tree ID"), row.get("GD ID"), node_name, loss_type)
        if key in seen:
            continue
        seen.add(key)
        slot = counts.setdefault(node_name, _empty_state_slot())
        slot[loss_type] += 1
        slot["total"] += 1
        slot["state_total"] += 1

    if saw_legacy_1_0 or saw_legacy_accumulate:
        details = []
        if saw_legacy_1_0:
            details.append("contains legacy 1_0 events (ignored; never mapped to P2_2)")
        if saw_legacy_accumulate:
            details.append("contains legacy accumulate Count mode (rendered with parsimony semantics)")
        logger.warning(
            "GD_Loss_Visualizer: legacy gd_loss_events.tsv format detected in %s (%s).",
            events_file,
            "; ".join(details),
        )

    return counts, "parsimony", bool(counts)


def load_node_summary_counts(node_summary_file: str, requested_mode: str | None = None):
    """Load node state counts (``P2_2``, ``P2_1``, ``P2_0``) from ``gd_loss_node_summary.tsv``.

    New-format tables have header ``Node, Mode, GD event count, Node loss count,
    P2_2, P2_1, P2_0``. Legacy tables containing ``P1_0`` or ``C2_0/C2_1/C1_0``
    are accepted in compatibility mode with an explicit warning: ``P1_0`` /
    ``C1_0`` are ignored and never mapped to ``P2_2``, and ``P2_2`` is set to 0.

    Returns
    -------
    tuple
        ``(counts, resolved_mode, used)`` where ``counts`` maps each node name
        to ``{"2_2", "2_1", "2_0", "total", "state_total"}``.
    """
    with open(node_summary_file, "r", newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fieldnames = list(reader.fieldnames or [])
        rows = list(reader)

    if not fieldnames:
        return {}, "parsimony", False

    field_set = set(fieldnames)
    is_new_format = {"P2_2", "P2_1", "P2_0"} <= field_set
    is_legacy_parsimony = (not is_new_format) and ({"P2_0", "P2_1", "P1_0"} <= field_set)
    is_legacy_accumulate = (not is_new_format) and ({"C2_0", "C2_1", "C1_0"} <= field_set)

    if not (is_new_format or is_legacy_parsimony or is_legacy_accumulate):
        return {}, "parsimony", False

    if is_legacy_parsimony:
        logger.warning(
            "GD_Loss_Visualizer: legacy gd_loss_node_summary.tsv format detected in %s "
            "(columns P2_0/P2_1/P1_0 without P2_2). P1_0 is ignored and NOT mapped to P2_2; "
            "P2_2 is set to 0.",
            node_summary_file,
        )
    elif is_legacy_accumulate:
        logger.warning(
            "GD_Loss_Visualizer: legacy accumulate gd_loss_node_summary.tsv format detected in %s "
            "(columns C2_0/C2_1/C1_0). C1_0 and accumulate mode display are ignored (C1_0 is NOT "
            "mapped to P2_2); P2_2 is set to 0.",
            node_summary_file,
        )

    counts = {}
    for row in rows:
        raw_mode = str(row.get("Mode", "")).strip().lower()
        if is_new_format and raw_mode and raw_mode != "parsimony":
            continue
        node_name = str(row.get("Node", "")).strip()
        if not node_name:
            continue
        if is_new_format:
            c22 = int(row.get("P2_2", 0) or 0)
            c21 = int(row.get("P2_1", 0) or 0)
            c20 = int(row.get("P2_0", 0) or 0)
        elif is_legacy_parsimony:
            c22 = 0
            c21 = int(row.get("P2_1", 0) or 0)
            c20 = int(row.get("P2_0", 0) or 0)
        else:
            c22 = 0
            c21 = int(row.get("C2_1", 0) or 0)
            c20 = int(row.get("C2_0", 0) or 0)
        loss_total = c21 + c20
        state_total = c22 + c21 + c20
        counts[node_name] = {
            "2_2": c22,
            "2_1": c21,
            "2_0": c20,
            "total": loss_total,
            "state_total": state_total,
        }
    return counts, "parsimony", bool(counts)


def tree_has_numbered_internal_nodes(sptree) -> bool:
    """Return True when the species tree has S-numbered internal nodes."""
    return any(
        (not node.is_leaf()) and is_internal_node(str(node.name or ""))
        for node in sptree.traverse()
    )


def load_visualizer_species_tree(loss_result_file: str, species_tree_file: str):
    """Load the numbered species tree needed by GD_Loss_Visualizer.

    Tracker outputs use S-numbered internal nodes. If the user passes an
    unnumbered species tree, prefer the tracker-generated ``numed_sptree.nwk``
    from the same directory as ``gd_loss.csv`` so internal-node loss labels can
    be rendered.
    """
    from ete3 import Tree

    sptree = Tree(species_tree_file, format=1)
    if tree_has_numbered_internal_nodes(sptree):
        return sptree

    candidate = os.path.join(os.path.dirname(os.path.abspath(loss_result_file)), "numed_sptree.nwk")
    if os.path.exists(candidate):
        numbered_tree = Tree(candidate, format=1)
        if tree_has_numbered_internal_nodes(numbered_tree):
            logger.warning(
                "Input species tree has no S-numbered internal nodes; using tracker-generated numbered tree: %s",
                candidate,
            )
            return numbered_tree

    logger.warning(
        "Input species tree has no S-numbered internal nodes and no usable numed_sptree.nwk was found next to %s; "
        "internal-node GD-loss labels may be missing.",
        loss_result_file,
    )
    return sptree


def infer_visualizer_mode(filepath: str) -> str:
    """Return the active visualizer mode (always ``parsimony``)."""
    return "parsimony"


def get_event_stats(filepath: str):
    """Compute GD event counts and event-level 2_2/2_1/2_0 counts by GD node."""
    gd_birth_sets = defaultdict(set)
    best_event_type_by_level = defaultdict(dict)
    priority = {"2_2": 0, "2_1": 1, "2_0": 2}

    logger.info("Reading file: %s...", filepath)
    for cols, idx in _read_summary_rows(filepath):
        if len(cols) < 4:
            continue
        tree_i = _find_col(idx, "Tree ID", "tree_ID")
        gd_i = _find_col(idx, "GD ID", "gd_ID")
        level_i = _find_col(idx, "GD burst node", "GD Burst Node", "GD Event Node", "level")
        if tree_i is None or gd_i is None or level_i is None:
            continue
        tree_id = cols[tree_i]
        gd_id = cols[gd_i]
        level_node = cols[level_i]
        event_key = f"{tree_id}|{gd_id}"
        gd_birth_sets[level_node].add(event_key)
        loss_type_i = _find_col(idx, "Species final loss type")
        if loss_type_i is None or loss_type_i >= len(cols):
            continue
        event_type = cols[loss_type_i].strip().replace("-", "_")
        if event_type not in priority:
            continue
        prev = best_event_type_by_level[level_node].get(event_key)
        if prev is None or priority[event_type] > priority[prev]:
            best_event_type_by_level[level_node][event_key] = event_type

    gd_births = {node: len(keys) for node, keys in gd_birth_sets.items()}
    event_loss_data = {}
    for node, event_map in best_event_type_by_level.items():
        counts = {"2_0": 0, "2_1": 0, "2_2": 0}
        for event_type in event_map.values():
            counts[event_type] += 1
        event_loss_data[node] = counts
    return gd_births, event_loss_data


def get_cumulative_counts_from_paths(filepath: str):
    """Aggregate path-level 2_1/2_0 losses from ``loss_path`` (legacy fallback)."""
    counts = defaultdict(_empty_state_slot)
    saw_legacy_1_0 = False
    for cols, idx in _read_summary_rows(filepath):
        path_i = _find_col(idx, "GD loss path", "GD Loss Path", "Loss path", "Loss Path", "loss_path")
        if path_i is None or path_i >= len(cols):
            continue
        for node_name, loss_type in identify_loss_detail(cols[path_i].strip()):
            if loss_type == "1_0":
                saw_legacy_1_0 = True
                continue
            if loss_type not in {"2_1", "2_0"}:
                continue
            counts[node_name][loss_type] += 1
            counts[node_name]["total"] += 1
            counts[node_name]["state_total"] += 1
    if saw_legacy_1_0:
        logger.warning(
            "GD_Loss_Visualizer: legacy 1_0 path transitions in %s were ignored (never mapped to P2_2).",
            filepath,
        )
    return dict(counts)


def get_node_event_counts(filepath: str, mode: str = "parsimony"):
    """Aggregate node-level 2_1/2_0 loss events directly from ``gd_loss.csv``.

    Deduplicates shared internal-node events per ``Tree ID + GD ID + node + type``.
    Legacy ``1_0`` entries are ignored (never mapped to ``2_2``) with a warning.
    """
    counts = defaultdict(_empty_state_slot)
    seen_event_keys = set()
    used = False
    saw_legacy_1_0 = False
    for cols, idx in _read_summary_rows(filepath):
        tree_i = _find_col(idx, "Tree ID", "tree_ID")
        gd_i = _find_col(idx, "GD ID", "gd_ID")
        summary_i = _find_col(idx, "Node loss events")
        if summary_i is None:
            summary_i = _find_col(idx, "GD loss pattern")
        if summary_i is not None and summary_i < len(cols):
            parsed = parse_path_count_summary(cols[summary_i].strip())
            events = parse_node_loss_events(parsed["node_events"])
        else:
            continue
        tree_id = cols[tree_i] if tree_i is not None and tree_i < len(cols) else None
        gd_id = cols[gd_i] if gd_i is not None and gd_i < len(cols) else None
        for node_name, loss_type in events:
            if loss_type == "1_0":
                saw_legacy_1_0 = True
                continue
            if loss_type not in {"2_1", "2_0"}:
                continue
            used = True
            if tree_id is not None and gd_id is not None:
                event_key = (tree_id, gd_id, node_name, loss_type)
                if event_key in seen_event_keys:
                    continue
                seen_event_keys.add(event_key)
            counts[node_name][loss_type] += 1
            counts[node_name]["total"] += 1
            counts[node_name]["state_total"] += 1
    if saw_legacy_1_0:
        logger.warning(
            "GD_Loss_Visualizer: legacy 1_0 events in %s were ignored (never mapped to P2_2).",
            filepath,
        )
    return dict(counts), used


def _get_maximal_cover_nodes(start_node, target_species):
    target_species = set(target_species)
    if not target_species:
        return []
    result = []

    def _walk(node):
        leaves = set(node.get_leaf_names())
        if not (leaves & target_species):
            return
        if leaves.issubset(target_species):
            result.append(node.name)
            return
        for child in node.children:
            _walk(child)

    _walk(start_node)
    return result


def get_fallback_parsimony_counts(filepath: str, sptree):
    """Fallback parsimony-like compression from species final loss assignments."""
    event_rows = {}
    for cols, idx in _read_summary_rows(filepath):
        loss_type_i = _find_col(idx, "Species final loss type")
        species_i = _find_col(idx, "Species", "species")
        level_i = _find_col(idx, "GD burst node", "GD Burst Node", "GD Event Node", "level")
        if (
            loss_type_i is None
            or species_i is None
            or level_i is None
            or max(loss_type_i, species_i, level_i) >= len(cols)
        ):
            continue
        tree_i = _find_col(idx, "Tree ID", "tree_ID")
        gd_i = _find_col(idx, "GD ID", "gd_ID")
        if tree_i is None or gd_i is None:
            continue
        event_key = (cols[tree_i], cols[gd_i])
        slot = event_rows.setdefault(event_key, {
            "level": cols[level_i],
            "loss_one_species": set(),
            "loss_two_species": set(),
        })
        loss_type = cols[loss_type_i].strip().replace("-", "_")
        species = cols[species_i]
        if loss_type == "2_0":
            slot["loss_two_species"].add(species)
        elif loss_type == "2_1":
            slot["loss_one_species"].add(species)

    parsimony_counts = defaultdict(_empty_state_slot)
    missing_levels = {}
    for event in event_rows.values():
        try:
            gd_node = sptree & event["level"]
        except Exception:
            missing_levels[event["level"]] = missing_levels.get(event["level"], 0) + 1
            continue
        loss_two_cover = _get_maximal_cover_nodes(gd_node, event["loss_two_species"])
        covered_by_two = set()
        for node_name in loss_two_cover:
            parsimony_counts[node_name]["2_0"] += 1
            parsimony_counts[node_name]["total"] += 1
            parsimony_counts[node_name]["state_total"] += 1
            try:
                covered_by_two.update((sptree & node_name).get_leaf_names())
            except Exception:
                pass
        residual_loss_one = set(event["loss_one_species"]) - covered_by_two
        for node_name in _get_maximal_cover_nodes(gd_node, residual_loss_one):
            parsimony_counts[node_name]["2_1"] += 1
            parsimony_counts[node_name]["total"] += 1
            parsimony_counts[node_name]["state_total"] += 1
    if missing_levels:
        logger.warning(
            "GD_Loss_Visualizer: %d GD event(s) name a node that is not in the species tree and were not counted: %s",
            sum(missing_levels.values()),
            ", ".join(f"{k} ({v})" for k, v in sorted(missing_levels.items())[:10]),
        )
    return dict(parsimony_counts)


def warn_species_not_in_tree(filepath: str, sptree) -> None:
    """One warning for the rows of ``filepath`` whose species is not a leaf of ``sptree``;
    their losses cannot be drawn on the tree."""
    leaves = set(sptree.get_leaf_names())
    absent = defaultdict(int)
    for cols, idx in _read_summary_rows(filepath):
        species_i = _find_col(idx, "Species", "species")
        if species_i is not None and species_i < len(cols) and cols[species_i] not in leaves:
            absent[cols[species_i]] += 1
    if absent:
        names = sorted(absent)
        logger.warning(
            "GD_Loss_Visualizer: %d row(s) of %s name a species that is not a leaf of the species tree and "
            "are not drawn (e.g. %s%s). Species names must match exactly.",
            sum(absent.values()), filepath, ", ".join(names[:5]), ", ..." if len(names) > 5 else "",
        )


def format_event_birth_summary(gd_birth_count: int) -> str:
    return f"B={gd_birth_count}"


def format_node_loss_breakdown(node_stats: dict, loss_label: str = "P") -> str:
    """Format per-node ``P2_2 / P2_1 / P2_0`` breakdown for display on the tree."""
    return (
        f"{loss_label}22/21/20="
        f"{node_stats.get('2_2', 0)}/"
        f"{node_stats.get('2_1', 0)}/"
        f"{node_stats.get('2_0', 0)}"
    )


def build_state_pie_spec(node_stats: dict):
    """Return ``(percentages, colors)`` for ``P2_2 / P2_1 / P2_0`` pie slices, or ``None`` if empty."""
    values = [int(node_stats.get(state, 0) or 0) for state in STATE_ORDER]
    total = sum(values)
    if total <= 0:
        return None
    percentages = [round(v / total * 100.0, 1) for v in values]
    diff = round(100.0 - sum(percentages), 1)
    max_idx = max(range(len(values)), key=lambda i: values[i])
    percentages[max_idx] = max(0.0, round(percentages[max_idx] + diff, 1))
    colors = [STATE_COLORS[state] for state in STATE_ORDER]
    return percentages, colors


def visualizer_sptree(
    filepath,
    sptree,
    output_file="gd_loss_pie_visualizer",
):
    """Render a PNG and an SVG of GD retention/loss states on a species tree.

    ``output_file`` supplies the stem or a path with a recognized figure
    extension. Both ``<stem>.png`` and ``<stem>.svg`` are written.

    Node state counts (``P2_2``, ``P2_1``, ``P2_0``) are read with priority:
    1. ``gd_loss_node_summary.tsv`` next to ``filepath`` (preferred).
    2. ``gd_loss_events.tsv`` next to ``filepath`` (rebuilds ``2_1/2_0``;
       ``P2_2`` stays 0 with a warning).
    3. ``gd_loss.csv`` compatibility fallback (logs a warning).
    """
    try:
        from ete3 import CircleFace, NodeStyle, PieChartFace, TextFace, TreeStyle
    except ImportError:
        logger.error("ete3 is required for visualization. Install with: pip install ete3")
        return

    gd_births, event_loss_data = get_event_stats(filepath)
    warn_species_not_in_tree(filepath, sptree)

    node_loss_source = filepath
    node_loss_counts = {}
    node_summary_file = find_node_summary_file(filepath)
    if node_summary_file:
        node_loss_counts, _, used_node_summary = load_node_summary_counts(node_summary_file)
        if used_node_summary:
            node_loss_source = node_summary_file
    else:
        used_node_summary = False

    if not used_node_summary:
        events_file = find_loss_events_file(filepath)
        if events_file:
            node_loss_counts, _, used_node_summary = load_loss_events_counts(events_file)
            if used_node_summary:
                node_loss_source = f"{events_file} [loss events]"
                logger.warning(
                    "GD_Loss_Visualizer: no gd_loss_node_summary.tsv next to %s; "
                    "rebuilt 2_1/2_0 loss counts from gd_loss_events.tsv (P2_2 retention counts "
                    "are not available in the events table and are shown as 0).",
                    filepath,
                )

    if not used_node_summary:
        node_loss_counts, has_node_events = get_node_event_counts(filepath, "parsimony")
        if has_node_events:
            node_loss_source = filepath
            logger.warning(
                "No gd_loss_node_summary.tsv or gd_loss_events.tsv next to %s: parsimony node-loss "
                "counts are taken from 'GD loss pattern', which lists internal nodes only; "
                "losses on terminal branches and P2_2 retention counts are not shown. Keep the "
                "node summary or the events table from the same GD_Loss_Tracker run next to the CSV.",
                filepath,
            )

    if not node_loss_counts:
        node_loss_counts = get_fallback_parsimony_counts(filepath, sptree)
        node_loss_source = f"{filepath} [species-loss fallback]"
        if not used_node_summary:
            logger.warning(
                "GD_Loss_Visualizer: using species-loss fallback from %s because neither "
                "gd_loss_node_summary.tsv nor gd_loss_events.tsv was usable (P2_2 set to 0).",
                filepath,
            )

    loss_label = "P"
    face_color = "darkgreen"
    logger.info("Node-loss source: %s", node_loss_source)
    logger.info("Visualizer mode: parsimony")

    sptree.ladderize()
    sptree.sort_descendants("support")

    logger.info(
        "\n%-15s | %-8s | %-8s | %-8s | %-8s | %-10s",
        "Node", "GDcount", "P2_2", "P2_1", "P2_0", "NodeLoss",
    )
    logger.info("-" * 72)

    for node in sptree.traverse():
        nstyle = NodeStyle()
        nstyle["size"] = 0
        nstyle["hz_line_width"] = 1
        nstyle["vt_line_width"] = 1
        nstyle["hz_line_type"] = 0
        nstyle["vt_line_type"] = 0
        nstyle["hz_line_color"] = "black"
        nstyle["vt_line_color"] = "black"
        node.set_style(nstyle)
        node_name = node.name
        is_numbered_internal = (not node.is_leaf()) and is_internal_node(str(node_name or ""))

        if node_name in gd_births or node_name in event_loss_data or node_name in node_loss_counts:
            node_stats = node_loss_counts.get(node_name, _empty_state_slot())
            gd_birth_count = gd_births.get(node_name, 0)
            c22 = int(node_stats.get("2_2", 0) or 0)
            c21 = int(node_stats.get("2_1", 0) or 0)
            c20 = int(node_stats.get("2_0", 0) or 0)
            node_loss_total = c21 + c20
            state_total = c22 + c21 + c20

            if is_numbered_internal and gd_birth_count > 0:
                node.add_face(
                    TextFace(f"{node_name} {format_event_birth_summary(gd_birth_count)}", fsize=6, fgcolor="blue"),
                    column=0,
                    position="branch-top",
                )

            if state_total > 0 and not node.is_leaf():
                pie_spec = build_state_pie_spec(node_stats)
                if pie_spec is not None:
                    percentages, colors = pie_spec
                    node.add_face(
                        PieChartFace(percentages, width=8, height=8, colors=colors),
                        column=1,
                        position="branch-bottom",
                    )
                node.add_face(
                    TextFace(f"{loss_label}={node_loss_total}", fsize=6, fgcolor=face_color),
                    column=0,
                    position="branch-bottom",
                )
                node.add_face(
                    TextFace(format_node_loss_breakdown(node_stats, loss_label), fsize=6, fgcolor=face_color),
                    column=0,
                    position="branch-bottom",
                )

            if state_total > 0 or gd_birth_count > 0:
                logger.info(
                    "%-15s | %-8d | %-8d | %-8d | %-8d | %-10d",
                    node_name,
                    gd_birth_count,
                    c22,
                    c21,
                    c20,
                    node_loss_total,
                )

    ts = TreeStyle()
    ts.scale = 40
    ts.show_leaf_name = False
    ts.show_branch_support = False
    ts.show_branch_length = False
    ts.show_border = False
    ts.extra_branch_line_type = 0
    ts.extra_branch_line_color = "black"
    ts.complete_branch_lines_when_necessary = True
    ts.draw_guiding_lines = True
    ts.guiding_lines_type = 0
    ts.guiding_lines_color = "black"
    ts.branch_vertical_margin = 3
    ts.margin_right = 20
    ts.legend_position = 1

    ts.title.add_face(TextFace("GD Loss States: ", bold=True, fsize=7), column=0)
    title_col = 1
    for state in STATE_ORDER:
        ts.title.add_face(CircleFace(4, STATE_COLORS[state]), column=title_col)
        ts.title.add_face(TextFace(f" {STATE_LEGEND_TEXT[state]}  ", fsize=6, fgcolor="black"), column=title_col + 1)
        title_col += 2

    ts.legend.add_face(TextFace("Legend:", bold=True, fsize=8), column=0)
    ts.legend.add_face(TextFace("  Sxx=node identifier; B=GD burst count", fsize=6, fgcolor="blue"), column=0)
    ts.legend.add_face(
        TextFace("  P: parsimony node loss count (P2_1 + P2_0)", fsize=6, fgcolor=face_color),
        column=0,
    )
    ts.legend.add_face(
        TextFace("  P22/21/20: node state breakdown (P2_2 / P2_1 / P2_0)", fsize=6, fgcolor=face_color),
        column=0,
    )

    try:
        sptree.convert_to_ultrametric()
    except Exception:
        pass

    for leaf in sptree.iter_leaves():
        leaf.img_style["hz_line_width"] = 1
        leaf.img_style["vt_line_width"] = 1
        leaf.img_style["hz_line_type"] = 0
        leaf.img_style["vt_line_type"] = 0
        leaf.img_style["hz_line_color"] = "black"
        leaf.img_style["vt_line_color"] = "black"
        leaf_stats = node_loss_counts.get(leaf.name, _empty_state_slot())
        c22 = int(leaf_stats.get("2_2", 0) or 0)
        c21 = int(leaf_stats.get("2_1", 0) or 0)
        c20 = int(leaf_stats.get("2_0", 0) or 0)
        leaf_loss_total = c21 + c20
        leaf_state_total = c22 + c21 + c20
        if leaf_state_total > 0:
            pie_spec = build_state_pie_spec(leaf_stats)
            if pie_spec is not None:
                percentages, colors = pie_spec
                leaf.add_face(
                    PieChartFace(percentages, width=8, height=8, colors=colors),
                    column=1,
                    position="branch-bottom",
                )
            total_face = TextFace(f"{loss_label}={leaf_loss_total}", fsize=6, fgcolor=face_color)
            leaf.add_face(total_face, column=0, position="branch-bottom")

            breakdown_face = TextFace(
                format_node_loss_breakdown(leaf_stats, loss_label),
                fsize=6,
                fgcolor=face_color,
            )
            leaf.add_face(breakdown_face, column=0, position="branch-bottom")

        name_face = TextFace(leaf.name, fsize=7, fgcolor="black")
        name_face.margin_left = 3
        leaf.add_face(name_face, column=2, position="aligned")

    from phylotracer.figure_io import render_ete_tree

    png_path, svg_path = render_ete_tree(sptree, output_file, w=260, units="mm", tree_style=ts)
    logger.info("Visualization saved to %s and %s", png_path, svg_path)


if __name__ == "__main__":
    # One interface: running this module directly is the same as `PhyloTracer GD_Loss_Visualizer ...`
    # (input checks, skipped_trees.tsv, run_info.json and exit codes included).
    import sys

    from phylotracer.Phylo_Tracer import main

    sys.argv = [sys.argv[0], "GD_Loss_Visualizer"] + sys.argv[1:]
    main()
