"""Internal topology classification and optional two-copy quartet statistics."""
from __future__ import annotations

import csv
import hashlib
import logging
import math
import tempfile
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple
from urllib.parse import quote

import numpy as np
from scipy.special import log_ndtr

from phylotracer._version import __version__
from phylotracer import (
    _NEWICK_COMMENT,
    _NEWICK_INTERNAL_LABEL,
    _NEWICK_QUOTED,
    _is_support_label,
    _newick_text,
    get_node_support_percent,
    infer_support_scale,
    normalize_support_threshold,
    support_passes,
)
from phylotracer.hybrid_workflow import combine as _wf_combine
from phylotracer.hybrid_workflow import family_units as _wf_family_units
from phylotracer.hybrid_workflow import holm as _wf_holm
from phylotracer.hybrid_workflow import partition as _wf_partition
from phylotracer.hybrid_workflow import tail_probability as _wf_tail_probability
from phylotracer.hybrid_workflow import valid as _wf_valid
from phylotracer.input_checks import (
    InputError,
)

logger = logging.getLogger(__name__)

ALGORITHM_VERSION = f"{__version__}-parent-search"

_DNA_ACGT_LUT = np.zeros(256, dtype=np.bool_)
for _ch in b"ACGTacgt":
    _DNA_ACGT_LUT[_ch] = True

_DNA_ALLOWED_LUT = np.zeros(256, dtype=np.bool_)
for _ch in b"ACGTRYSWKMBDHVN?-acgtryswkmbdhvn":
    _DNA_ALLOWED_LUT[_ch] = True

_TOPO_ORDER = (
    "T1",
    "T2",
    "T3",
    "T4",
    "T5a",
    "T5b",
    "T6",
    "Multi_gene_H_clade",
    "Other_both_P1",
    "Other_both_P2",
    "Other_polytomy_at_LCA",
    "Other_polytomy_at_sister",
    "Other_polytomy_at_nested_node",
    "Other_complex",
    "Filtered_low_LCA_support",
    "Filtered_low_sister_support",
)
_CLASSIFIED_TOPOS = frozenset({"T1", "T2", "T3", "T4", "T5a", "T5b", "T6"})
_EXTERNAL_TOPOS = frozenset({"T1", "T2", "T3", "T5a", "T5b", "T6"})

# Validated status vocabulary for Stage-2 HyDe tests (P0-01)
STATUS_VALID = "valid"
STATUS_INSUFFICIENT_SITES = "insufficient_sites"
STATUS_NO_INFORMATIVE_SITES = "no_informative_sites"
STATUS_INVALID_ESTIMATE = "invalid_estimate"
STATUS_MISSING_ALIGNMENT = "missing_alignment"
STATUS_NO_CALLABLE_COPY = "no_callable_copy"
STATUS_UNTESTABLE = "untestable"
STATUS_NOT_RUN = "not_run"

MIN_SITES_FOR_HYDE = 100

HYDE_SITE_PATTERN_FIELDS = (
    "AAAA",
    "AAAB",
    "AABA",
    "AABB",
    "AABC",
    "ABAA",
    "ABAB",
    "ABAC",
    "ABBA",
    "BAAA",
    "ABBC",
    "CABC",
    "BACA",
    "BCAA",
    "ABCD",
)

HYDE_NATIVE_FIELDS = (
    "Outgroup",
    "P1",
    "Hybrid",
    "P2",
    "Zscore",
    "Pvalue",
    "Gamma",
    *HYDE_SITE_PATTERN_FIELDS,
)

HYDE_RESULT_FIELDS = (
    "arm",
    "scope",
    "n_families",
    "unique_original_positions",
    "shared_original_positions",
    "Outgroup",
    "P1",
    "Hybrid",
    "P2",
    "direction_role",
    "sites",
    "variable_sites",
    "informative_22_sites",
    "status",
    "valid",
    "Zscore",
    "Pvalue",
    "Gamma",
    "P_tail",
    "log_p_tail",
    *HYDE_SITE_PATTERN_FIELDS,
)


def topology_status(topo_class: str) -> str:
    """Map a topology class name to a concise public summary status label."""
    if topo_class in _CLASSIFIED_TOPOS:
        return "classified"
    if topo_class == "Multi_gene_H_clade":
        return "complex_copy_structure"
    if topo_class.startswith("Filtered_"):
        return "filtered"
    if topo_class == "Excluded_copy_structure":
        return "excluded"
    if topo_class.startswith("Other_polytomy_") or topo_class == "Other_complex":
        return "unresolved"
    if topo_class.startswith("Other_"):
        return "other"
    return "unresolved"


HYDE_SPECIES_COLUMNS = ("Outgroup", "P1", "Hybrid", "P2")


def _extract_hyde_site_patterns(res: Optional[dict]) -> Dict[str, Optional[float]]:
    """Extract the 15 real 4-taxon site-pattern counts from a phyde result dict.

    Missing or non-finite values stay ``None`` (serialized as ``NA``) so
    uncomputed counts are never fabricated as zero.
    """
    patterns: Dict[str, Optional[float]] = {col: None for col in HYDE_SITE_PATTERN_FIELDS}
    if not isinstance(res, dict):
        return patterns
    for col in HYDE_SITE_PATTERN_FIELDS:
        val = res.get(col)
        if val is None or isinstance(val, bool):
            continue
        try:
            fval = float(val)
        except (TypeError, ValueError, OverflowError):
            continue
        if math.isfinite(fval):
            patterns[col] = fval
    return patterns


def _resolve_native_hyde_pvalue(row: dict) -> Optional[float]:
    """Return high-precision P-value for native HyDe tables, recovering rounded zeros via P_tail."""
    p_raw = row.get("Pvalue")
    p_tail = row.get("P_tail")
    p_val: Optional[float] = None
    if p_raw is not None and not isinstance(p_raw, bool):
        try:
            cand = float(p_raw)
            if math.isfinite(cand):
                p_val = cand
        except (TypeError, ValueError, OverflowError):
            p_val = None
    tail_val: Optional[float] = None
    if p_tail is not None and not isinstance(p_tail, bool):
        try:
            cand = float(p_tail)
            if math.isfinite(cand) and cand >= 0.0:
                tail_val = cand
        except (TypeError, ValueError, OverflowError):
            tail_val = None
    if tail_val is not None and (p_val is None or p_val == 0.0):
        return tail_val
    return p_val


def format_hyde_result_row(row: dict) -> dict:
    """Format one Stage-2 diagnostic HyDe row with consistent numeric precision."""
    out_r = {k: row.get(k) for k in HYDE_RESULT_FIELDS}
    for col in ("Zscore", "Pvalue", "Gamma", "P_tail", "log_p_tail", *HYDE_SITE_PATTERN_FIELDS):
        out_r[col] = _fmt_opt_float(out_r[col], ".10g")
    return out_r


def format_hyde_native_row(row: dict) -> dict:
    """Format one native 22-column HyDe row compatible with Hybrid_Visualizer."""
    out_r: Dict[str, Any] = {
        "Outgroup": row.get("Outgroup"),
        "P1": row.get("P1"),
        "Hybrid": row.get("Hybrid"),
        "P2": row.get("P2"),
        "Zscore": _fmt_opt_float(row.get("Zscore"), ".10g"),
        "Pvalue": _fmt_opt_float(_resolve_native_hyde_pvalue(row), ".10g"),
        "Gamma": _fmt_opt_float(row.get("Gamma"), ".10g"),
    }
    for col in HYDE_SITE_PATTERN_FIELDS:
        out_r[col] = _fmt_opt_float(row.get(col), ".10g")
    return out_r


def validate_hyde_species_ids(
    hyde_rows: Sequence[dict],
    leaf_ids: Set[str],
    table_name: str = "hyde_out.txt",
) -> None:
    """Validate that Outgroup, P1, Hybrid, and P2 are real leaf IDs of the input species tree.

    Raises ``InputError`` on missing or non-leaf IDs so callers can fail cleanly
    before writing any HyDe output files.
    """
    allowed = {str(x) for x in leaf_ids if x}
    for idx, row in enumerate(hyde_rows, 1):
        for col in HYDE_SPECIES_COLUMNS:
            val = row.get(col)
            if val is None or isinstance(val, bool) or str(val).strip() == "" or str(val) == "NA":
                raise InputError(
                    f"Missing required species leaf ID in {table_name}[row {idx}].{col}; "
                    "must be a real leaf ID of the input species tree."
                )
            text = str(val)
            if text not in allowed:
                raise InputError(
                    f"Invalid species leaf ID {text!r} in {table_name}[row {idx}].{col}; "
                    "must be a real leaf ID of the input species tree."
                )


def is_primary_hyde_row(row: dict) -> bool:
    """Return True iff ``row`` belongs to the primary pooled eligible_2copy target_H test."""
    return (
        row.get("arm") == "eligible_2copy"
        and row.get("scope") == "pooled"
        and row.get("direction_role") == "target_H"
    )


def select_primary_hyde_rows(hyde_rows: Sequence[dict]) -> List[dict]:
    """Select only primary pooled eligible_2copy target_H rows for ``hyde_out.txt``."""
    return [row for row in hyde_rows if is_primary_hyde_row(row)]


def is_primary_significant_hyde_row(row: dict) -> bool:
    """Return True iff ``row`` passes the strict primary pooled eligible_2copy target_H filter."""
    if not is_primary_hyde_row(row):
        return False
    valid_flag = row.get("valid")
    if isinstance(valid_flag, str):
        if valid_flag != "True":
            return False
    elif valid_flag is not True:
        return False
    try:
        z = float(row["Zscore"])
        g = float(row["Gamma"])
        p_tail = float(row["P_tail"])
    except (TypeError, ValueError, KeyError):
        return False
    if not (math.isfinite(z) and math.isfinite(g) and math.isfinite(p_tail)):
        return False
    if abs(z) == 99999.9:
        return False
    return z > 0.0 and 0.0 < g < 1.0 and 0.0 <= p_tail < 0.05


def filter_primary_hyde_rows(hyde_rows: Sequence[dict]) -> List[dict]:
    """Filter HyDe rows to valid primary pooled eligible_2copy target_H signals."""
    return [row for row in hyde_rows if is_primary_significant_hyde_row(row)]


def write_hyde_results_table(path: Path, hyde_rows: Sequence[dict]) -> None:
    """Write a Stage-2 diagnostic HyDe table (header always written even when empty)."""
    with Path(path).open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(HYDE_RESULT_FIELDS), delimiter="\t", lineterminator="\n")
        w.writeheader()
        for row in hyde_rows:
            w.writerow(format_hyde_result_row(row))


def write_hyde_native_table(path: Path, hyde_rows: Sequence[dict]) -> None:
    """Write a native 22-column HyDe table (header always written even when empty)."""
    with Path(path).open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(HYDE_NATIVE_FIELDS), delimiter="\t", lineterminator="\n")
        w.writeheader()
        for row in hyde_rows:
            w.writerow(format_hyde_native_row(row))


def write_hyde_public_tables(
    out_path: Path,
    filtered_path: Path,
    hyde_rows: Sequence[dict],
    leaf_ids: Set[str],
) -> Tuple[List[dict], List[dict]]:
    """Validate leaf IDs first, then write native 22-column ``hyde_out.txt`` and ``hyde_out.filtered.txt``."""
    primary_rows = select_primary_hyde_rows(hyde_rows)
    validate_hyde_species_ids(hyde_rows, leaf_ids, Path(out_path).name)
    filtered_rows = filter_primary_hyde_rows(primary_rows)
    write_hyde_native_table(out_path, primary_rows)
    write_hyde_native_table(filtered_path, filtered_rows)
    return primary_rows, filtered_rows


@dataclass(frozen=True)
class CopyInfo:
    """Unified immutable binding of one target copy and its direct sister."""

    copy_genes: Tuple[str, ...]
    sister_genes: Tuple[str, ...]
    sister_species: Tuple[str, ...]
    sister_label: str
    sister_support: Optional[float]
    copy_role: str
    lineage: str
    node_id: str


def _sanitize_json(obj: Any) -> Any:
    """Recursively convert non-finite floats to None and numpy scalars to Python primitives."""
    if obj is None or isinstance(obj, (bool, str, int)):
        return obj
    if isinstance(obj, np.bool_):
        return bool(obj)
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, (float, np.floating)):
        v = float(obj)
        return v if math.isfinite(v) else None
    if isinstance(obj, dict):
        return {str(k): _sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_sanitize_json(v) for v in obj]
    return obj


def _fmt_opt_float(val: Optional[float], fmt: str = "g") -> str:
    if val is None:
        return "NA"
    if isinstance(val, (float, np.floating)) and not math.isfinite(float(val)):
        return "NA"
    return format(float(val), fmt)


def _node_stable_id(node) -> str:
    """Return a rotation-invariant identifier for a subtree based on its sorted leaves."""
    leaves = sorted(lf.name for lf in node.get_leaves())
    digest = hashlib.sha256("\x00".join(leaves).encode("utf-8")).hexdigest()[:12]
    return f"u_{digest}"


def _tree_support_metadata(tree, tree_path: Optional[str]) -> Tuple[float, str, bool]:
    """Infer tree-level support scale and whether the tree carries any numeric support labels."""
    scale = infer_support_scale(tree)
    has_numeric = False
    has_missing = False
    if tree_path is not None:
        raw = _newick_text(tree_path)
        if raw is not None:
            text = _NEWICK_COMMENT.sub("", _NEWICK_QUOTED.sub("''", raw))
            labels = [lbl.strip() for lbl in _NEWICK_INTERNAL_LABEL.findall(text)]
            # The reader suppresses unary nodes. Count labels before suppression.
            original = labels[:-1]
            has_numeric = any(_is_support_label(x) for x in original if x)
            has_missing = any(not x or not _is_support_label(x) for x in original)
    else:
        # Fallback when constructed in memory without raw text
        non_root = [n for n in tree.traverse() if not n.is_leaf() and not n.is_root()]
        has_missing = any(math.isnan(float(n.support)) for n in non_root)
        has_numeric = any(not math.isnan(float(n.support)) for n in non_root)

    if not has_numeric and tree_path is not None:
        source = "unlabeled_tree_default"
    elif scale == 100.0:
        source = "labeled_percent_partial_missing" if has_missing else "labeled_percent"
    else:
        source = "labeled_fraction_partial_missing" if has_missing else "labeled_fraction"
    return scale, source, has_numeric


def _eval_node_support(
    node, min_sup: float, tree_scale: float, tree_has_numeric: bool
) -> Tuple[bool, Optional[float]]:
    """Evaluate bipartition support using PhyloTracer's unified tree-level scale."""
    threshold_pct = normalize_support_threshold(min_sup)
    if node.is_leaf():
        return True, None  # A singleton has no internal branch to measure.
    if not tree_has_numeric:
        # An unlabeled tree has no measured support to compare with a cutoff.
        # Keep the topology usable, but report NA so it is never mistaken for
        # measured 100% support.  A labeled tree with a missing label remains
        # conservative and is handled below.
        return True, None
    pct = get_node_support_percent(node, tree_scale)
    if math.isnan(pct):
        return (threshold_pct <= 0.0), None
    ok = support_passes(node, min_sup, tree_scale)
    return ok, pct


def _parse_species_csv(spec: Optional[str]) -> List[str]:
    if not spec:
        return []
    return [x.strip() for x in spec.split(",") if x.strip()]


def _check_monophyletic(sp_node, sps: Set[str], label: str) -> None:
    if len(sps) <= 1:
        return
    mrca = sp_node.get_common_ancestor(sorted(sps))
    mrca_leaves = set(mrca.get_leaf_names())
    if mrca_leaves != sps:
        extra = sorted(mrca_leaves - sps)
        raise InputError(
            f"{label} {sorted(sps)} is not monophyletic inside --mrca_node "
            f"(MRCA also includes {extra[:5]})."
        )


def maximal_pure_clades(
    root, allowed_sps: Set[str], gene2sp: Dict[str, str], allow_root: bool = False
) -> List:
    """Return all maximal subtrees whose leaves map exclusively to ``allowed_sps``,
    deterministically ordered by their canonical sorted leaf tuple.
    """
    pure: Dict[object, bool] = {}
    for n in root.traverse("postorder"):
        if n.is_leaf():
            pure[n] = gene2sp.get(n.name) in allowed_sps
        else:
            pure[n] = all(pure[c] for c in n.children)
    res = []
    for n in root.traverse("preorder"):
        if pure[n] and (n is root or not pure[n.up]):
            if n is root and not allow_root:
                continue
            res.append(n)
    res.sort(key=lambda n: (tuple(sorted(lf.name for lf in n.get_leaves())), _node_stable_id(n)))
    return res


def _canonical_observed_newick(node) -> str:
    """Return a compact, rotation-invariant Newick string (topology + leaf names) of ``node``."""
    if node.is_leaf():
        return node.name
    child_strs = sorted(_canonical_observed_newick(c) for c in node.children)
    return "(" + ",".join(child_strs) + ")"


def classify_two_copy_unit(
    unit,
    c1,
    c2,
    target_sps: Set[str],
    p1_label: str,
    p1_sps: Set[str],
    p2_label: Optional[str],
    p2_sps: Set[str],
    gene2sp: Dict[str, str],
    min_sup: float,
    tree_scale: Optional[float] = None,
    tree_has_numeric: bool = True,
) -> dict:
    """Classify the rooted topology of two target copies ``c1``, ``c2`` inside ``unit``.

    Binds each copy's genes, sister genes/species, support, and role together
    so copy1/copy2 and sister1/sister2 can never misalign, checks polytomies on
    every key internal node, and enforces tree-level support scale.
    """
    if tree_scale is None:
        tree_scale = infer_support_scale(unit.get_tree_root())

    lca = unit.get_common_ancestor(c1, c2)
    lca_ok, lca_sup = _eval_node_support(lca, min_sup, tree_scale, tree_has_numeric)
    obs_newick = _canonical_observed_newick(lca) + ";"

    def leaf_names(n) -> Tuple[str, ...]:
        return tuple(sorted(lf.name for lf in n.get_leaves()))

    def sp_set(n) -> Set[str]:
        return {gene2sp.get(lf.name, "?") for lf in n.get_leaves()}

    def lineage_tags(sps: Set[str]) -> Set[str]:
        tags = set()
        if sps & target_sps:
            tags.add("H")
        if sps & p1_sps:
            tags.add("P1")
        if p2_sps and (sps & p2_sps):
            tags.add("P2")
        for extra in sorted(sps - target_sps - p1_sps - p2_sps):
            tags.add(f"E:{extra}")
        return tags

    def direct_sister(c):
        p = c.up
        if p is None:
            return None, (), set(), False, None, "no_parent"
        if len(p.children) != 2:
            return None, (), set(), False, None, "polytomy"
        sib = p.children[1] if p.children[0] is c else p.children[0]
        ok, sup = _eval_node_support(p, min_sup, tree_scale, tree_has_numeric)
        return sib, leaf_names(sib), sp_set(sib), ok, sup, "binary"

    def make_copy(
        node,
        sib_genes: Tuple[str, ...],
        sib_sps: Set[str],
        sib_label: str,
        sib_sup: Optional[float],
        role: str,
    ) -> CopyInfo:
        return CopyInfo(
            copy_genes=leaf_names(node),
            sister_genes=sib_genes,
            sister_species=tuple(sorted(sib_sps)),
            sister_label=sib_label,
            sister_support=sib_sup,
            copy_role=role,
            lineage="H",
            node_id=_node_stable_id(node),
        )

    def finalize(
        topo_class: str,
        copy_a: CopyInfo,
        copy_b: CopyInfo,
        nested_mid_sup: Optional[float] = None,
        parent_clade_sup: Optional[float] = None,
        filter_reason: str = "",
    ) -> dict:
        return {
            "topo_class": topo_class,
            "copy1": copy_a,
            "copy2": copy_b,
            "sister1": copy_a.sister_label,
            "sister2": copy_b.sister_label,
            "copy1_genes": copy_a.copy_genes,
            "copy2_genes": copy_b.copy_genes,
            "sister1_genes": copy_a.sister_genes,
            "sister2_genes": copy_b.sister_genes,
            "copy1_role": copy_a.copy_role,
            "copy2_role": copy_b.copy_role,
            "lca_support": _fmt_opt_float(lca_sup),
            "sister1_support": _fmt_opt_float(copy_a.sister_support),
            "sister2_support": _fmt_opt_float(copy_b.sister_support),
            "nested_mid_support": _fmt_opt_float(nested_mid_sup),
            "parent_clade_support": _fmt_opt_float(parent_clade_sup),
            "observed_topology_newick": obs_newick,
            "filter_reason": filter_reason,
        }

    # Canonical default ordering of the two raw copies
    raw_pair = sorted((c1, c2), key=lambda n: (leaf_names(n), _node_stable_id(n)))
    rc1, rc2 = raw_pair[0], raw_pair[1]

    if len(lca.children) != 2:
        ca = make_copy(rc1, (), set(), "none", None, "polytomy_child")
        cb = make_copy(rc2, (), set(), "none", None, "polytomy_child")
        return finalize("Other_polytomy_at_LCA", ca, cb, filter_reason="lca_polytomy")

    if not lca_ok:
        ca = make_copy(rc1, (), set(), "", None, "filtered")
        cb = make_copy(rc2, (), set(), "", None, "filtered")
        return finalize("Filtered_low_LCA_support", ca, cb, filter_reason="low_lca_support")

    # T4: direct sister copies under LCA
    if c1.up is lca and c2.up is lca:
        if sp_set(lca).issubset(target_sps):
            ca = make_copy(rc1, leaf_names(rc2), sp_set(rc2), "H", lca_sup, "direct_sister_1")
            cb = make_copy(rc2, leaf_names(rc1), sp_set(rc1), "H", lca_sup, "direct_sister_2")
            return finalize("T4", ca, cb)
        ca = make_copy(rc1, (), set(), "none", None, "side_a")
        cb = make_copy(rc2, (), set(), "none", None, "side_b")
        return finalize("Other_complex", ca, cb)

    # Identify which child of LCA contains rc1 vs rc2
    d1, d2 = lca.children[0], lca.children[1]
    if rc1 is d1 or rc1 in d1.traverse():
        side1, side2 = d1, d2
    else:
        side1, side2 = d2, d1

    t1 = lineage_tags(sp_set(side1))
    t2 = lineage_tags(sp_set(side2))

    # T1: ((P1, H1), (P2, H2)) -> always order copy1 = P1-sister, copy2 = P2-sister
    if (t1 == {"H", "P1"} and t2 == {"H", "P2"}) or (t1 == {"H", "P2"} and t2 == {"H", "P1"}):
        _, s1_g, s1_sp, ok1, sup1, st1 = direct_sister(rc1)
        _, s2_g, s2_sp, ok2, sup2, st2 = direct_sister(rc2)
        if st1 == "polytomy" or st2 == "polytomy":
            ca = make_copy(rc1, s1_g, s1_sp, "polytomy", sup1, "side_a")
            cb = make_copy(rc2, s2_g, s2_sp, "polytomy", sup2, "side_b")
            return finalize("Other_polytomy_at_sister", ca, cb, filter_reason="sister_polytomy")
        s1_t, s2_t = lineage_tags(s1_sp), lineage_tags(s2_sp)
        if {frozenset(s1_t), frozenset(s2_t)} == {frozenset({"P1"}), frozenset({"P2"})}:
            p2_lbl = p2_label or "P2"
            if s1_t == {"P1"}:
                c_p1 = make_copy(rc1, s1_g, s1_sp, p1_label, sup1, "p1_sister")
                c_p2 = make_copy(rc2, s2_g, s2_sp, p2_lbl, sup2, "p2_sister")
            else:
                c_p1 = make_copy(rc2, s2_g, s2_sp, p1_label, sup2, "p1_sister")
                c_p2 = make_copy(rc1, s1_g, s1_sp, p2_lbl, sup1, "p2_sister")
            if ok1 and ok2:
                return finalize("T1", c_p1, c_p2)
            return finalize("Filtered_low_sister_support", c_p1, c_p2, filter_reason="low_sister_support")

    # One side is pure H copy (outer), the other contains inner H + parent(s)
    # ALWAYS bind copy1 = inner copy, copy2 = outer copy (fixes P1-02!)
    if (side1 is rc1 and side2 is not rc2) or (side2 is rc2 and side1 is not rc1):
        if side1 is rc1:
            outer_c, inner_side, inner_c = rc1, side2, rc2
        else:
            outer_c, inner_side, inner_c = rc2, side1, rc1

        itags = lineage_tags(sp_set(inner_side))
        sib_node, sib_g, sib_sp, ok_in, sup_in, st_in = direct_sister(inner_c)
        if st_in == "polytomy":
            c_in = make_copy(inner_c, (), set(), "polytomy", None, "inner")
            c_out = make_copy(outer_c, (), set(), "none", None, "outer")
            return finalize("Other_polytomy_at_sister", c_in, c_out, filter_reason="sister_polytomy")

        sib_tags = lineage_tags(sib_sp)
        c_out = make_copy(outer_c, (), set(), "none", None, "outer")

        # T2: ((P1, H_inner), H_outer)
        if itags == {"H", "P1"} and sib_tags == {"P1"} and inner_c.up is inner_side:
            c_in = make_copy(inner_c, sib_g, sib_sp, p1_label, sup_in, "inner")
            if ok_in:
                return finalize("T2", c_in, c_out)
            return finalize("Filtered_low_sister_support", c_in, c_out, filter_reason="low_sister_support")

        # T3: ((P2, H_inner), H_outer)
        if itags == {"H", "P2"} and sib_tags == {"P2"} and inner_c.up is inner_side:
            c_in = make_copy(inner_c, sib_g, sib_sp, p2_label or "P2", sup_in, "inner")
            if ok_in:
                return finalize("T3", c_in, c_out)
            return finalize("Filtered_low_sister_support", c_in, c_out, filter_reason="low_sister_support")

        # T5a, T5b, T6 when inner_side has {H, P1, P2}
        if itags == {"H", "P1", "P2"}:
            p2_lbl = p2_label or "P2"
            # Check polytomy on inner_side before checking T5a/T5b/T6 (fixes P1-05!)
            if len(inner_side.children) != 2:
                c_in = make_copy(inner_c, sib_g, sib_sp, "polytomy", sup_in, "inner")
                return finalize(
                    "Other_polytomy_at_nested_node",
                    c_in,
                    c_out,
                    filter_reason="nested_node_polytomy",
                )

            # T5a: (((P1, H_inner), P2), H_outer)
            if sib_tags == {"P1"} and inner_c.up is not None and inner_c.up.up is inner_side:
                p_sib = inner_side.children[1] if inner_side.children[0] is inner_c.up else inner_side.children[0]
                if lineage_tags(sp_set(p_sib)) == {"P2"}:
                    ok_mid, sup_mid = _eval_node_support(inner_side, min_sup, tree_scale, tree_has_numeric)
                    c_in = make_copy(inner_c, sib_g, sib_sp, f"{p1_label}>{p2_lbl}", sup_in, "inner")
                    if ok_in and ok_mid:
                        return finalize("T5a", c_in, c_out, nested_mid_sup=sup_mid)
                    return finalize(
                        "Filtered_low_sister_support",
                        c_in,
                        c_out,
                        nested_mid_sup=sup_mid,
                        filter_reason="low_nested_or_sister_support",
                    )

            # T5b: (((P2, H_inner), P1), H_outer)
            if sib_tags == {"P2"} and inner_c.up is not None and inner_c.up.up is inner_side:
                p_sib = inner_side.children[1] if inner_side.children[0] is inner_c.up else inner_side.children[0]
                if lineage_tags(sp_set(p_sib)) == {"P1"}:
                    ok_mid, sup_mid = _eval_node_support(inner_side, min_sup, tree_scale, tree_has_numeric)
                    c_in = make_copy(inner_c, sib_g, sib_sp, f"{p2_lbl}>{p1_label}", sup_in, "inner")
                    if ok_in and ok_mid:
                        return finalize("T5b", c_in, c_out, nested_mid_sup=sup_mid)
                    return finalize(
                        "Filtered_low_sister_support",
                        c_in,
                        c_out,
                        nested_mid_sup=sup_mid,
                        filter_reason="low_nested_or_sister_support",
                    )

            # T6: (((P1, P2), H_inner), H_outer) -> must also check (P1, P2) clade support & binary!
            if sib_tags == {"P1", "P2"} and inner_c.up is inner_side and sib_node is not None:
                if not sib_node.is_leaf() and len(sib_node.children) != 2:
                    c_in = make_copy(inner_c, sib_g, sib_sp, "polytomy", sup_in, "inner")
                    return finalize(
                        "Other_polytomy_at_nested_node",
                        c_in,
                        c_out,
                        filter_reason="parent_clade_polytomy",
                    )
                ok_p12, sup_p12 = _eval_node_support(sib_node, min_sup, tree_scale, tree_has_numeric)
                c_in = make_copy(inner_c, sib_g, sib_sp, f"({p1_label},{p2_lbl})", sup_in, "inner")
                if ok_in and ok_p12:
                    return finalize("T6", c_in, c_out, parent_clade_sup=sup_p12)
                return finalize(
                    "Filtered_low_sister_support",
                    c_in,
                    c_out,
                    parent_clade_sup=sup_p12,
                    filter_reason="low_parent_clade_support" if (ok_in and not ok_p12) else "low_sister_support",
                )

    if t1 == {"H", "P1"} and t2 == {"H", "P1"}:
        _, s1_g, s1_sp, _, sup1, _ = direct_sister(rc1)
        _, s2_g, s2_sp, _, sup2, _ = direct_sister(rc2)
        ca = make_copy(rc1, s1_g, s1_sp, p1_label, sup1, "side_a")
        cb = make_copy(rc2, s2_g, s2_sp, p1_label, sup2, "side_b")
        return finalize("Other_both_P1", ca, cb)

    if t1 == {"H", "P2"} and t2 == {"H", "P2"}:
        _, s1_g, s1_sp, _, sup1, _ = direct_sister(rc1)
        _, s2_g, s2_sp, _, sup2, _ = direct_sister(rc2)
        p2_lbl = p2_label or "P2"
        ca = make_copy(rc1, s1_g, s1_sp, p2_lbl, sup1, "side_a")
        cb = make_copy(rc2, s2_g, s2_sp, p2_lbl, sup2, "side_b")
        return finalize("Other_both_P2", ca, cb)

    s1_lbl = "+".join(sorted(sp_set(side1) - target_sps)) or "none"
    s2_lbl = "+".join(sorted(sp_set(side2) - target_sps)) or "none"
    s1_genes = tuple(sorted(lf.name for lf in side1.get_leaves() if gene2sp.get(lf.name) not in target_sps))
    s2_genes = tuple(sorted(lf.name for lf in side2.get_leaves() if gene2sp.get(lf.name) not in target_sps))
    ca = make_copy(rc1, s1_genes, sp_set(side1) - target_sps, s1_lbl, None, "side_a")
    cb = make_copy(rc2, s2_genes, sp_set(side2) - target_sps, s2_lbl, None, "side_b")
    return finalize("Other_complex", ca, cb)


def topology_descriptions(h_label: str, p1_label: Optional[str], p2_label: Optional[str]) -> Dict[str, dict]:
    """Return structured metadata per topology class: template, biological interpretation,
    alternative explanations, and evidence level.

    Uses real species-tree IDs plus ``(copy 1)`` / ``(copy 2)`` for target copies and
    descriptive text for undetermined parents (never concatenating copy numbers onto IDs
    or fabricating placeholder ``P1``/``P2`` taxa).
    """
    p1_txt = p1_label if p1_label else "undetermined first parent"
    p2_txt = p2_label if p2_label else "undetermined second parent"
    h_c1 = f"{h_label} (copy 1)"
    h_c2 = f"{h_label} (copy 2)"
    return {
        "T1": {
            "template": f"(({p1_txt}, {h_c1}), ({p2_txt}, {h_c2}))",
            "biological_interpretation": f"two_parent_allopolyploid_compatible ({p1_txt} sister to {h_c1} and {p2_txt} sister to {h_c2})",
            "alternative_explanations": "ILS; ancient WGD + differential loss; gene tree error; paralogy",
            "evidence_level": "exploratory_topology_clue",
        },
        "T2": {
            "template": f"(({p1_txt}, {h_c1}), {h_c2})",
            "biological_interpretation": f"single_parent_sister ({p1_txt} sister to inner {h_c1}; outer {h_c2} outside)",
            "alternative_explanations": f"unsampled/extinct second parent; loss of {p2_txt} in family; ILS; duplication before {h_label}-{p1_txt} split",
            "evidence_level": "exploratory_topology_clue",
        },
        "T3": {
            "template": f"(({p2_txt}, {h_c1}), {h_c2})",
            "biological_interpretation": f"single_parent_sister ({p2_txt} sister to inner {h_c1}; outer {h_c2} outside)",
            "alternative_explanations": f"unsampled/extinct first parent; loss of {p1_txt} in family; ILS; gene tree error",
            "evidence_level": "exploratory_topology_clue",
        },
        "T4": {
            "template": f"({h_c1}, {h_c2})",
            "biological_interpretation": f"direct_sister_copies ({h_c1} and {h_c2} are direct sisters or replicated target clades)",
            "alternative_explanations": "autopolyploidy; tandem/local duplication; gene conversion; copy loss of parents",
            "evidence_level": "exploratory_topology_clue",
        },
        "T5a": {
            "template": f"((({p1_txt}, {h_c1}), {p2_txt}), {h_c2})",
            "biological_interpretation": f"nested_parent_topology ({p1_txt} sister to {h_c1}, nested with {p2_txt}; {h_c2} outside)",
            "alternative_explanations": f"ancestral duplication predating ({p1_txt}, {h_label}, {p2_txt}); ILS; asymmetric loss",
            "evidence_level": "exploratory_topology_clue",
        },
        "T5b": {
            "template": f"((({p2_txt}, {h_c1}), {p1_txt}), {h_c2})",
            "biological_interpretation": f"nested_parent_topology ({p2_txt} sister to {h_c1}, nested with {p1_txt}; {h_c2} outside)",
            "alternative_explanations": f"ancestral duplication predating ({p1_txt}, {h_label}, {p2_txt}); ILS; gene tree error",
            "evidence_level": "exploratory_topology_clue",
        },
        "T6": {
            "template": f"((({p1_txt}, {p2_txt}), {h_c1}), {h_c2})",
            "biological_interpretation": f"nested_parent_clade (({p1_txt}, {p2_txt}) clade sister to {h_c1}; {h_c2} outside)",
            "alternative_explanations": "parent-clade sisterhood; ILS; deep coalescence; rooting/tree error",
            "evidence_level": "exploratory_topology_clue",
        },
        "Multi_gene_H_clade": {
            "template": f"({h_label} clade >=3 genes)",
            "biological_interpretation": f"single pure {h_label} clade with >=3 target genes (not collapsed into strict 2-gene T4)",
            "alternative_explanations": "tandem array; nested lineage-specific duplications; annotation splitting",
            "evidence_level": "complex_copy_structure",
        },
        "Other_both_P1": {
            "template": f"(({p1_txt}, {h_c1}), ({p1_txt}, {h_c2}))",
            "biological_interpretation": f"both_copies_sister_to_same_parent (both {h_c1} and {h_c2} sister to {p1_txt}; duplication predating {p1_txt}-{h_label} split)",
            "alternative_explanations": "shared ancestral WGD; paralogy",
            "evidence_level": "exploratory_topology_clue",
        },
        "Other_both_P2": {
            "template": f"(({p2_txt}, {h_c1}), ({p2_txt}, {h_c2}))",
            "biological_interpretation": f"both_copies_sister_to_same_parent (both {h_c1} and {h_c2} sister to {p2_txt}; duplication predating {p2_txt}-{h_label} split)",
            "alternative_explanations": "shared ancestral WGD; paralogy",
            "evidence_level": "exploratory_topology_clue",
        },
        "Other_polytomy_at_LCA": {
            "template": "polytomy_at_LCA",
            "biological_interpretation": "unresolved multifurcation at duplication LCA",
            "alternative_explanations": "low phylogenetic signal; collapsed short branches",
            "evidence_level": "unresolved",
        },
        "Other_polytomy_at_sister": {
            "template": "polytomy_at_sister",
            "biological_interpretation": "unresolved multifurcation at direct sister node",
            "alternative_explanations": "low phylogenetic signal; collapsed short branches",
            "evidence_level": "unresolved",
        },
        "Other_polytomy_at_nested_node": {
            "template": "polytomy_at_nested_node",
            "biological_interpretation": "unresolved multifurcation at nested intermediate or parent clade node",
            "alternative_explanations": "low phylogenetic signal; collapsed short branches",
            "evidence_level": "unresolved",
        },
        "Other_complex": {
            "template": "other_complex",
            "biological_interpretation": "other topology not matching T1-T6",
            "alternative_explanations": "extra lineages; complex paralogy; reticulation",
            "evidence_level": "unresolved",
        },
        "Filtered_low_copy_support": {
            "template": "filtered_low_copy_support", "biological_interpretation": "weak or missing target copy support",
            "alternative_explanations": "unresolved copy clade", "evidence_level": "filtered",
        },
        "Excluded_copy_structure": {
            "template": "unresolved_copies", "biological_interpretation": "two homologous target copies not established",
            "alternative_explanations": "copy loss or extra paralogs", "evidence_level": "unresolved",
        },
        "Filtered_low_LCA_support": {
            "template": "filtered_low_LCA_support",
            "biological_interpretation": "duplication LCA support below --sister_support (or missing in labeled tree)",
            "alternative_explanations": "weak phylogenetic signal",
            "evidence_level": "filtered",
        },
        "Filtered_low_sister_support": {
            "template": "filtered_low_sister_support",
            "biological_interpretation": "sister, nested, or parent-clade node support below --sister_support (or missing)",
            "alternative_explanations": "weak phylogenetic signal",
            "evidence_level": "filtered",
        },
    }


def _read_dna_alignment_strict(path: Path) -> Tuple[Optional[Dict[str, np.ndarray]], Optional[str], int]:
    """Strictly read an equal-length DNA FASTA alignment into uint8 arrays.

    Returns ``(seqs_dict, error_reason, alignment_length)``.
    Never silently overwrites duplicate IDs, truncates unequal lengths, or
    accepts protein characters.
    """
    if not path.exists():
        return None, STATUS_MISSING_ALIGNMENT, 0
    if not path.is_file() or path.stat().st_size == 0:
        return None, "empty_alignment_file", 0

    raw_seqs: Dict[str, List[bytes]] = {}
    cur_id: Optional[str] = None
    try:
        with path.open("rb") as fh:
            for raw in fh:
                line = raw.strip()
                if not line:
                    continue
                if line.startswith(b">"):
                    header = line[1:].strip()
                    if not header:
                        return None, "empty_fasta_header", 0
                    # Support IDs with spaces if full header matches, else first token;
                    # first check exact stripped header token logic: standard FASTA ID is first whitespace token
                    # unless tab-separated; preserve full header if no whitespace, else first token
                    gid = header.split(None, 1)[0].decode("utf-8", errors="replace")
                    if gid in raw_seqs:
                        return None, f"duplicate_fasta_id:{gid}", 0
                    raw_seqs[gid] = []
                    cur_id = gid
                elif cur_id is not None:
                    raw_seqs[cur_id].append(line.upper())
                else:
                    return None, "malformed_fasta_no_header", 0
    except OSError:
        return None, "unreadable_alignment_file", 0

    if not raw_seqs:
        return None, "empty_alignment_file", 0

    seqs: Dict[str, np.ndarray] = {}
    lengths: Set[int] = set()
    for gid, chunks in raw_seqs.items():
        joined = b"".join(chunks)
        if not joined:
            return None, f"empty_sequence:{gid}", 0
        arr = np.frombuffer(joined, dtype=np.uint8)
        if not bool(_DNA_ALLOWED_LUT[arr].all()):
            return None, f"invalid_dna_characters:{gid}", 0
        seqs[gid] = arr
        lengths.add(int(arr.size))

    if len(lengths) != 1:
        return None, f"unequal_alignment_length:{min(lengths)}..{max(lengths)}", 0

    return seqs, None, next(iter(lengths))


def _pick_representative_gene(
    preferred_genes: Sequence[str],
    fallback_genes: Sequence[str],
    seqs: Dict[str, np.ndarray],
    dist_map: Optional[Dict[str, float]] = None,
) -> Tuple[Optional[str], str]:
    """Select a traceable representative gene: prefer phylogenetic direct-sister
    genes (or nearest tree distance), breaking ties by valid ACGT base count,
    then lexicographically by gene ID.
    """
    dm = dist_map or {}

    def _choose(pool: Sequence[str]) -> Optional[str]:
        present = [g for g in pool if g in seqs and _DNA_ACGT_LUT[seqs[g]].any()]
        if not present:
            return None
        # Minimize tree distance (if available), then maximize ACGT count, then lexicographic ID
        return min(
            present,
            key=lambda g: (
                round(dm.get(g, 0.0), 9),
                -int(_DNA_ACGT_LUT[seqs[g]].sum()),
                g,
            ),
        )

    g = _choose(preferred_genes)
    if g is not None:
        return g, "direct_sister_or_nearest"
    g = _choose(fallback_genes)
    if g is not None:
        return g, "unit_fallback"
    return None, "missing"


def _extract_ungapped_mask(
    a_o: np.ndarray, a_p1: np.ndarray, a_h: np.ndarray, a_p2: np.ndarray
) -> np.ndarray:
    """Return boolean mask of columns where all 4 sequences have A/C/G/T (equal-length verified)."""
    if not (a_o.size == a_p1.size == a_h.size == a_p2.size):
        raise ValueError("Unequal alignment array lengths passed to _extract_ungapped_mask")
    if a_o.size == 0:
        return np.zeros(0, dtype=np.bool_)
    return _DNA_ACGT_LUT[a_o] & _DNA_ACGT_LUT[a_p1] & _DNA_ACGT_LUT[a_h] & _DNA_ACGT_LUT[a_p2]


def _site_pattern_22_counts(
    o: np.ndarray, p1: np.ndarray, h: np.ndarray, p2: np.ndarray
) -> Dict[str, int]:
    """Count the three 2:2 biallelic site patterns and total variable sites across (O, P1, H, P2).

    Definitions (fixed order O, P1, H, P2):
      X  = O_eq_P1_and_H_eq_P2 : O == P1 != H == P2
      Y  = O_eq_H_and_P1_eq_P2 : O == H  != P1 == P2
      Zp = O_eq_P2_and_P1_eq_H : O == P2 != P1 == H
    """
    o_eq_p1 = o == p1
    h_eq_p2 = h == p2
    o_eq_h = o == h
    p1_eq_p2 = p1 == p2
    o_eq_p2 = o == p2
    p1_eq_h = p1 == h
    not_all_eq = ~(o_eq_p1 & h_eq_p2 & o_eq_h)
    x = int(np.sum(o_eq_p1 & h_eq_p2 & not_all_eq))
    y = int(np.sum(o_eq_h & p1_eq_p2 & not_all_eq))
    zp = int(np.sum(o_eq_p2 & p1_eq_h & not_all_eq))
    var = int(np.sum(not_all_eq))
    return {
        "O_eq_P1_and_H_eq_P2": x,
        "O_eq_H_and_P1_eq_P2": y,
        "O_eq_P2_and_P1_eq_H": zp,
        "informative_22_sites": x + y + zp,
        "variable_sites": var,
    }


def _site_pattern_metrics(pats: Dict[str, int], total_sites: int) -> dict:
    """Compute standardized effect size Delta, informative fraction, and pattern status."""
    x = int(pats["O_eq_P1_and_H_eq_P2"])
    y = int(pats["O_eq_H_and_P1_eq_P2"])
    zp = int(pats["O_eq_P2_and_P1_eq_H"])
    inf22 = x + y + zp
    info_frac = (inf22 / total_sites) if total_sites > 0 else None
    if inf22 == 0:
        delta = None
        distorted = False
        status = STATUS_NO_INFORMATIVE_SITES
    else:
        delta = (y - max(x, zp)) / float(inf22)
        # Y groups H with the outgroup.  The warning is only a
        # diagnostic for an ordering anomaly, not a significance test.  Equal
        # counts are therefore not flagged.
        distorted = y > max(x, zp)
        status = "distorted_Y_dominant" if distorted else "normal_ordering"
    return {
        "O_eq_P1_and_H_eq_P2": x,
        "O_eq_H_and_P1_eq_P2": y,
        "O_eq_P2_and_P1_eq_H": zp,
        "informative_22_sites": inf22,
        "variable_sites": int(pats.get("variable_sites", inf22)),
        "informative_site_fraction": info_frac,
        "delta": delta,
        "site_pattern_distortion_warning": distorted,
        "pattern_status": status,
    }


def _bootstrap_delta_ci(
    unit_triplets: Sequence[Tuple[int, int, int]],
    n_boot: int = 500,
    seed: int = 1,
) -> dict:
    """Family/block-level bootstrap 95% percentile CI for Delta = (Y - max(X, Zp)) / (X + Y + Zp)."""
    n_units = len(unit_triplets)
    if n_units == 0:
        return {
            "n_resample_units": 0,
            "n_boot": n_boot,
            "delta_observed": None,
            "delta_ci_low": None,
            "delta_ci_high": None,
            "delta_positive_frac": None,
        }
    arr = np.asarray(unit_triplets, dtype=np.int64)  # shape (n_units, 3): X, Y, Zp
    tot = arr.sum(axis=0)
    denom_obs = int(tot.sum())
    if denom_obs == 0:
        return {
            "n_resample_units": n_units,
            "n_boot": n_boot,
            "delta_observed": None,
            "delta_ci_low": None,
            "delta_ci_high": None,
            "delta_positive_frac": None,
        }
    delta_obs = float((tot[1] - max(tot[0], tot[2])) / denom_obs)
    if n_units == 1:
        return dict(n_resample_units=1, n_boot=0, delta_observed=delta_obs, delta_ci_low=None,
                    delta_ci_high=None, delta_positive_frac=None)
    rng = np.random.default_rng(seed)
    sums = np.array([arr[rng.integers(0,n_units,size=n_units)].sum(axis=0) for _ in range(n_boot)])
    denoms = sums.sum(axis=1)
    valid_mask = denoms > 0
    if not np.any(valid_mask):
        return {
            "n_resample_units": n_units,
            "n_boot": n_boot,
            "delta_observed": delta_obs,
            "delta_ci_low": None,
            "delta_ci_high": None,
            "delta_positive_frac": None,
        }
    s_ok = sums[valid_mask]
    d_ok = denoms[valid_mask].astype(np.float64)
    deltas = (s_ok[:, 1] - np.maximum(s_ok[:, 0], s_ok[:, 2])) / d_ok
    lo, hi = np.percentile(deltas, [2.5, 97.5])
    pos_frac = float(np.mean(deltas > 0))
    return {
        "n_resample_units": n_units,
        "n_boot": n_boot,
        "delta_observed": delta_obs,
        "delta_ci_low": float(lo),
        "delta_ci_high": float(hi),
        "delta_positive_frac": pos_frac,
    }


def _evaluate_hyde_triple(res: Optional[dict]) -> Tuple[str, bool, Optional[float], Optional[float], Optional[float], Optional[float]]:
    """Validate one phyde triple result using hybrid_workflow.valid & tail_probability."""
    if res is None:
        return STATUS_UNTESTABLE, False, None, None, None, None
    try:
        z = float(res["Zscore"])
        p = float(res["Pvalue"])
        g = float(res["Gamma"])
    except (TypeError, ValueError, KeyError, OverflowError):
        return STATUS_INVALID_ESTIMATE, False, None, None, None, None
    t_dict = {"Zscore": z, "Pvalue": p, "Gamma": g}
    is_valid = bool(
        _wf_valid(t_dict)
        and math.isfinite(p)
        and math.isfinite(g)
    )
    p_tail = _wf_tail_probability(t_dict) if is_valid else None
    z_out = z if math.isfinite(z) else None
    p_out = p if math.isfinite(p) else None
    g_out = g if math.isfinite(g) else None
    status = STATUS_VALID if is_valid else STATUS_INVALID_ESTIMATE
    return status, is_valid, z_out, p_out, g_out, p_tail


def _run_phyde_arrays(
    o: np.ndarray,
    p1: np.ndarray,
    h: np.ndarray,
    p2: np.ndarray,
    o_name: str,
    p1_name: str,
    h_name: str,
    p2_name: str,
    min_sites: int = MIN_SITES_FOR_HYDE,
) -> List[dict]:
    """Run phyde on 4 equal-length uint8 ACGT arrays with strict pre- and post-checks (P0-01)."""
    nsites = int(o.size)
    pats = _site_pattern_22_counts(o, p1, h, p2) if nsites > 0 else {
        "O_eq_P1_and_H_eq_P2": 0,
        "O_eq_H_and_P1_eq_P2": 0,
        "O_eq_P2_and_P1_eq_H": 0,
        "informative_22_sites": 0,
        "variable_sites": 0,
    }
    triples = (
        (p1_name, h_name, p2_name, "target_H"),
        (h_name, p1_name, p2_name, "swap_P1_as_H"),
        (p1_name, p2_name, h_name, "swap_P2_as_H"),
    )

    missing_site_patterns = {col: None for col in HYDE_SITE_PATTERN_FIELDS}

    if nsites < min_sites:
        return [
            {
                "Outgroup": o_name,
                "P1": a,
                "Hybrid": hyb,
                "P2": b,
                "direction_role": role,
                "sites": nsites,
                "variable_sites": pats["variable_sites"],
                "informative_22_sites": pats["informative_22_sites"],
                "status": STATUS_INSUFFICIENT_SITES,
                "valid": False,
                "Zscore": None,
                "Pvalue": None,
                "Gamma": None,
                "P_tail": None,
                "log_p_tail": None,
                **missing_site_patterns,
            }
            for a, hyb, b, role in triples
        ]

    if pats["informative_22_sites"] == 0 or pats["variable_sites"] == 0:
        return [
            {
                "Outgroup": o_name,
                "P1": a,
                "Hybrid": hyb,
                "P2": b,
                "direction_role": role,
                "sites": nsites,
                "variable_sites": pats["variable_sites"],
                "informative_22_sites": pats["informative_22_sites"],
                "status": STATUS_NO_INFORMATIVE_SITES,
                "valid": False,
                "Zscore": None,
                "Pvalue": None,
                "Gamma": None,
                "P_tail": None,
                "log_p_tail": None,
                **missing_site_patterns,
            }
            for a, hyb, b, role in triples
        ]

    try:
        import phyde as hd
    except ImportError as exc:
        raise InputError("Install phyde to run --hyde") from exc
    # Internal tokens prevent whitespace or long lineage labels from changing
    # PHYLIP parsing. Export the original names and preserve parent orientation.
    labels = {o_name:"O", p1_name:"A", h_name:"B", p2_name:"C"}
    if len(labels) != 4:
        raise InputError("HyDe requires four distinct role labels")
    with tempfile.TemporaryDirectory() as td:
        td_p = Path(td)
        phy_p = td_p / "aln.phy"
        imap_p = td_p / "imap.txt"
        with phy_p.open("wb") as fh:
            fh.write(f"4 {nsites}\n".encode("ascii"))
            for name, arr in ((o_name, o), (p1_name, p1), (h_name, h), (p2_name, p2)):
                fh.write(f"{labels[name]} ".encode("ascii"))
                fh.write(arr.tobytes())
                fh.write(b"\n")
        imap_p.write_text("O\tO\nA\tA\nB\tB\nC\tC\n", encoding="ascii")
        dat = hd.HydeData(str(phy_p), str(imap_p), "O", 4, 4, nsites, quiet=True)
        out = []
        for a, hyb, b, role in triples:
            res = dat.test_triple(labels[a], labels[hyb], labels[b])
            status, is_valid, z_out, p_out, g_out, p_tail = _evaluate_hyde_triple(res)
            site_patterns = _extract_hyde_site_patterns(res)
            out.append({
                "Outgroup": o_name,
                "P1": a,
                "Hybrid": hyb,
                "P2": b,
                "direction_role": role,
                "sites": nsites,
                "variable_sites": pats["variable_sites"],
                "informative_22_sites": pats["informative_22_sites"],
                "status": status,
                "valid": is_valid,
                "Zscore": z_out,
                "Pvalue": p_out,
                "Gamma": g_out,
                "P_tail": p_tail,
                "log_p_tail": (float(log_ndtr(-z_out)) if p_tail == 0.0 else math.log(p_tail)) if is_valid else None,
                **site_patterns,
            })
        return out


def _select_representative_units(
    all_candidate_units: List[dict],
) -> Tuple[List[dict], List[dict]]:
    """Deterministically select one representative unit per OG using a topology-agnostic rule:
    (-n_unit_species, -n_unit_leaves, unit_id).

    Returns ``(selected_units, unit_selection_audit_rows)``.
    """
    by_og: Dict[str, List[dict]] = defaultdict(list)
    for rec in all_candidate_units:
        by_og[rec["og_id"]].append(rec)

    selected: List[dict] = []
    audit_rows: List[dict] = []
    for og_id in sorted(by_og):
        recs = sorted(
            by_og[og_id],
            key=lambda r: (-int(r["n_unit_species"]), -int(r["n_unit_leaves"]), r["unit_id"]),
        )
        for rank, r in enumerate(recs, 1):
            keep = rank == 1
            reason = "" if keep else "non_representative_multi_unit_og"
            r["selected_for_stage2"] = keep
            r["exclusion_reason"] = reason
            if keep:
                selected.append(r)
            audit_rows.append({
                "og_id": og_id,
                "unit_id": r["unit_id"],
                "unit_idx": r["unit_idx"],
                "topo_class": r["topo_class"],
                "n_unit_species": r["n_unit_species"],
                "n_unit_leaves": r["n_unit_leaves"],
                "rank_within_og": rank,
                "selected_for_stage2": str(keep),
                "selection_rule": "max_species_then_max_leaves_then_unit_id",
                "exclusion_reason": reason,
            })
    return selected, audit_rows


def _write_primary_alignment(directory, batch, ogs, blocks, labels, arrays):
    """Save the actual quartet matrix and map its columns back to representative units."""
    directory.mkdir(exist_ok=True)
    path = directory / f"group_{batch:03d}.fasta"
    digest = hashlib.sha256()
    with path.open("xb") as stream:
        for label, sequence in zip(labels, arrays, strict=True):
            # A FASTA reader often stops at the first space in a species ID.
            header = f">{quote(label, safe='')}\n".encode("ascii")
            for chunk in (header, memoryview(sequence), b"\n"):
                stream.write(chunk)
                digest.update(chunk)

    start = 1
    checksum = digest.hexdigest()
    for order, og in enumerate(ogs, 1):
        block = blocks[og]
        end = start + block["concat_cols"] - 1
        yield {
            "batch": batch, "file": path.name, "format": "FASTA", "sha256": checksum,
            "sites": arrays[0].size, "n_families": len(ogs),
            **dict(zip(HYDE_SPECIES_COLUMNS, labels, strict=True)),
            "order": order, "og_id": og, "unit_id": block["rec"]["unit_id"],
            "start": start, "end": end, "copy1_cols": block["copy1_cols"],
            "copy2_cols": block["copy2_cols"],
        }
        start = end + 1


def _run_stage2_hyde(
    selected_candidates: List[dict],
    seq_path_dic: Dict[str, str],
    outgroup_label: str,
    p1_label: str,
    h_label: str,
    p2_label: str,
    prescreen_dir: Path,
    alignment_dir: Path,
    split_groups: int = 5,
    seed: int = 1,
    n_boot: int = 500,
    gene_blocks: Optional[Dict[str, str]] = None,
    compare_outgroups: Optional[Sequence[str]] = None,
    outgroup_genes_by_og: Optional[Dict[str, Dict[str, List[str]]]] = None,
) -> dict:
    """Run Stage-2 two-copy quartet HyDe on eligible_2copy, external_sisters,
    and T1_only_diagnostic arms, with strict alignment QC, site accounting,
    linkage-block aware batching, Holm/partial-conjunction summaries, and 2:2
    bootstrap diagnostics.
    """
    og_blocks: Dict[str, dict] = {}
    aln_qc_rows: List[dict] = []
    fam_assign_rows: List[dict] = []
    alignment_rows: List[dict] = []
    labels = (outgroup_label, p1_label, h_label, p2_label)

    for rec in selected_candidates:
        og = rec["og_id"]
        if og not in seq_path_dic:
            aln_qc_rows.append({
                "og_id": og,
                "unit_id": rec["unit_id"],
                "topo_class": rec["topo_class"],
                "alignment_path": "",
                "status": STATUS_MISSING_ALIGNMENT,
                "raw_alignment_cols": 0,
                "copy1_cols": 0,
                "copy2_cols": 0,
                "shared_original_positions": 0,
                "unique_original_positions": 0,
                "concat_cols": 0,
                "informative_22_sites": 0,
                "included_in_stage2": "False",
                "reason": "og_not_in_seq_list",
            })
            continue

        aln_path = Path(seq_path_dic[og])
        seqs, err, raw_len = _read_dna_alignment_strict(aln_path)
        if err is not None or seqs is None:
            aln_qc_rows.append({
                "og_id": og,
                "unit_id": rec["unit_id"],
                "topo_class": rec["topo_class"],
                "alignment_path": str(aln_path),
                "status": err or STATUS_MISSING_ALIGNMENT,
                "raw_alignment_cols": raw_len,
                "copy1_cols": 0,
                "copy2_cols": 0,
                "shared_original_positions": 0,
                "unique_original_positions": 0,
                "concat_cols": 0,
                "informative_22_sites": 0,
                "included_in_stage2": "False",
                "reason": err or STATUS_MISSING_ALIGNMENT,
            })
            continue

        g_h1, b_h1 = _pick_representative_gene(rec["c1_genes"], rec["c1_genes"], seqs)
        g_h2, b_h2 = _pick_representative_gene(rec["c2_genes"], rec["c2_genes"], seqs)
        g_p1, b_p1 = _pick_representative_gene(
            rec.get("p1_preferred_genes", ()), rec["p1_genes"], seqs, rec.get("p1_dist_map")
        )
        g_p2, b_p2 = _pick_representative_gene(
            rec.get("p2_preferred_genes", ()), rec["p2_genes"], seqs, rec.get("p2_dist_map")
        )
        g_o, b_o = _pick_representative_gene(
            rec["out_genes"], rec["out_genes"], seqs, rec.get("out_dist_map")
        )

        if not (g_h1 and g_h2 and g_p1 and g_p2 and g_o):
            missing_roles = [
                role for role, g in (("H1", g_h1), ("H2", g_h2), ("P1", g_p1), ("P2", g_p2), ("O", g_o)) if not g
            ]
            aln_qc_rows.append({
                "og_id": og,
                "unit_id": rec["unit_id"],
                "topo_class": rec["topo_class"],
                "alignment_path": str(aln_path),
                "status": STATUS_NO_CALLABLE_COPY,
                "raw_alignment_cols": raw_len,
                "copy1_cols": 0,
                "copy2_cols": 0,
                "shared_original_positions": 0,
                "unique_original_positions": 0,
                "concat_cols": 0,
                "informative_22_sites": 0,
                "included_in_stage2": "False",
                "reason": "missing_genes:" + ",".join(missing_roles),
            })
            continue

        m1 = _extract_ungapped_mask(seqs[g_o], seqs[g_p1], seqs[g_h1], seqs[g_p2])
        m2 = _extract_ungapped_mask(seqs[g_o], seqs[g_p1], seqs[g_h2], seqs[g_p2])
        c1_cols = int(m1.sum())
        c2_cols = int(m2.sum())
        shared_pos = int((m1 & m2).sum())
        unique_pos = int((m1 | m2).sum())
        concat_cols = c1_cols + c2_cols

        if not c1_cols or not c2_cols:
            aln_qc_rows.append({
                "og_id": og,
                "unit_id": rec["unit_id"],
                "topo_class": rec["topo_class"],
                "alignment_path": str(aln_path),
                "status": STATUS_INSUFFICIENT_SITES,
                "raw_alignment_cols": raw_len,
                "copy1_cols": c1_cols, "copy2_cols": c2_cols,
                "shared_original_positions": shared_pos, "unique_original_positions": unique_pos,
                "concat_cols": concat_cols, "informative_22_sites": 0, "included_in_stage2": "False",
                "reason": "single_copy_only_sites" if concat_cols else "zero_complete_acgt_columns",
            })
            continue

        so = np.concatenate([seqs[g_o][m1], seqs[g_o][m2]])
        sp1 = np.concatenate([seqs[g_p1][m1], seqs[g_p1][m2]])
        sh = np.concatenate([seqs[g_h1][m1], seqs[g_h2][m2]])
        sp2 = np.concatenate([seqs[g_p2][m1], seqs[g_p2][m2]])
        og_pats = _site_pattern_22_counts(so, sp1, sh, sp2)
        qc_note = "single_copy_only_sites" if (c1_cols == 0 or c2_cols == 0) else "ok"

        og_blocks[og] = {
            "rec": rec,
            "topo_class": rec["topo_class"],
            "arrays": (so, sp1, sh, sp2),
            "pats": og_pats,
            "raw_len": raw_len,
            "copy1_cols": c1_cols,
            "copy2_cols": c2_cols,
            "shared_pos": shared_pos,
            "unique_pos": unique_pos,
            "concat_cols": concat_cols,
            "genes": {"H1": g_h1, "H2": g_h2, "P1": g_p1, "P2": g_p2, "O": g_o},
            "basis": {"H1": b_h1, "H2": b_h2, "P1": b_p1, "P2": b_p2, "O": b_o},
            "seqs_path": aln_path,
            "m1": m1,
            "m2": m2,
        }
        aln_qc_rows.append({
            "og_id": og,
            "unit_id": rec["unit_id"],
            "topo_class": rec["topo_class"],
            "alignment_path": str(aln_path),
            "status": STATUS_VALID if og_pats["informative_22_sites"] > 0 else STATUS_NO_INFORMATIVE_SITES,
            "raw_alignment_cols": raw_len,
            "copy1_cols": c1_cols,
            "copy2_cols": c2_cols,
            "shared_original_positions": shared_pos,
            "unique_original_positions": unique_pos,
            "concat_cols": concat_cols,
            "informative_22_sites": og_pats["informative_22_sites"],
            "included_in_stage2": "True",
            "reason": qc_note,
        })

    # Write alignment_qc.tsv always when Stage-2 is attempted
    if aln_qc_rows:
        with (prescreen_dir / "alignment_qc.tsv").open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(aln_qc_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(aln_qc_rows)

    else:
        (prescreen_dir / "alignment_qc.tsv").write_text(
            "og_id\tunit_id\ttopo_class\talignment_path\tstatus\traw_alignment_cols\tcopy1_cols\tcopy2_cols\t"
            "shared_original_positions\tunique_original_positions\tconcat_cols\tinformative_22_sites\tincluded_in_stage2\treason\n",
            encoding="utf-8")

    # Build linkage-aware resampling units if --gene_blocks is supplied
    genes_by_fam = {og: info['rec']['family_genes'] for og, info in og_blocks.items()}
    fam_to_block = _wf_family_units(genes_by_fam, gene_blocks or {}) if og_blocks else {}

    arms = {
        "eligible_2copy": sorted(og_blocks.keys()),
        "external_sisters": sorted(
            og for og, info in og_blocks.items() if info["topo_class"] in _EXTERNAL_TOPOS
        ),
        "T1_only_diagnostic": sorted(
            og for og, info in og_blocks.items() if info["topo_class"] == "T1"
        ),
    }
    arm_roles = {
        "eligible_2copy": "primary_exploratory_all_eligible_2copy",
        "external_sisters": "exploratory_external_sister_subset",
        "T1_only_diagnostic": "diagnostic_tree_selected_T1_only",
    }

    hyde_rows: List[dict] = []
    pattern_rows: List[dict] = []
    boot_rows: List[dict] = []
    batch_summary_rows: List[dict] = []
    stage2_arms: dict = {}
    n_valid_total = 0
    n_invalid_total = 0

    for arm_name, ogs in arms.items():
        if not ogs:
            stage2_arms[arm_name] = {
                "arm_role": arm_roles[arm_name],
                "n_families": 0,
                "n_resample_units": 0,
                "raw_alignment_cols": 0,
                "concat_cols": 0,
                "shared_original_positions": 0,
                "unique_original_positions": 0,
                "copy1_cols": 0,
                "copy2_cols": 0,
                "complete_quartets": 0,
                "total_sites": 0,
                "status": STATUS_UNTESTABLE,
                "site_patterns": {},
                "site_pattern_distortion_warning": False,
                "bootstrap_delta": {},
                "pooled": [],
                "batch_summary": [],
            }
            continue

        # Site-balanced deterministic batch assignment (P1-09)
        arm_weights = {og: og_blocks[og]["concat_cols"] for og in ogs}
        arm_units = {og: fam_to_block[og] for og in ogs}
        k_batches = max(1, int(split_groups))
        batch_assign = _wf_partition(arm_weights, arm_units, k_batches, seed)

        for og in ogs:
            info = og_blocks[og]
            fam_assign_rows.append({
                "arm": arm_name,
                "og_id": og,
                "unit_id": info["rec"]["unit_id"],
                "topo_class": info["topo_class"],
                "resample_unit": arm_units[og],
                "batch": batch_assign.get(og, 1),
                "H1_gene": info["genes"]["H1"],
                "H2_gene": info["genes"]["H2"],
                "P1_gene": info["genes"]["P1"],
                "P2_gene": info["genes"]["P2"],
                "O_gene": info["genes"]["O"],
                "P1_selection_basis": info["basis"]["P1"],
                "P2_selection_basis": info["basis"]["P2"],
                "O_selection_basis": info["basis"]["O"],
                "copy1_cols": info["copy1_cols"],
                "copy2_cols": info["copy2_cols"],
                "shared_original_positions": info["shared_pos"],
                "concat_cols": info["concat_cols"],
            })

        so = np.concatenate([og_blocks[og]["arrays"][0] for og in ogs])
        sp1 = np.concatenate([og_blocks[og]["arrays"][1] for og in ogs])
        sh = np.concatenate([og_blocks[og]["arrays"][2] for og in ogs])
        sp2 = np.concatenate([og_blocks[og]["arrays"][3] for og in ogs])

        raw_cols_sum = sum(og_blocks[og]["raw_len"] for og in ogs)
        concat_cols_sum = int(so.size)
        shared_pos_sum = sum(og_blocks[og]["shared_pos"] for og in ogs)
        unique_pos_sum = sum(og_blocks[og]["unique_pos"] for og in ogs)
        c1_cols_sum = sum(og_blocks[og]["copy1_cols"] for og in ogs)
        c2_cols_sum = sum(og_blocks[og]["copy2_cols"] for og in ogs)
        complete_quartets = sum(
            (1 if og_blocks[og]["copy1_cols"] > 0 else 0) + (1 if og_blocks[og]["copy2_cols"] > 0 else 0)
            for og in ogs
        )

        pats_raw = _site_pattern_22_counts(so, sp1, sh, sp2)
        pats = _site_pattern_metrics(pats_raw, concat_cols_sum)

        # Aggregate 2:2 counts by resampling unit (OG or linkage block) for bootstrap CI (P1-10)
        by_ru: Dict[str, List[int]] = defaultdict(lambda: [0, 0, 0])
        for og in ogs:
            ru = arm_units[og]
            p_og = og_blocks[og]["pats"]
            by_ru[ru][0] += p_og["O_eq_P1_and_H_eq_P2"]
            by_ru[ru][1] += p_og["O_eq_H_and_P1_eq_P2"]
            by_ru[ru][2] += p_og["O_eq_P2_and_P1_eq_H"]
        ru_triplets = [tuple(by_ru[ru]) for ru in sorted(by_ru)]
        boot_ci = _bootstrap_delta_ci(ru_triplets, n_boot=n_boot, seed=seed)

        pattern_rows.append({
            "arm": arm_name,
            "outgroup": outgroup_label,
            "n_families": len(ogs),
            "n_resample_units": len(ru_triplets),
            "total_sites": concat_cols_sum,
            "unique_original_positions": unique_pos_sum,
            "shared_original_positions": shared_pos_sum,
            "O_eq_P1_and_H_eq_P2": pats["O_eq_P1_and_H_eq_P2"],
            "O_eq_H_and_P1_eq_P2": pats["O_eq_H_and_P1_eq_P2"],
            "O_eq_P2_and_P1_eq_H": pats["O_eq_P2_and_P1_eq_H"],
            "informative_22_sites": pats["informative_22_sites"],
            "informative_site_fraction": _fmt_opt_float(pats["informative_site_fraction"], ".6f"),
            "Delta": _fmt_opt_float(pats["delta"], ".6f"),
            "Delta_CI_low": _fmt_opt_float(boot_ci["delta_ci_low"], ".6f"),
            "Delta_CI_high": _fmt_opt_float(boot_ci["delta_ci_high"], ".6f"),
            "pattern_status": pats["pattern_status"],
            "site_pattern_distortion_warning": str(pats["site_pattern_distortion_warning"]),
        })
        boot_rows.append({
            "arm": arm_name,
            "outgroup": outgroup_label,
            "n_families": len(ogs),
            "n_resample_units": boot_ci["n_resample_units"],
            "n_boot": boot_ci["n_boot"],
            "seed": seed,
            "Delta_observed": _fmt_opt_float(boot_ci["delta_observed"], ".6f"),
            "Delta_CI_low": _fmt_opt_float(boot_ci["delta_ci_low"], ".6f"),
            "Delta_CI_high": _fmt_opt_float(boot_ci["delta_ci_high"], ".6f"),
            "Delta_positive_frac": _fmt_opt_float(boot_ci["delta_positive_frac"], ".4f"),
        })

        if pats["site_pattern_distortion_warning"]:
            logger.warning(
                "[Hybrid_Tracer][Prescreen][Stage2] %s: O=%s & %s=%s (%d) exceeds both %s=%s (%d) and %s=%s (%d) "
                "(Delta=%.4f); site-pattern ordering anomaly detected (may reflect outgroup distance, rate "
                "heterogeneity, paralogy, or misspecified topology).",
                arm_name,
                h_label,
                p1_label,
                p2_label,
                pats["O_eq_H_and_P1_eq_P2"],
                h_label,
                p2_label,
                pats["O_eq_P1_and_H_eq_P2"],
                p1_label,
                h_label,
                pats["O_eq_P2_and_P1_eq_H"],
                pats["delta"] if pats["delta"] is not None else 0.0,
            )

        pooled_arrays = (so, sp1, sh, sp2)
        pooled = _run_phyde_arrays(*pooled_arrays, *labels)
        if arm_name == "eligible_2copy" and k_batches == 1:
            alignment_rows.extend(_write_primary_alignment(
                alignment_dir, 1, ogs, og_blocks, labels, pooled_arrays
            ))
        for item in pooled:
            if item["valid"]:
                n_valid_total += 1
            else:
                n_invalid_total += 1
            hyde_rows.append({
                "arm": arm_name,
                "scope": "pooled",
                "n_families": len(ogs),
                "unique_original_positions": unique_pos_sum,
                "shared_original_positions": shared_pos_sum,
                **item,
            })

        # Deterministic site-balanced batches + partial conjunction & Holm across 3 directions
        batch_tests_by_dir: Dict[Tuple[str, str, str], List[Optional[dict]]] = {
            (p1_label, h_label, p2_label): [],
            (h_label, p1_label, p2_label): [],
            (p1_label, p2_label, h_label): [],
        }
        for b in range(1, k_batches + 1):
            if k_batches == 1:
                for item in pooled:
                    key = (item['P1'], item['Hybrid'], item['P2'])
                    batch_tests_by_dir[key].append(item if item['valid'] else None)
                break
            b_ogs = [og for og in ogs if batch_assign.get(og) == b]
            if not b_ogs:
                for dkey in batch_tests_by_dir:
                    batch_tests_by_dir[dkey].append(None)
                continue
            b_so = np.concatenate([og_blocks[og]["arrays"][0] for og in b_ogs])
            b_sp1 = np.concatenate([og_blocks[og]["arrays"][1] for og in b_ogs])
            b_sh = np.concatenate([og_blocks[og]["arrays"][2] for og in b_ogs])
            b_sp2 = np.concatenate([og_blocks[og]["arrays"][3] for og in b_ogs])
            b_unique = sum(og_blocks[og]["unique_pos"] for og in b_ogs)
            b_shared = sum(og_blocks[og]["shared_pos"] for og in b_ogs)
            batch_arrays = (b_so, b_sp1, b_sh, b_sp2)
            b_items = _run_phyde_arrays(*batch_arrays, *labels)
            if arm_name == "eligible_2copy":
                alignment_rows.extend(_write_primary_alignment(
                    alignment_dir, b, b_ogs, og_blocks, labels, batch_arrays
                ))
            for item in b_items:
                if item["valid"]:
                    n_valid_total += 1
                else:
                    n_invalid_total += 1
                hyde_rows.append({
                    "arm": arm_name,
                    "scope": f"batch_{b}",
                    "n_families": len(b_ogs),
                    "unique_original_positions": b_unique,
                    "shared_original_positions": b_shared,
                    **item,
                })
                dkey = (item["P1"], item["Hybrid"], item["P2"])
                if item["valid"]:
                    batch_tests_by_dir[dkey].append({
                        "Zscore": item["Zscore"],
                        "Pvalue": item["Pvalue"],
                        "Gamma": item["Gamma"],
                    })
                else:
                    batch_tests_by_dir[dkey].append(None)

        comb_rows = []
        for (a, hyb, b_p), series in batch_tests_by_dir.items():
            c = _wf_combine(series)
            comb_rows.append({
                "arm": arm_name,
                "outgroup": outgroup_label,
                "P1": a,
                "Hybrid": hyb,
                "P2": b_p,
                "groups": c["groups"],
                "valid_groups": c["valid_groups"],
                "nominal_groups": c["nominal_groups"],
                "gamma_median": c["gamma_median"],
                "gamma_iqr": c["gamma_iqr"],
                "p_rep": c["p_rep"],
                "evidence_caveat": "exploratory_shared_OP1P2_pseudo_replication",
            })
        _wf_holm(comb_rows)
        batch_summary_rows.extend(comb_rows)

        arm_status = pooled[0]["status"] if pooled else STATUS_UNTESTABLE

        stage2_arms[arm_name] = {
            "arm_role": arm_roles[arm_name],
            "n_families": len(ogs),
            "n_resample_units": len(ru_triplets),
            "raw_alignment_cols": raw_cols_sum,
            "concat_cols": concat_cols_sum,
            "shared_original_positions": shared_pos_sum,
            "unique_original_positions": unique_pos_sum,
            "copy1_cols": c1_cols_sum,
            "copy2_cols": c2_cols_sum,
            "complete_quartets": complete_quartets,
            "total_sites": concat_cols_sum,
            "status": arm_status,
            "site_patterns": pats,
            "site_pattern_distortion_warning": pats["site_pattern_distortion_warning"],
            "bootstrap_delta": boot_ci,
            "pooled": pooled,
            "batch_summary": comb_rows,
        }

    # Write Stage-2 tables
    if alignment_rows:
        with (alignment_dir / "alignment_manifest.tsv").open("x", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=list(alignment_rows[0]), delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(alignment_rows)
    write_hyde_results_table(prescreen_dir / "hyde_stage2_results.tsv", hyde_rows)
    if pattern_rows:
        with (prescreen_dir / "hyde_stage2_site_patterns.tsv").open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(pattern_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(pattern_rows)
    if boot_rows:
        with (prescreen_dir / "site_pattern_bootstrap.tsv").open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(boot_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(boot_rows)
    if fam_assign_rows:
        with (prescreen_dir / "stage2_family_assignments.tsv").open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(fam_assign_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(fam_assign_rows)
    if batch_summary_rows:
        with (prescreen_dir / "stage2_batch_summary.tsv").open("w", encoding="utf-8", newline="") as fh:
            fields = list(batch_summary_rows[0].keys())
            w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
            w.writeheader()
            for row in batch_summary_rows:
                out_r = dict(row)
                for col in ("gamma_median", "gamma_iqr", "p_rep", "p_adjusted"):
                    out_r[col] = _fmt_opt_float(out_r.get(col), ".8g")
                w.writerow(out_r)

    # Optional paired multi-outgroup sensitivity comparison (P1-10)
    outgroup_sens_rows: List[dict] = []
    paired_genes = []
    if compare_outgroups and outgroup_genes_by_og and og_blocks:
        alt_list = [og_sp for og_sp in compare_outgroups if og_sp and og_sp != outgroup_label]
        for alt_o in alt_list:
            paired_by_arm: Dict[str, List[dict]] = defaultdict(list)
            for og, info in sorted(og_blocks.items()):
                alt_genes = outgroup_genes_by_og.get(og, {}).get(alt_o, [])
                if not alt_genes:
                    continue
                seqs, err, _ = _read_dna_alignment_strict(info["seqs_path"])
                if err or seqs is None:
                    continue
                g_alt, _ = _pick_representative_gene(alt_genes, alt_genes, seqs, info["rec"]["alt_dist"][alt_o])
                if not g_alt:
                    continue
                g_o = info["genes"]["O"]
                g_p1 = info["genes"]["P1"]
                g_p2 = info["genes"]["P2"]
                g_h1 = info["genes"]["H1"]
                g_h2 = info["genes"]["H2"]
                # Paired shared columns: valid in BOTH primary outgroup and alternative outgroup
                ma1 = info["m1"] & _DNA_ACGT_LUT[seqs[g_alt]]
                ma2 = info["m2"] & _DNA_ACGT_LUT[seqs[g_alt]]
                if not ma1.any() or not ma2.any():
                    continue
                paired_genes.append([og, info['rec']['unit_id'], outgroup_label, g_o, alt_o, g_alt, int(ma1.sum()), int(ma2.sum())])
                pair_item = {
                    "og": og,
                    "topo_class": info["topo_class"],
                    "o_prim": np.concatenate([seqs[g_o][ma1], seqs[g_o][ma2]]),
                    "o_alt": np.concatenate([seqs[g_alt][ma1], seqs[g_alt][ma2]]),
                    "p1": np.concatenate([seqs[g_p1][ma1], seqs[g_p1][ma2]]),
                    "h": np.concatenate([seqs[g_h1][ma1], seqs[g_h2][ma2]]),
                    "p2": np.concatenate([seqs[g_p2][ma1], seqs[g_p2][ma2]]),
                }
                paired_by_arm["eligible_2copy"].append(pair_item)
                if info["topo_class"] in _EXTERNAL_TOPOS:
                    paired_by_arm["external_sisters"].append(pair_item)
                if info["topo_class"] == "T1":
                    paired_by_arm["T1_only_diagnostic"].append(pair_item)

            for arm_name in ("eligible_2copy", "external_sisters", "T1_only_diagnostic"):
                items = paired_by_arm.get(arm_name, [])
                if not items:
                    continue
                p1_cat = np.concatenate([it["p1"] for it in items])
                h_cat = np.concatenate([it["h"] for it in items])
                p2_cat = np.concatenate([it["p2"] for it in items])
                for o_lbl, o_key in ((outgroup_label, "o_prim"), (alt_o, "o_alt")):
                    o_cat = np.concatenate([it[o_key] for it in items])
                    pats = _site_pattern_metrics(_site_pattern_22_counts(o_cat, p1_cat, h_cat, p2_cat), int(o_cat.size))
                    hyde_res = _run_phyde_arrays(o_cat, p1_cat, h_cat, p2_cat, o_lbl, p1_label, h_label, p2_label)
                    h_dir = next(r for r in hyde_res if r["direction_role"] == "target_H")
                    outgroup_sens_rows.append({
                        "comparison": f"{outgroup_label}_vs_{alt_o}",
                        "arm": arm_name,
                        "outgroup": o_lbl,
                        "paired_n_ogs": len(items),
                        "paired_sites": int(o_cat.size),
                        "X": pats["O_eq_P1_and_H_eq_P2"],
                        "Y": pats["O_eq_H_and_P1_eq_P2"],
                        "Zp": pats["O_eq_P2_and_P1_eq_H"],
                        "Delta": _fmt_opt_float(pats["delta"], ".6f"),
                        "distortion_warning": str(pats["site_pattern_distortion_warning"]),
                        "target_H_status": h_dir["status"],
                        "target_H_Z": _fmt_opt_float(h_dir["Zscore"], ".6f"),
                        "target_H_P": _fmt_opt_float(h_dir["Pvalue"], ".6g"),
                        "target_H_Gamma": _fmt_opt_float(h_dir["Gamma"], ".6f"),
                    })
        with (prescreen_dir / 'paired_outgroup_genes.tsv').open('w', newline='', encoding='utf-8') as fh:
            w = csv.writer(fh, delimiter='\t')
            w.writerow(['og_id','unit_id','primary','primary_gene','alternative','alternative_gene','H1_columns','H2_columns'])
            w.writerows(paired_genes)
        if outgroup_sens_rows:
            with (prescreen_dir / "outgroup_sensitivity.tsv").open("w", encoding="utf-8", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(outgroup_sens_rows[0].keys()), delimiter="\t")
                w.writeheader()
                w.writerows(outgroup_sens_rows)

    return {
        "arms": stage2_arms,
        "hyde_rows": hyde_rows,
        "n_valid_tests": n_valid_total,
        "n_invalid_tests": n_invalid_total,
        "n_candidate_ogs_attempted": len(selected_candidates),
        "n_ogs_with_usable_sites": len(og_blocks),
        "outgroup_sensitivity": outgroup_sens_rows,
    }
