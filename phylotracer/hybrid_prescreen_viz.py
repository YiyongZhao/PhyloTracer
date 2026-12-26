"""Optional publication-grade plotting (PNG/SVG) for Hybrid_Tracer."""
from __future__ import annotations

import csv
from pathlib import Path
from typing import List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

_STATUS_ONLY_TOKENS = frozenset({"", "na", "mixed", "outer", "unresolved", "none", "polytomy"})


def _save_both(fig, out_stem: Path) -> List[Path]:
    from phylotracer.figure_io import save_matplotlib_figure

    try:
        for axis in fig.axes:
            for coll in axis.collections:
                coll.set_rasterized(False)
        png_path, svg_path = save_matplotlib_figure(fig, out_stem, dpi=300, bbox_inches="tight")
        return [Path(png_path), Path(svg_path)]
    finally:
        plt.close(fig)


def _read_sister_pair_rows(spm_path: Path) -> List[Tuple[str, int]]:
    """Read valid ``row_kind=pair`` rows with real sister IDs from ``sister_pair_matrix.tsv``."""
    pairs: List[Tuple[str, int]] = []
    with spm_path.open(encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not reader.fieldnames:
            return pairs
        has_row_kind = "row_kind" in reader.fieldnames
        for row in reader:
            if has_row_kind:
                kind = (row.get("row_kind") or "").strip().lower()
                if kind != "pair":
                    continue
            sister_a = (row.get("sister_a") or "").strip()
            sister_b = (row.get("sister_b") or "").strip()
            if sister_a.lower() in _STATUS_ONLY_TOKENS or sister_b.lower() in _STATUS_ONLY_TOKENS:
                continue
            raw_count = (row.get("count") or "").strip()
            try:
                cnt = int(raw_count)
            except (TypeError, ValueError):
                continue
            if cnt <= 0:
                continue
            pairs.append((f"{sister_a} / {sister_b}", cnt))
    pairs.sort(key=lambda item: (-item[1], item[0]))
    return pairs


def plot_prescreen_summary(prescreen_dir: Path, summary: dict) -> List[Path]:
    """Generate PNG and SVG summary figures inside ``prescreen_dir/figures/``."""
    fig_dir = prescreen_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    generated: List[Path] = []

    # 1. T1-T6 + Multi_gene_H_clade topology barplot (unit vs OG counts)
    topos = ["T1", "T2", "T3", "T4", "T5a", "T5b", "T6", "Multi_gene_H_clade"]
    u_counts = [int((summary.get("topology_counts") or {}).get(k, 0)) for k in topos]
    o_counts = [int((summary.get("og_topology_counts") or {}).get(k, 0)) for k in topos]
    x = np.arange(len(topos))
    w = 0.38
    fig, ax = plt.subplots(figsize=(9, 4.2))
    ax.bar(x - w / 2, u_counts, width=w, label="Units", color="#2b6cb0")
    ax.bar(x + w / 2, o_counts, width=w, label="Unique OGs", color="#63b3ed")
    ax.set_xticks(x)
    ax.set_xticklabels(topos, rotation=20, ha="right")
    ax.set_ylabel("Count")
    target_label = summary.get("target_id") or ",".join(summary.get("target_species", [])) or "NA"
    p1_label = summary.get("P1") or "NA"
    p2_label = summary.get("P2") or "NA"
    ax.set_title(
        f"Target topologies for {target_label} "
        f"(P1={p1_label}, P2={p2_label}, mode={summary.get('copy_mode')})"
    )
    ax.legend(frameon=False)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    generated.extend(_save_both(fig, fig_dir / "prescreen_topologies"))

    # 2. Sister-pair matrix barplot (only row_kind=pair with real sister IDs)
    spm_path = prescreen_dir / "sister_pair_matrix.tsv"
    if spm_path.exists():
        pairs = _read_sister_pair_rows(spm_path)
        if pairs:
            pairs = pairs[:12]
            labels = [p[0] for p in pairs][::-1]
            vals = [p[1] for p in pairs][::-1]
            fig, ax = plt.subplots(figsize=(7.5, max(3.0, 0.38 * len(pairs) + 1.0)))
            ax.barh(labels, vals, color="#319795")
            ax.set_xlabel("Representative families")
            ax.set_title("Direct sister lineage combinations")
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
            generated.extend(_save_both(fig, fig_dir / "sister_pair_counts"))

    # 3. Stage-2 2:2 site patterns & valid pooled Z/Gamma (if Stage-2 ran)
    stage2 = summary.get("stage2_hyde")
    if isinstance(stage2, dict):
        arm_names = [
            a
            for a in ("eligible_2copy", "external_sisters", "T1_only_diagnostic")
            if isinstance(stage2.get(a), dict) and stage2[a].get("n_families", 0) > 0
        ]
        if arm_names:
            fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2))
            x = np.arange(len(arm_names))
            xs = [(stage2[a].get("site_patterns") or {}).get("O_eq_P1_and_H_eq_P2", 0) for a in arm_names]
            ys = [(stage2[a].get("site_patterns") or {}).get("O_eq_H_and_P1_eq_P2", 0) for a in arm_names]
            zs = [(stage2[a].get("site_patterns") or {}).get("O_eq_P2_and_P1_eq_H", 0) for a in arm_names]
            bw = 0.25
            ax1.bar(x - bw, xs, width=bw, label="X (O=P1 != H=P2)", color="#2b6cb0")
            ax1.bar(x, ys, width=bw, label="Y (O=H != P1=P2)", color="#e53e3e")
            ax1.bar(x + bw, zs, width=bw, label="Zp (O=P2 != P1=H)", color="#38a169")
            ax1.set_xticks(x)
            ax1.set_xticklabels(arm_names, rotation=15, ha="right")
            ax1.set_ylabel("2:2 Site Count")
            ax1.set_title("2:2 Site-Pattern Balance")
            ax1.legend(frameon=False, fontsize=8)
            ax1.spines["top"].set_visible(False)
            ax1.spines["right"].set_visible(False)

            deltas = [(stage2[a].get("site_patterns") or {}).get("delta") for a in arm_names]
            ci_lo = [(stage2[a].get("bootstrap_delta") or {}).get("delta_ci_low") for a in arm_names]
            ci_hi = [(stage2[a].get("bootstrap_delta") or {}).get("delta_ci_high") for a in arm_names]
            d_vals = [d if d is not None else 0.0 for d in deltas]
            yerr_lo = [max(0.0, d - lo) if (d is not None and lo is not None) else 0.0 for d, lo in zip(deltas, ci_lo)]
            yerr_hi = [max(0.0, hi - d) if (d is not None and hi is not None) else 0.0 for d, hi in zip(deltas, ci_hi)]
            ax2.bar(x, d_vals, yerr=[yerr_lo, yerr_hi], capsize=4, color="#805ad5")
            ax2.axhline(0.0, color="black", linewidth=0.8, linestyle="--")
            ax2.set_xticks(x)
            ax2.set_xticklabels(arm_names, rotation=15, ha="right")
            ax2.set_ylabel("Delta = (Y - max(X, Zp)) / (X + Y + Zp)")
            ax2.set_title("Site-Pattern Distortion Effect Size (95% Bootstrap CI)")
            ax2.spines["top"].set_visible(False)
            ax2.spines["right"].set_visible(False)
            generated.extend(_save_both(fig, fig_dir / "stage2_site_patterns"))

    return generated
