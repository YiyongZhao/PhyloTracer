#!/usr/bin/env python
"""Draw wall time and peak memory against tree size from results.tsv of run_scaling.py.

Usage: python benchmarks/scaling/plot_scaling.py results.tsv OUT_PREFIX
writes OUT_PREFIX_time.png/.svg and OUT_PREFIX_memory.png/.svg: one panel per command, x = tips per
tree, one line per number of trees (solid: 1 thread, dashed: 8 threads). Runs that failed
or hit the time limit are drawn as open circles at their limit and listed in results.tsv.
"""

import csv
import math
import os
import sys
from collections import defaultdict

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FuncFormatter, NullFormatter  # noqa: E402

_REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
if _REPO not in sys.path:
    sys.path.insert(0, _REPO)

from phylotracer.figure_io import save_matplotlib_figure  # noqa: E402

# ordinal blue ramp (light -> dark) for 10, 50, 100, 200 trees
TREE_COLOURS = {10: "#84b9f3", 50: "#338ced", 100: "#1b64be", 200: "#0e3d7e"}


def load(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def panels(rows):
    order = []
    for r in rows:
        key = r["command"] + ("" if r["variant"] == "-" else f" ({r['variant']})")
        if key not in order:
            order.append(key)
    return sorted(order)


def draw(rows, column, ylabel, out_stem):
    names = panels(rows)
    if not names:
        raise ValueError("No benchmark rows to plot")
    ncol = min(5, len(names))
    nrow = -(-len(names) // ncol)
    fig, axes = plt.subplots(nrow, ncol, figsize=(max(12, 3.2 * ncol), 2.6 * nrow + 0.45), squeeze=False)
    series = defaultdict(list)
    for r in rows:
        key = r["command"] + ("" if r["variant"] == "-" else f" ({r['variant']})")
        series[(key, int(r["n_trees"]), int(r["threads"]))].append(r)
    for ax, name in zip(axes.flat, names):
        for (key, trees, threads), items in sorted(series.items()):
            if key != name:
                continue
            items = sorted(items, key=lambda r: int(r["tips"]))
            ok = [r for r in items if r["status"] == "ok" and r[column] != "NA"]
            bad = [r for r in items if r["status"] != "ok" and r[column] != "NA"]
            style = "-" if threads == 1 else "--"
            ax.plot([int(r["tips"]) for r in ok], [float(r[column]) for r in ok], style, marker="o",
                    markersize=4, linewidth=2, color=TREE_COLOURS.get(trees, "#555555"))
            if bad:
                ax.plot([int(r["tips"]) for r in bad], [float(r[column]) for r in bad], "o", markersize=6,
                        markerfacecolor="none", color=TREE_COLOURS.get(trees, "#555555"))
        ax.set_title(name, fontsize=9)
        ax.set_xscale("log")
        ax.set_xlim(7, 3000)
        ax.set_yscale("log")
        ax.grid(True, which="major", color="#e5e5e5", linewidth=0.6)
        ax.tick_params(labelsize=7)
        for axis in (ax.xaxis, ax.yaxis):
            axis.set_major_formatter(FuncFormatter(lambda v, _pos: f"{v:g}"))
            axis.set_minor_formatter(NullFormatter())
        low, high = ax.get_ylim()
        if math.floor(math.log10(high)) == math.floor(math.log10(low)):
            # no power of ten inside the range: label the minor ticks
            ax.yaxis.set_minor_formatter(FuncFormatter(lambda v, _pos: f"{v:g}"))
        ax.tick_params(which="both", labelsize=7)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    for ax in list(axes.flat)[len(names):]:
        ax.set_visible(False)
    for col in range(ncol):
        shown = [ax for ax in axes[:, col] if ax.get_visible()]
        shown[-1].set_xlabel("tips per tree", fontsize=8)
    for ax in axes[:, 0]:
        ax.set_ylabel(ylabel, fontsize=8)
    handles = [plt.Line2D([], [], color=c, linewidth=2, marker="o", markersize=4, label=f"{t} trees")
               for t, c in TREE_COLOURS.items()]
    handles += [plt.Line2D([], [], color="#555555", linewidth=2, label="1 thread"),
                plt.Line2D([], [], color="#555555", linewidth=2, linestyle="--", label="8 threads"),
                plt.Line2D([], [], color="#555555", marker="o", markerfacecolor="none", linestyle="none",
                           label="time limit / failed")]
    fig.legend(handles=handles, loc="lower center", ncol=len(handles), frameon=False, fontsize=8)
    fig.tight_layout(rect=(0, 0.4 / fig.get_figheight(), 1, 1))
    try:
        save_matplotlib_figure(fig, out_stem, dpi=150)
    finally:
        plt.close(fig)


def main():
    rows = load(sys.argv[1])
    prefix = sys.argv[2]
    draw(rows, "wall_s", "wall time (s)", f"{prefix}_time")
    draw(rows, "max_rss_mb", "peak RSS (MB)", f"{prefix}_memory")


if __name__ == "__main__":
    main()
