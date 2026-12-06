"""Hybrid_Visualizer must pool both orientations of a parent pair, skip
non-computable tests, and summarise a clade without zero-filling.

Background (review 2026-12-05): D3 one orientation per pair was drawn and the
other's records hidden; D4 node mode crashed on pandas 3 and averaged
per-hybrid tables with untested cells as 0; D5 no filtering at all.
"""

import numpy as np
import pytest
from ete3 import Tree

from phylotracer.Hybrid_Visualizer import (
    calculate_three_tup,
    create_hot_map_node,
    get_hybrid_dic,
    parse_hyde_out,
    pool_node_records,
)

HEADER = "P1\tHybrid\tP2\tZscore\tPvalue\tGamma\n"


def _write(tmp_path, rows, name="hyde_filtered_out.txt"):
    p = tmp_path / name
    p.write_text(HEADER + "".join("\t".join(map(str, r)) + "\n" for r in rows))
    return str(p)


def test_both_orientations_are_pooled_with_gamma_flipped(tmp_path):
    rows = [("ARD", "ARH", "ARI", 9.1, 1e-10, 0.30)] * 6 + [("ARI", "ARH", "ARD", 8.0, 1e-9, 0.70)]
    out = parse_hyde_out(_write(tmp_path, rows))
    summary = calculate_three_tup(out)
    assert list(summary) == ["ARD-ARH-ARI"]
    assert len(summary["ARD-ARH-ARI"]) == 7
    assert all(float(r[4]) == pytest.approx(0.30) for r in summary["ARD-ARH-ARI"])


def test_sentinel_and_nan_records_are_skipped(tmp_path):
    rows = [("A", "H", "B", 99999.9, 0.0, 0.5), ("A", "H", "B", 3.0, "nan", 0.4),
            ("A", "H", "B", 4.0, 1e-5, 0.6)]
    out = parse_hyde_out(_write(tmp_path, rows))
    assert len(out) == 1 and float(out[0][4]) == pytest.approx(0.6)


def test_node_summary_pools_records_and_keeps_untested_cells_empty(tmp_path):
    leafs = ["A", "B", "C", "D", "E"]
    rows = [("A", "C", "B", 5, 1e-5, 0.8)] * 2 + [("A", "D", "B", 5, 1e-5, 0.4)] * 4
    summary = calculate_three_tup(parse_hyde_out(_write(tmp_path, rows)))
    hyb = get_hybrid_dic(summary)
    counts, gamma = pool_node_records(summary, hyb, ["C", "D"], leafs)
    assert counts.loc["A", "B"] == 6
    assert gamma.loc["A", "B"] == pytest.approx((2 * 0.8 + 4 * 0.4) / 6, abs=1e-3)
    assert np.isnan(counts.loc["A", "E"]) and np.isnan(gamma.loc["A", "E"])


def test_node_heatmap_runs_on_current_pandas(tmp_path):
    t = Tree("(((C,D)n1,(A,B)),E);", format=1)
    rows = [("A", "C", "E", 5, 1e-5, 0.8), ("A", "D", "E", 5, 1e-5, 0.4)]
    summary = calculate_three_tup(parse_hyde_out(_write(tmp_path, rows)))
    create_hot_map_node(summary, get_hybrid_dic(summary), t & "n1", t, str(tmp_path / "n1"))
    assert (tmp_path / "n1_hotmap.png").exists()
