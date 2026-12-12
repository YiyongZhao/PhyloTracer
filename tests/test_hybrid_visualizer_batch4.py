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
    key = ("ARD", "ARH", "ARI")   # (P1, Hybrid, P2) tuple; was the string 'ARD-ARH-ARI' until 2026-12-12
    assert list(summary) == [key]
    assert len(summary[key]) == 7
    assert all(float(r[4]) == pytest.approx(0.30) for r in summary[key])


def test_sentinel_and_nan_records_are_skipped(tmp_path):
    rows = [("A", "H", "B", 99999.9, 0.0, 0.5), ("A", "H", "B", 3.0, "nan", 0.4),
            ("A", "H", "B", 4.0, 1e-5, 0.6)]
    out = parse_hyde_out(_write(tmp_path, rows))
    assert len(out) == 1 and float(out[0][4]) == pytest.approx(0.6)


def test_node_summary_pools_records_in_the_drawn_triangle(tmp_path):
    leafs = ["A", "B", "C", "D", "E"]
    rows = [("A", "C", "B", 5, 1e-5, 0.8)] * 2 + [("A", "D", "B", 5, 1e-5, 0.4)] * 4
    summary = calculate_three_tup(parse_hyde_out(_write(tmp_path, rows)))
    hyb = get_hybrid_dic(summary)
    counts, gamma = pool_node_records(summary, hyb, ["C", "D"], leafs)
    # cell in the lower triangle (row later in leaf order); gamma = share of the row parent (B)
    assert counts.loc["B", "A"] == 6 and np.isnan(counts.loc["A", "B"])
    assert gamma.loc["B", "A"] == pytest.approx((2 * 0.2 + 4 * 0.6) / 6, abs=1e-3)
    assert np.isnan(counts.loc["E", "A"]) and np.isnan(gamma.loc["E", "A"])


@pytest.mark.parametrize("newick", ["(((C,D)n1,(A,B)),E);", "(E,((B,A),(D,C)n1));"])
def test_node_heatmap_draws_pairs_outside_the_clade_whatever_the_leaf_order(tmp_path, newick, monkeypatch):
    import phylotracer.Hybrid_Visualizer as HV
    placeholders, drawn = [], []
    monkeypatch.setattr(HV, "save_placeholder_heatmap", lambda f, m: placeholders.append(m))
    real = HV.sns.heatmap

    def spy(data, *a, **k):
        mask = k.get("mask")
        visible = data.where(~mask) if mask is not None else data
        drawn.append(int(visible.notna().sum().sum()))
        return real(data, *a, **k)

    monkeypatch.setattr(HV.sns, "heatmap", spy)
    t = Tree(newick, format=1)
    rows = [("A", "C", "E", 5, 1e-5, 0.8), ("A", "D", "E", 5, 1e-5, 0.4)]
    summary = calculate_three_tup(parse_hyde_out(_write(tmp_path, rows)))
    create_hot_map_node(summary, get_hybrid_dic(summary), t & "n1", t, str(tmp_path / "n1"))
    assert placeholders == [] and drawn and min(drawn) >= 1
