"""Hybrid_Tracer must hand HyDe a fixed parent order and a correctly aligned matrix.

Background (review 2026-12-05):
- D1: matrix rows followed the order in which species first appeared in a
  batch; HyDe tests P1/P2 in map-file order, so the same hybrid was reported
  as (P1,H,P2) with gamma in one batch and (P2,H,P1) with 1 - gamma in another;
- D2: a missing gene was padded with gaps as long as the longest sequence of
  the whole batch, shifting every later gene of that species;
- matrix_to_phy(trim=False) could write rows of unequal length.
"""

import pandas as pd
import pytest
from ete3 import PhyloTree

pytest.importorskip("phyde")

from phylotracer.Hybrid_Tracer import (
    clean_matrix_by_dash_count,
    matrix_to_phy,
    process_one_gd,
    run_hyde_from_matrix_integrated,
)

N1, N2, NC = 300, 100, 600
PAT = {"o": "A" * N1 + "A" * N2 + "A" * NC, "a": "C" * N1 + "A" * N2 + "A" * NC,
       "b": "C" * N1 + "C" * N2 + "A" * NC, "c": "A" * N1 + "C" * N2 + "A" * NC}


def _batch(order):
    ev1 = PhyloTree("((b_1,c_1),(b_2,c_2));")              # event lacking species a
    ev2 = PhyloTree("((a_3,(b_3,c_3)),(a_4,(b_4,c_4)));")  # complete event
    mats = {"incomplete": process_one_gd(ev1, "o_1"), "complete": process_one_gd(ev2, "o_2")}
    seq = {g: PAT[g[0]] for g in "o_1 o_2 a_3 a_4 b_1 b_2 b_3 b_4 c_1 c_2 c_3 c_4".split()}
    ms, k = [], 0
    for name in order:
        m = mats[name].copy()
        m.columns = [f"col{k + i}" for i in range(m.shape[1])]
        k += m.shape[1]
        ms.append(m)
    merged = pd.concat(ms, axis=1).fillna("-")
    clean = clean_matrix_by_dash_count(merged, min_species_per_column=4)
    res = run_hyde_from_matrix_integrated(clean, seq, {k: k for k in "abco"},
                                          PhyloTree("((a,b),c);"), outgroup_species="o")
    return {t: r for _, t, r, _ in res if t[1] == "b"}


def test_parent_order_and_gamma_do_not_depend_on_event_order_in_a_batch():
    first = _batch(["complete", "incomplete"])
    second = _batch(["incomplete", "complete"])
    assert set(first) == set(second) and len(first) == 1
    (triple,) = first
    assert triple == ("a", "b", "c")  # species-tree order
    assert first[triple]["Gamma"] == pytest.approx(second[triple]["Gamma"])


@pytest.mark.parametrize("trim", [True, False])
def test_missing_gene_is_padded_to_its_own_alignment_length(tmp_path, trim):
    mat = pd.DataFrame({"col1": ["a_1", "b_1", "-"], "col2": ["a_2", "b_2", "c_2"]}, index=["a", "b", "c"])
    seq = {"a_1": "AAAAAA", "b_1": "CCCCCC", "a_2": "G" * 12, "b_2": "T" * 12, "c_2": "ACGTACGTACGT"}
    out = tmp_path / "m.phy"
    matrix_to_phy(mat, seq, {}, str(out), trim=trim)
    lines = out.read_text().split("\n")
    n, length = map(int, lines[0].split())
    rows = dict(l.split() for l in lines[1:] if l.strip())
    assert all(len(s) == length for s in rows.values())
    # family 2 starts at the same column in every row
    start = rows["a"].index("G")
    assert rows["c"][start:start + 12] == "ACGTACGTACGT"
