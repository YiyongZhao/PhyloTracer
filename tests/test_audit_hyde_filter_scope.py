"""Hybrid_Tracer significance filter (audit round 2).

hyde_filtered_out.txt applies Bonferroni over the triples of one HyDe run
(t_num), not over all runs. The behaviour is pinned here and must be documented,
because the scope (per run vs global, Bonferroni vs FDR) is the author's choice
and changes which signals are reported.
"""

import os

from phylotracer.Hybrid_Tracer import is_filtered

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))


def _res(p, z=3.0, g=0.4):
    return {"Pvalue": p, "Zscore": z, "Gamma": g}


def test_threshold_is_005_over_triples_in_the_same_run():
    assert is_filtered(_res(0.012), 4)        # 0.012 < 0.05 / 4 = 0.0125
    assert not is_filtered(_res(0.012), 5)    # 0.012 >= 0.01
    assert not is_filtered(_res(1e-9, z=99999.9), 4)
    assert not is_filtered(_res(1e-9, g=1.0), 4)


def test_correction_scope_is_documented():
    readme = open(os.path.join(REPO_ROOT, "README.md")).read()
    docs = open(os.path.join(REPO_ROOT, "docs", "analyze.rst")).read()
    for text in (readme, docs):
        assert "Bonferroni" in text and "per HyDe run" in text
        assert "--split_groups" in text
