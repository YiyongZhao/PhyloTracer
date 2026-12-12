"""Hybrid_Tracer significance filter.

Audit round 2 pinned and documented the old filter (Bonferroni over the triples
of one HyDe run). Design choice 2026-12-12 (user decision "按推荐改第1-3项"):
Benjamini-Hochberg at FDR 0.05 over all tests of one Hybrid_Tracer run, so the
correction no longer depends on --split_groups. On the 70 archived replicates of
the rev01 simulation test this gives false calls in 17/50 negatives (22/50 before)
at unchanged power (17/20).
"""

import math
import os

from phylotracer.Hybrid_Tracer import benjamini_hochberg, filter_hyde_results

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))


def _t(p, z=3.0, g=0.4, t_num=1):
    return ("O", ("A", "B", "C"), {"Pvalue": p, "Zscore": z, "Gamma": g}, t_num)


def test_benjamini_hochberg_step_up():
    # m = 4: thresholds 0.0125, 0.025, 0.0375, 0.05; the first three are rejected
    # (Bonferroni 0.05 / 4 would keep only the first)
    assert benjamini_hochberg([0.03, 0.001, 0.5, 0.02]) == [True, True, False, True]
    # step-up: 0.04 > 0.025 at rank 2 but 0.045 <= 0.05 at rank 4 rejects all four
    assert benjamini_hochberg([0.001, 0.04, 0.042, 0.045]) == [True, True, True, True]
    assert benjamini_hochberg([0.2, 0.3]) == [False, False]
    assert benjamini_hochberg([]) == []


def test_missing_pvalue_counts_in_m_and_is_never_rejected():
    # 0.02 <= 0.05 * 1 / 2 is false with m = 2 (NaN counted), true with m = 1
    assert benjamini_hochberg([0.03, math.nan]) == [False, False]
    assert benjamini_hochberg([0.03]) == [True]


def test_scope_is_the_whole_run_not_the_hyde_run():
    ps = [0.001, 0.02, 0.03, 0.5]
    small_runs = filter_hyde_results([_t(p, t_num=1) for p in ps])
    large_runs = filter_hyde_results([_t(p, t_num=1000) for p in ps])
    assert small_runs == large_runs == [True, True, True, False]


def test_invalid_hyde_results_are_dropped():
    kept = filter_hyde_results([_t(1e-9, z=99999.9), _t(1e-9, g=1.0), _t(1e-9, z=math.nan), _t(1e-9)])
    assert kept == [False, False, False, True]


def test_correction_is_documented():
    readme = open(os.path.join(REPO_ROOT, "README.md")).read()
    docs = open(os.path.join(REPO_ROOT, "docs", "analyze.rst")).read()
    for text in (readme, docs):
        assert "Benjamini-Hochberg" in text and "all tests of the run" in text
        assert "--split_groups" in text
