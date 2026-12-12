"""Phylo_Rooter scoring, checked against a table scored by hand (audit 2026-12-11, item P4).

README / normalize_and_score docstring: every criterion is min-max scaled within
one tree to [0, 1] with higher = better; OD (deep), BLV (var), GD and RF are
costs, SO (species_overlap) and GD_consistency are benefits; a constant column
is 0.5; the weights (default 0.30 0.10 0.30 0.10 0.10 0.10) are renormalised
over the columns in use.
"""

from collections import namedtuple

import pandas as pd
import pytest

from phylotracer import Phylo_Rooter as PR

W = {"deep": 0.30, "var": 0.10, "GD": 0.30, "species_overlap": 0.10, "gd_consistency": 0.10, "RF": 0.10}

TABLE = pd.DataFrame({
    "deep": [1, 2, 3],
    "var": [0.1, 0.1, 0.1],            # constant -> 0.5 for every candidate
    "GD": [0, 1, 2],
    "species_overlap": [0.5, 0.5, 1.0],
    "gd_consistency": [0.0, 0.0, 0.0],  # constant
    "RF": [0.0, 0.5, 1.0],
})

# By hand (scaled values per column, then weights):
# row 0: deep 1, var .5, GD 1, SO 0, gdc .5, RF 1   -> .30 + .05 + .30 + 0  + .05 + .10 = 0.80
# row 1: deep .5, var .5, GD .5, SO 0, gdc .5, RF .5 -> .15 + .05 + .15 + 0  + .05 + .05 = 0.45
# row 2: deep 0, var .5, GD 0, SO 1, gdc .5, RF 0   -> 0   + .05 + 0   + .10 + .05 + 0   = 0.20
WITH_RF = [0.80, 0.45, 0.20]
# without RF the five weights sum to 0.9: (score - RF part) / 0.9
WITHOUT_RF = [(0.80 - 0.10) / 0.9, (0.45 - 0.05) / 0.9, 0.20 / 0.9]


def test_score_matches_hand_table():
    assert PR.normalize_and_score(TABLE, W, include_rf=True).tolist() == pytest.approx(WITH_RF)


def test_score_without_rf_renormalises_weights():
    assert PR.normalize_and_score(TABLE, W, include_rf=False).tolist() == pytest.approx(WITHOUT_RF)


def test_directions_cost_and_benefit():
    # raising a cost lowers the score, raising a benefit raises it
    base = PR.normalize_and_score(TABLE, W).tolist()
    worse = TABLE.copy()
    worse.loc[0, "RF"] = 0.75
    assert PR.normalize_and_score(worse, W).tolist()[0] < base[0]
    better = TABLE.copy()
    better.loc[1, "species_overlap"] = 1.0
    assert PR.normalize_and_score(better, W).tolist()[1] > base[1]


def test_all_constant_columns_tie_and_tie_rule_decides():
    flat = pd.DataFrame({c: [0.3, 0.3] for c in W})
    scores = PR.normalize_and_score(flat, W).tolist()
    assert scores == pytest.approx([0.5, 0.5])
    C = namedtuple("C", "method leaf_names")
    # tied optimum: the documented source priority decides, not the input position
    assert PR._select_best_candidate(scores, [C("TipDev", ("a",)), C("GD", ("b",))]) == 1
    assert PR._select_best_candidate(scores, [C("GD", ("b",)), C("TipDev", ("a",))]) == 0


def test_best_candidate_is_the_hand_optimum():
    C = namedtuple("C", "method leaf_names")
    cands = [C("MinVar", ("z",)), C("outgroup", ("a",)), C("GD", ("b",))]
    assert PR._select_best_candidate(PR.normalize_and_score(TABLE, W).tolist(), cands) == 0
