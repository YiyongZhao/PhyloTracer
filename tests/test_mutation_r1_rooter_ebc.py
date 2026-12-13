"""Mutation round 1 (5_revision/59_mutation_tests): direct unit tests of the EBc scores of
phylotracer/rooter_ebc.py (watchdog round 1, WD1-M4: log_probabilities, estimate_rates and best_branch
mutants survived because the rooting studies do not run in pytest).

Expected values are computed by hand from the formulas in the docstrings (shown in the comments).
"""

import math

import numpy as np
import pytest

from phylotracer import rooter_ebc as EB

P1 = np.array([[0.1, 0.2, 0.5, 0.3, 0.2]])      # one species node: pD, pL1, pi_none, pi_some, pi_all


@pytest.mark.parametrize("counts,expected", [
    # (D, N, entering survived, entering lost): D log pD + N log(1 - pD), then the entering-lineage term
    ((1, 2, 0, 1), math.log(0.1) + 2 * math.log(0.9) + math.log(0.2)),   # one entering lineage, lost: log pL1
    ((0, 0, 1, 0), math.log(0.8)),                                        # one entering, survived: log(1 - pL1)
    ((0, 0, 2, 0), math.log(0.5)),                                        # >= 2 entering, none lost: pi_none
    ((0, 0, 1, 1), math.log(0.3)),                                        # some lost: pi_some
    ((0, 0, 0, 2), math.log(0.2)),                                        # all lost: pi_all
    ((0, 3, 0, 0), 3 * math.log(0.9)),                                    # no entering lineage: no term
])
def test_log_probabilities_hand_values(counts, expected):
    got = EB.log_probabilities(np.array([counts]), P1)
    assert float(got) == pytest.approx(expected, abs=1e-12)


def test_log_probabilities_sums_over_species_nodes_and_keeps_leading_axes():
    P = np.vstack([P1, [[0.4, 0.5, 0.25, 0.25, 0.5]]])
    counts = np.array([[[0, 0, 1, 0], [0, 0, 0, 1]],          # log 0.8 + log 0.5
                       [[0, 0, 0, 2], [1, 1, 0, 0]]])         # log 0.2 + log 0.4 + log 0.6
    got = EB.log_probabilities(counts, P)
    assert got.shape == (2,)
    assert got[0] == pytest.approx(math.log(0.8) + math.log(0.5))
    assert got[1] == pytest.approx(math.log(0.2) + math.log(0.4) + math.log(0.6))


def test_estimate_rates_hand_values_and_shrinkage_to_pooled_rates():
    # node 0 gets four reconciliations, node 1 none.  Totals of node 0 (= pooled totals S):
    # D = 1, N = 3+2+1+1 = 7; k == 1: survived 1 (first), lost 1 (second); k >= 2: none lost 1 (third),
    # some lost 1 (fourth), all lost 0.
    # pooled: gD = 1.5/9 = 1/6, g1 = 1.5/3 = 1/2, gp = (1.5, 1.5, 0.5)/3.5 ; a = 5
    # node 0: pD = (1 + 5/6)/(1 + 7 + 5) = 11/78; pL1 = (1 + 2.5)/(1 + 1 + 5) = 1/2;
    #         pi = (1 + 5*1.5/3.5)/(2 + 5) = 22/49 (none, some), (0 + 5*0.5/3.5)/7 = 5/49 (all)
    # node 1 (no data): the pooled values 1/6, 1/2, 3/7, 3/7, 1/7
    zero = [0, 0, 0, 0]
    counts = [np.array([c, zero]) for c in ([1, 3, 1, 0], [0, 2, 0, 1], [0, 1, 2, 0], [0, 1, 1, 1])]
    P = EB.estimate_rates(counts, 2, a=5.0)
    assert P.shape == (2, 5)
    np.testing.assert_allclose(P[0], [11 / 78, 1 / 2, 22 / 49, 22 / 49, 5 / 49], rtol=1e-12)
    np.testing.assert_allclose(P[1], [1 / 6, 1 / 2, 3 / 7, 3 / 7, 1 / 7], rtol=1e-12)


# ----------------------------------------------------------------------------- best_branch

def _quartet():
    # unrooted ((A_1,B_1)x,(C_1,D_1)y): nodes x=0, y=1; edges x-A, x-B, x-y, y-C, y-D
    return EB.GeneGraph([None, None, "A_1", "B_1", "C_1", "D_1"],
                        [(0, 2, 1.0), (0, 3, 1.0), (0, 1, 1.0), (1, 4, 1.0), (1, 5, 1.0)])


def _fixed_scores(monkeypatch, scores):
    monkeypatch.setattr(EB, "score_branches", lambda g, spi, model: list(scores))


def test_best_branch_all_tied_takes_smallest_sorted_side_without_the_first_gene(monkeypatch):
    # first gene = A_1 (smallest name). Side of each edge that does not hold A_1:
    # x-A {B,C,D}, x-B {B}, x-y {C,D}, y-C {C}, y-D {D}; sorted lists, smallest = [B_1] -> edge x-B
    _fixed_scores(monkeypatch, [0.0] * 5)
    side, margin, tied = EB.best_branch(_quartet(), None, None)
    assert side == frozenset({"B_1"})
    assert margin == 0.0
    assert tied == 5


def test_best_branch_tie_order_uses_original_gene_names(monkeypatch):
    # original names reverse the order: A_1->z4, B_1->z3, C_1->z2, D_1->z1. First = D_1 (z1).
    # sides without D_1: x-A {A}=[z4], x-B {B}=[z3], x-y {A,B}=[z3,z4], y-C {C}=[z2], y-D {A,B,C}=[z2,z3,z4]
    # smallest = [z2] -> {C_1}
    _fixed_scores(monkeypatch, [0.0] * 5)
    original = {"A_1": "z4", "B_1": "z3", "C_1": "z2", "D_1": "z1"}
    side, _margin, tied = EB.best_branch(_quartet(), None, None, original)
    assert side == frozenset({"C_1"})
    assert tied == 5


def test_best_branch_margin_and_tie_count(monkeypatch):
    # best edge x-y (score 5), second 2 -> margin 3, one edge at the best score; side without A_1 = {C_1, D_1}
    _fixed_scores(monkeypatch, [1.0, 2.0, 5.0, 2.0, 1.0])
    assert EB.best_branch(_quartet(), None, None) == (frozenset({"C_1", "D_1"}), 3.0, 1)
    # two edges tied at the top: x-B {B} and y-C {C} -> [B_1] first, tied = 2, margin 0
    _fixed_scores(monkeypatch, [1.0, 4.0, 2.0, 4.0, 1.0])
    assert EB.best_branch(_quartet(), None, None) == (frozenset({"B_1"}), 0.0, 2)


def test_best_branch_margin_with_two_edges(monkeypatch):
    # path A_1 - n - B_1 (two edges): scores 3 and 1 -> best edge n-A_1, side without A_1 = {B_1}, margin 2
    g = EB.GeneGraph(["A_1", None, "B_1"], [(1, 0, 1.0), (1, 2, 1.0)])
    _fixed_scores(monkeypatch, [3.0, 1.0])
    assert EB.best_branch(g, None, None) == (frozenset({"B_1"}), 2.0, 1)
