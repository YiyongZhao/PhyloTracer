"""HaploFinder._binomial_p_value against hand values (audit round 2).

The one-tailed P(X >= k) was built by a recurrence that starts at P(X = k).
When k is far below n * p that term underflows to 0 and the whole tail came out
0 although the true value is ~1 (n = 10000, p = 0.5, k = 100). The helper is
not called by the current zone scanner, but it is a public building block.
"""

import pytest

from phylotracer.HaploFinder import _binomial_p_value


@pytest.mark.parametrize("k, n, p, expected", [
    (3, 4, 0.5, 5 / 16),                 # (4 + 1) / 16
    (2, 3, 0.25, 0.15625),               # 3 * 0.25^2 * 0.75 + 0.25^3
    (4, 4, 0.5, 1 / 16),
    (1, 10, 0.1, 1 - 0.9 ** 10),
])
def test_small_cases_by_hand(k, n, p, expected):
    assert _binomial_p_value(k, n, p) == pytest.approx(expected, rel=1e-12)


@pytest.mark.parametrize("k, n", [(100, 10000), (5, 3000)])
def test_no_underflow_far_below_the_mean(k, n):
    assert _binomial_p_value(k, n, 0.5) == pytest.approx(1.0, abs=1e-9)  # lgamma rounding ~1e-11 at n = 10000


def test_far_upper_tail_is_tiny_not_negative():
    v = _binomial_p_value(9000, 10000, 0.5)
    assert 0.0 <= v < 1e-300 or v == 0.0
    assert _binomial_p_value(60, 100, 0.5) == pytest.approx(0.028443966820490444, rel=1e-9)
