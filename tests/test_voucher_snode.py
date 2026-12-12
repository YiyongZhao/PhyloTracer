"""Species vouchers must never look like species-tree node names (S<number>)."""
import random

import phylotracer
from phylotracer import generate_sps_voucher


def test_no_voucher_looks_like_a_species_tree_node():
    random.seed(0)
    vouchers = generate_sps_voucher(3000)
    assert len(vouchers) == 3000
    assert not [v for v in vouchers if phylotracer._SPECIES_NODE_NAME.match(v)]


def test_node_like_draw_is_skipped(monkeypatch):
    draws = iter([list("S74"), list("Abc"), list("S10"), list("xY9")])
    monkeypatch.setattr(phylotracer.random, "sample", lambda population, k: next(draws))
    assert generate_sps_voucher(2) == ["Abc", "xY9"]


def test_small_species_sets_unchanged():
    """Below 335 species no node-like voucher is drawn, so the codes are the same as before the fix."""
    random.seed(0)
    new = generate_sps_voucher(334)
    random.seed(0)
    chars = [chr(i) for i in range(65, 91)] + [chr(i) for i in range(97, 123)] + [str(i) for i in range(10)]
    old = set()
    while len(old) < 334:
        old.add("".join(random.sample(chars, 3)))
    assert new == sorted(old)
