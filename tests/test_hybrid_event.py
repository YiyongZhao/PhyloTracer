"""Tests for Hybrid_Event (conditional composite likelihood over origin hypotheses)."""
import math
import os
import random
import subprocess
import sys
from itertools import combinations

import numpy as np
import pytest
from ete3 import Tree

from phylotracer import Hybrid_Event as he
from phylotracer.hybrid_event_msc import INF, gene_tree_dist, pair, relabel_prune

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


# ---------------------------------------------------------------- engine

def test_three_leaf_closed_form():
    for t in (0.05, 0.5, 2.0):
        d = gene_tree_dist((INF, (t, "A", "B"), "C"))
        p_ab = 1 - 2 / 3 * math.exp(-t)
        assert d[pair(pair("A", "B"), "C")] == pytest.approx(p_ab, abs=1e-10)
        assert d[pair(pair("A", "C"), "B")] == pytest.approx((1 - p_ab) / 2, abs=1e-10)
        assert sum(d.values()) == pytest.approx(1.0, abs=1e-12)


def test_four_leaf_symmetric_tree_closed_form():
    # ((A,B):x,(C,D):y): P(match) = (1-e^-x)(1-e^-y) + [(1-e^-x)e^-y + e^-x(1-e^-y)]/3 + e^-(x+y)/9
    #                               = (1 - 2/3 e^-x)(1 - 2/3 e^-y)
    x, y = 0.4, 0.9
    d = gene_tree_dist((INF, (x, "A", "B"), (y, "C", "D")))
    expect = (1 - 2 / 3 * math.exp(-x)) * (1 - 2 / 3 * math.exp(-y))
    assert d[pair(pair("A", "B"), pair("C", "D"))] == pytest.approx(expect, abs=1e-10)
    assert sum(d.values()) == pytest.approx(1.0, abs=1e-12)


def test_relabel_prune_drops_lost_leaves():
    t = pair(pair("a", "b"), pair("c", "d"))
    assert relabel_prune(t, {"a": "X"}, {"c"}) == pair(pair("X", "b"), "d")


# ---------------------------------------------------------------- spectra

@pytest.mark.parametrize("labelled", [False, True])
def test_spectra_sum_to_one(labelled):
    rng = np.random.default_rng(3)
    for name, h, swap in he.hypothesis_list(labelled):
        p = np.exp(rng.normal(math.log(0.6), 0.7, he.NPAR[h]))
        s = he.spectrum(h, p, labelled, swap)
        assert sum(s.values()) == pytest.approx(1.0, abs=1e-9), name
        assert min(s.values()) >= 0


def test_hypothesis_lists():
    assert len(he.hypothesis_list(False)) == 11
    lab = he.hypothesis_list(True)
    assert len(lab) == 16
    assert {n for n, _, _ in lab if n.startswith("allo")} == {"allo[A=X]", "allo[B=X]"}
    assert set(he.CLASSES.values()) == {"allopolyploid_P1xP2", "one_parent_unsampled", "autopolyploid",
                                        "no_hybrid_specific_event"}


def test_labelled_swap_is_a_relabelling():
    p = [0.3, 0.2, 1.0, 1.5]
    a = he.spectrum("allo", p, True, False)
    b = he.spectrum("allo", p, True, True)
    sw = {repr(relabel_prune(eval(k), {"A": "B", "B": "A"}, ())): v for k, v in a.items()}
    assert set(sw) == set(b)
    for k in b:
        assert sw[k] == pytest.approx(b[k], abs=1e-12)


# ---------------------------------------------------------------- data extraction

G2S = {"H_1": "H", "H_2": "H", "H_3": "H", "P_1": "P", "Q_1": "Q", "Q_2": "Q", "E_1": "E", "O_1": "O"}


def _tree(nwk):
    return Tree(nwk, format=1)


def test_quintet_count_and_rooting():
    t = _tree("((((H_1,P_1),(H_2,Q_1)),((H_3,Q_2),E_1)),O_1);")
    q, why = he.family_quintets(t, G2S, "H", "P", "Q", "E", root_species="O")
    assert why is None
    assert len(q) == math.comb(3, 2) * 1 * 2 * 1
    assert all("O" not in k for k in q)


def test_unrooted_tree_without_root_species_is_skipped():
    t = _tree("((H_1,P_1),(H_2,Q_1),(E_1,O_1));")
    q, why = he.family_quintets(t, G2S, "H", "P", "Q", "E")
    assert q == [] and why.startswith("unrooted")


def test_copy_number_and_polytomy_skips():
    q, why = he.family_quintets(_tree("(((H_1,P_1),Q_1),(E_1,O_1));"), G2S, "H", "P", "Q", "E")
    assert q == [] and why.startswith("copy number")
    q, why = he.family_quintets(_tree("(((H_1,H_2,P_1),Q_1),(E_1,O_1));"), G2S, "H", "P", "Q", "E")
    assert q == [] and why == "polytomy"


def test_max_copies_skips_large_families():
    t = _tree("((((H_1,P_1),(H_2,Q_1)),((H_3,Q_2),E_1)),O_1);")
    q, why = he.family_quintets(t, G2S, "H", "P", "Q", "E", root_species="O", max_copies=2)
    assert q == [] and why.startswith("copy number above --max_copies")
    q, why = he.family_quintets(t, G2S, "H", "P", "Q", "E", root_species="O", max_copies=3)
    assert why is None and len(q) == 6


def test_root_species_must_be_monophyletic():
    g2s = dict(G2S, O_2="O")
    t = _tree("((((H_1,P_1),O_2),(H_2,Q_1)),(E_1,O_1));")
    q, why = he.family_quintets(t, g2s, "H", "P", "Q", "E", root_species="O")
    assert q == [] and "monophyletic" in why


def test_labelled_mode_uses_only_A_B_pairs():
    t = _tree("((((H_1,P_1),(H_2,Q_1)),((H_3,Q_2),E_1)),O_1);")
    labels = {"H_1": "A", "H_2": "B", "H_3": "B"}
    q, why = he.family_quintets(t, G2S, "H", "P", "Q", "E", root_species="O", labels=labels)
    assert why is None and len(q) == 2 * 1 * 2 * 1
    assert all("'A'" in k and "'B'" in k for k in q)
    q, why = he.family_quintets(t, G2S, "H", "P", "Q", "E", root_species="O",
                                labels={"H_1": "A", "H_2": "A"})
    assert q == [] and why.startswith("no pair")


# ---------------------------------------------------------------- confidence set and call

def test_confidence_set_and_call():
    sup = {"allo": 0.90, "ghost1": 0.06, "dip1": 0.04}
    cll = {"allo": -1.0, "ghost1": -2.0, "dip1": -3.0}
    cs = he.confidence_set(sup, cll)
    assert cs == ["allo", "ghost1"]
    assert he.make_call(cs) == "undetermined"
    sup = {"allo[A=X]": 0.6, "allo[B=X]": 0.38, "dip1": 0.02}
    cll = {"allo[A=X]": -1.0, "allo[B=X]": -1.1, "dip1": -3.0}
    cs = he.confidence_set(sup, cll)
    assert he.make_call(cs) == "allopolyploid_P1xP2"
    # ties in support are broken by the composite log-likelihood
    assert he.confidence_set({"a": 0.5, "b": 0.5}, {"a": -2.0, "b": -1.0}, level=0.5) == ["b"]


# ---------------------------------------------------------------- fitting

def _sample_families(h, p, n, seed):
    s = he.spectrum(h, p)
    keys = sorted(s)
    rng = np.random.default_rng(seed)
    draws = rng.choice(len(keys), size=n, p=np.array([s[k] for k in keys]) / sum(s.values()))
    return {f"F{i:04d}": [keys[j]] for i, j in enumerate(draws)}


@pytest.fixture
def three_hypotheses(monkeypatch):
    sub = [("allo", "allo", False), ("dip1", "dip1", False), ("auto1", "auto1", False)]
    monkeypatch.setattr(he, "hypothesis_list", lambda labelled: list(sub))


def test_analyse_recovers_generating_hypothesis_and_is_thread_invariant(three_hypotheses):
    fams = _sample_families("allo", [1.0, 1.0, 1.5, 1.5], 600, seed=7)
    r1 = he.analyse(fams, n_boot=100, seed=1, starts=1, threads=1)
    r2 = he.analyse(fams, n_boot=100, seed=1, starts=1, threads=3)
    assert max(r1["cll"], key=r1["cll"].get) == "allo"
    assert r1["support"]["allo"] >= 0.9
    assert r1["cll"] == r2["cll"] and r1["support"] == r2["support"]


def test_blocks_are_the_resampling_units(three_hypotheses):
    fams = _sample_families("dip1", [0.4, 1.0, 1.5], 60, seed=2)
    blocks = {f: f"b{i // 6}" for i, f in enumerate(sorted(fams))}
    r = he.analyse(fams, blocks=blocks, n_boot=100, seed=1, starts=1)
    assert r["n_units"] == 10 and r["n_families"] == 60
    assert sum(r["support"].values()) == pytest.approx(1.0)


# ---------------------------------------------------------------- command line

def _cli_data(tmp_path):
    rng = random.Random(5)
    imap, gf = [], []
    for i in range(30):
        genes = [f"H_{i}a", f"H_{i}b", f"P_{i}", f"Q_{i}", f"E_{i}", f"O_{i}"]
        imap += [f"{g}\t{g.split('_')[0]}" for g in genes]
        if rng.random() < 0.5:
            nwk = f"((((H_{i}a,P_{i}),(H_{i}b,Q_{i})),E_{i}),O_{i});"
        else:
            nwk = f"(((((H_{i}a,H_{i}b),P_{i}),Q_{i}),E_{i}),O_{i});"
        p = tmp_path / f"f{i}.nwk"
        p.write_text(nwk + "\n")
        gf.append(f"F{i}\t{p}")
    (tmp_path / "imap.tsv").write_text("\n".join(imap) + "\n")
    (tmp_path / "gf.txt").write_text("\n".join(gf) + "\n")


def test_main_writes_outputs(tmp_path, three_hypotheses, monkeypatch):
    _cli_data(tmp_path)
    fast = he.analyse
    monkeypatch.setattr(he, "analyse", lambda *a, **k: fast(*a, **dict(k, starts=1)))
    he.hybrid_event_main(str(tmp_path / "gf.txt"), str(tmp_path / "imap.tsv"), "H", "P", "Q", "E",
                         str(tmp_path / "out"), root_species="O", n_boot=100)
    call = dict(l.rstrip("\n").split("\t", 1) for l in open(tmp_path / "out" / "hybrid_event_call.txt"))
    assert call["families_used"] == "30"
    assert call["call"] in set(he.CLASSES.values()) | {"undetermined"}
    rows = open(tmp_path / "out" / "hybrid_event_hypotheses.tsv").read().splitlines()
    assert len(rows) == 4
    fam = open(tmp_path / "out" / "hybrid_event_families.tsv").read().splitlines()
    assert len(fam) == 31


@pytest.mark.parametrize("change", [("E", "P"), ("O", "Q"), ("H", "Z")])
def test_cli_input_errors_exit_2(tmp_path, change):
    _cli_data(tmp_path)
    cmd = [sys.executable, "-m", "phylotracer.Phylo_Tracer", "Hybrid_Event", "--input_GF_list",
           str(tmp_path / "gf.txt"), "--input_imap", str(tmp_path / "imap.tsv"), "--hybrid", "H",
           "--parents", "P", "Q", "--outgroup_species", "E", "--root_species", "O",
           "--output_dir", str(tmp_path / "bad")]
    cmd[len(cmd) - 1 - cmd[::-1].index(change[0])] = change[1]
    r = subprocess.run(cmd, capture_output=True, text=True, env=dict(os.environ, PYTHONPATH=REPO))
    assert r.returncode == 2, r.stderr
    assert not (tmp_path / "bad" / "hybrid_event_call.txt").exists()


def test_exact_ties_share_support_in_both_orders(monkeypatch):
    families = {str(i): ["x"] for i in range(20)}
    hypotheses = [("allo", "allo", False), ("dip1", "dip1", False)]
    monkeypatch.setattr(he, "_fit", lambda job: (job[0], 0., [], {"x": 1.}, (1, 0, 8)))
    for order in (hypotheses, hypotheses[::-1]):
        monkeypatch.setattr(he, "hypothesis_list", lambda labelled, current=order: current)
        result = he.analyse(families, n_boot=500, starts=1)
        assert result["support"] == {"allo": .5, "dip1": .5}
        assert result["tied_resamples"] == 500
        assert result["call"] == "undetermined"
        assert len(he.confidence_set(result["support"], result["cll"], level=.5)) == 2


def test_no_call_if_all_starts_failed(monkeypatch):
    from types import SimpleNamespace
    failed = SimpleNamespace(success=False, nit=3000, fun=0.)
    monkeypatch.setattr(he, "minimize", lambda *args, **kw: failed)
    with pytest.raises(he.RunError, match="failed to converge"):
        he.analyse({"f": ["x"]}, n_boot=1, starts=2)
