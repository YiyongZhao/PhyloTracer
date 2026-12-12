"""HaploFinder speciation (red) pairs (single-agent audit 2026-12-11, Q1).

Every supported speciation ortholog pair between species_a and species_b is
written once. Before the fix pairs were de-duplicated by the species_b gene
alone, so in ((A_1,A_2),B_1) the pair A_2-B_1 was dropped while in
(A_1,(B_1,B_2)) both pairs were kept: the output depended on which species was
given as species_a.
"""

import os

import pytest

from phylotracer.HaploFinder import process_gd_result

SP = "((A,B),O);"
GENES = ["A_1", "A_2", "B_1", "B_2", "O_1"]


def _pairs(tmp_path, trees, sp1, sp2):
    (tmp_path / "imap").write_text("".join(f"{g}\t{g.split('_')[0]}\n" for g in GENES))
    (tmp_path / "sp.nwk").write_text(SP + "\n")
    rows = []
    for i, nwk in enumerate(trees):
        p = tmp_path / f"t{i}.nwk"
        p.write_text(nwk + "\n")
        rows.append(f"F{i}\t{p}")
    (tmp_path / "gf").write_text("\n".join(rows) + "\n")
    cwd = os.getcwd()
    os.chdir(tmp_path)
    try:
        lines, _, _ = process_gd_result("gf", "imap", "sp.nwk", sp1, sp2, 50, 50)
    finally:
        os.chdir(cwd)
    out = [tuple(line.rstrip("\n").split("\t")[:3]) for line in lines]
    return out


SP1_DUP = "((A_1:1,A_2:1)100:1,B_1:1)100:0;"
SP2_DUP = "(A_1:1,(B_1:1,B_2:1)100:1)100:0;"


def test_species_a_paralogs_each_keep_their_ortholog(tmp_path):
    out = _pairs(tmp_path, [SP1_DUP], "A", "B")
    assert sorted(out) == [("A_1", "B_1", "red"), ("A_2", "B_1", "red")]


def test_species_b_paralogs_each_keep_their_ortholog(tmp_path):
    out = _pairs(tmp_path, [SP2_DUP], "A", "B")
    assert sorted(out) == [("A_1", "B_1", "red"), ("A_1", "B_2", "red")]


@pytest.mark.parametrize("tree", [SP1_DUP, SP2_DUP,
                                  "(((A_1:1,B_1:1)100:1,(A_2:1,B_2:1)100:1)100:1,O_1:1)100:0;"])
def test_pairs_do_not_depend_on_which_species_is_species_a(tmp_path, tree):
    (tmp_path / "ab").mkdir()
    (tmp_path / "ba").mkdir()
    ab = _pairs(tmp_path / "ab", [tree], "A", "B")
    ba = _pairs(tmp_path / "ba", [tree], "B", "A")
    assert {(frozenset(p[:2]), p[2]) for p in ab} == {(frozenset(p[:2]), p[2]) for p in ba}


def test_same_pair_in_two_trees_is_written_once(tmp_path):
    out = _pairs(tmp_path, [SP1_DUP, SP1_DUP], "A", "B")
    assert sorted(out) == [("A_1", "B_1", "red"), ("A_2", "B_1", "red")]
