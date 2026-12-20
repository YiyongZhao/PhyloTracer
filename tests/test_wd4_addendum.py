"""Watchdog addendum after round 3 (5_revision/67_watchdog_addendum): Hybrid_Event G2/G3.

WD4-01..05 were strict xfails (WD4-0x) until fixed in folder 68; the other tests are permanent G2 checks.
The fit is replaced by a stub that records what ``hybrid_event_main`` hands to ``analyse``, so
every test runs in well under a second.
"""
import logging
import os
import random
import subprocess
import sys

import pytest
from ete3 import Tree

from phylotracer import Hybrid_Event as he

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

TREES = {
    "F1": "((((H_a1,P_a1),(H_b1,Q_a1)),E_a1),O_a1);",
    "F2": "((((H_a2,P_a2),((H_b2,Q_a2),Q_b2)),E_a2),O_a2);",
    "F3": "(((H_a3,(P_a3,(H_b3,Q_a3))),E_a3),O_a3);",
    "F4": "((((H_a4,P_a4),(H_b4,(H_c4,Q_a4))),E_a4),O_a4);",
}


def _species(gene):
    return gene.split("_")[0]


def _leaves(nwk):
    return [g for g in nwk.replace("(", ",").replace(")", ",").replace(";", "").split(",") if g]


@pytest.fixture
def seen(monkeypatch):
    rec = {}

    def stub(families, labelled=False, blocks=None, **kw):
        rec.update(families=families, blocks=blocks)
        names = [n for n, _, _ in he.hypothesis_list(labelled)]
        return {"diagnostics": {n: (1, 0, 20) for n in names}, "tied_resamples": 0,
                "names": names, "cll": {n: 0.0 for n in names},
                "params": {n: [1.0] * he.NPAR[he.base_of(n)] for n in names},
                "support": {n: 1.0 / len(names) for n in names}, "confidence_set": names,
                "call": "undetermined", "n_families": len(families),
                "n_units": len(set(blocks.values())) if blocks else len(families)}

    monkeypatch.setattr(he, "analyse", stub)
    return rec


def _write(tmp_path, trees, order=None, imap_order=None, extra=None):
    tmp_path.mkdir(parents=True, exist_ok=True)
    rows, genes = [], []
    for fam in order or sorted(trees):
        path = tmp_path / f"{fam}.nwk"
        path.write_text(trees[fam] + "\n")
        rows.append(f"{fam}\t{path}")
        genes += _leaves(trees[fam])
    for name, lines in (extra or {}).items():
        (tmp_path / name).write_text("\n".join(lines) + "\n")
    genes = sorted(genes) if imap_order is None else imap_order(sorted(genes))
    (tmp_path / "gf.txt").write_text("\n".join(rows) + "\n")
    (tmp_path / "imap.txt").write_text("".join(f"{g}\t{_species(g)}\n" for g in genes))
    return str(tmp_path / "gf.txt"), str(tmp_path / "imap.txt")


def _run(tmp_path, gf, imap, **kw):
    return he.hybrid_event_main(gf, imap, "H", "P", "Q", "E", str(tmp_path / "out"), root_species="O",
                                n_boot=100, **kw)


def _shuffle_children(nwk, rng):
    t = Tree(nwk, format=1)
    for node in t.traverse():
        if node.children:
            children = node.children[:]
            rng.shuffle(children)
            node.children = children
    return t.write(format=9)


# ------------------------------------------------------------------ G2 (passing)

def test_g2_quintets_invariant_to_newick_child_order_and_input_rooting():
    rng = random.Random(20261213)
    g2s = {g: _species(g) for nwk in TREES.values() for g in _leaves(nwk)}
    for fam, nwk in TREES.items():
        ref, why = he.family_quintets(Tree(nwk, format=1), g2s, "H", "P", "Q", "E", root_species="O")
        assert why is None
        for _ in range(5):
            t = Tree(_shuffle_children(nwk, rng), format=1)
            t.set_outgroup(rng.choice(t.get_leaves()))  # any input rooting; --root_species re-roots
            q, why = he.family_quintets(t, g2s, "H", "P", "Q", "E", root_species="O")
            assert why is None and sorted(q) == sorted(ref), fam


def test_g2_main_input_invariant_to_list_and_imap_order(tmp_path, seen):
    _run(tmp_path / "a", *_write(tmp_path / "a", TREES))
    ref = dict(seen)
    gf, imap = _write(tmp_path / "b", TREES, order=["F3", "F1", "F4", "F2"],
                      imap_order=lambda g: list(reversed(g)))
    _run(tmp_path / "b", gf, imap)
    assert seen["families"] == ref["families"]
    for name in ("hybrid_event_families.tsv", "hybrid_event_call.txt"):
        assert (tmp_path / "a" / "out" / name).read_text() == (tmp_path / "b" / "out" / name).read_text()


def test_g4_gene_blocks_reach_the_resampling(tmp_path, seen):
    """WD4-M1: mutant M009 (hybrid_event_main ``blocks=fam_block or None`` -> ``and``) dropped --gene_blocks
    from the analysis and survived test_hybrid_event.py (which tests blocks in analyse() only)."""
    gf, imap = _write(tmp_path, TREES, extra={"blocks.txt": ["H_a1\tblk1", "H_a2\tblk1", "H_a3\tblk2"]})
    _run(tmp_path, gf, imap, gene_blocks=str(tmp_path / "blocks.txt"))
    assert seen["blocks"] == {"F1": "blk1", "F2": "blk1", "F3": "blk2", "F4": "family:F4"}
    call = (tmp_path / "out" / "hybrid_event_call.txt").read_text()
    assert "resampling_units\t3 (blocks)" in call


# ------------------------------------------------------------------ WD4-01..05 (fixed, folder 68)

def test_root_species_genes_forming_a_clade_are_used():
    """Two --root_species genes that form a clade: _root sets the outgroup on the first one, so their
    common ancestor is the new root and every such family is skipped as 'not monophyletic'."""
    nwk = "((((H_a1,P_a1),(H_b1,Q_a1)),E_a1),(O_a1,O_b1));"
    g2s = {g: _species(g) for g in _leaves(nwk)}
    for variant in (nwk, "((H_a1,P_a1),(H_b1,Q_a1),(E_a1,(O_a1,O_b1)));", "(O_a1,(O_b1,(((H_a1,P_a1),(H_b1,Q_a1)),E_a1)));"):
        q, why = he.family_quintets(Tree(variant, format=1), g2s, "H", "P", "Q", "E", root_species="O")
        assert why is None and len(q) == 1, (variant, why)
    q, why = he.family_quintets(Tree("((((H_a1,P_a1),(H_b1,O_b1)),E_a1),O_a1);", format=1),
                                dict(g2s, O_b1="O"), "H", "P", "Q", "E", root_species="O")
    assert q == [] and why == "--root_species genes not monophyletic"


@pytest.mark.parametrize("option", ["subgenome_labels", "gene_blocks"])
def test_gene_listed_twice_with_different_values_is_an_input_error(tmp_path, seen, option):
    """--subgenome_labels / --gene_blocks are read with read_two_columns, not read_two_column_map:
    a gene listed twice with different values silently takes the last value."""
    rows = {"subgenome_labels": ["H_a1\tA", "H_b1\tB", "H_a3\tA", "H_b3\tB", "H_a1\tB"],
            "gene_blocks": ["H_a1\tblk1", "H_a3\tblk1", "H_a1\tblk2"]}[option]
    gf, imap = _write(tmp_path, TREES, extra={"side.txt": rows})
    with pytest.raises(he.InputError):
        _run(tmp_path, gf, imap, **{option: str(tmp_path / "side.txt")})


def test_gene_blocks_matching_no_used_family_is_reported(tmp_path, seen, caplog):
    """--gene_blocks whose gene IDs match no hybrid gene (here: other case): every family would become its
    own unit, yet the call file said 'resampling_units N (blocks)' and nothing was logged. This is an
    InputError, not a warning (Duet R3-41: the test accepted either outcome)."""
    gf, imap = _write(tmp_path, TREES, extra={"blocks.txt": ["h_a1\tblk1", "h_a2\tblk1", "h_a3\tblk1"]})
    with pytest.raises(he.InputError, match=r"--gene_blocks: .* none of the 4 used families is in the file"):
        _run(tmp_path, gf, imap, gene_blocks=str(tmp_path / "blocks.txt"))


def test_gene_blocks_partly_matching_gives_one_warning_with_counts(tmp_path, seen, caplog):
    gf, imap = _write(tmp_path, TREES, extra={"blocks.txt": ["H_a1\tblk1", "h_a2\tblk1", "H_a3\tblk1"]})
    with caplog.at_level(logging.WARNING):
        _run(tmp_path, gf, imap, gene_blocks=str(tmp_path / "blocks.txt"))
    msgs = [r.getMessage() for r in caplog.records if r.levelno >= logging.WARNING and "gene_blocks" in r.getMessage()]
    assert len(msgs) == 1 and "2 of 4 used families" in msgs[0], msgs
    assert seen["blocks"] == {"F1": "blk1", "F2": "family:F2", "F3": "blk1", "F4": "family:F4"}


def test_unary_node_is_an_input_error_not_a_traceback(tmp_path):
    """A tree with a one-child internal node ('(E_a1)') ends in a ValueError traceback in _to_tuple
    (exit 1); Hybrid_Event is not in COMMANDS_ISOLATING_TREE_ERRORS, so the whole run stops."""
    gf, imap = _write(tmp_path, {"F1": "((((H_a1,P_a1),(H_b1,Q_a1)),(E_a1)),O_a1);"})
    r = subprocess.run([sys.executable, "-m", "phylotracer.Phylo_Tracer", "Hybrid_Event", "--input_GF_list", gf,
                        "--input_imap", imap, "--hybrid", "H", "--parents", "P", "Q", "--outgroup_species", "E",
                        "--root_species", "O", "--n_boot", "100", "--output_dir", str(tmp_path / "out")],
                       capture_output=True, text=True, env=dict(os.environ, PYTHONPATH=REPO))
    # an input error (exit 2) or a used/skipped tree (exit 0) are fine; a traceback is not
    # (since Duet R3-18 the one-child node is removed when the tree is read and the family is used)
    assert r.returncode in (0, 2) and "Traceback" not in r.stderr, r.stderr[-300:]


def test_unary_node_family_is_used_as_without_the_node(tmp_path, seen):
    """WD4-04 skipped a family with a one-child node; since Duet R3-18 the shared tree readers remove
    such nodes (the topology is the same), so the family is used like the tree without the node."""
    trees = dict(TREES, F5="((((H_a5,P_a5),(H_b5,Q_a5)),(E_a5)),O_a5);")
    _run(tmp_path, *_write(tmp_path, trees))
    assert sorted(seen["families"]) == ["F1", "F2", "F3", "F4", "F5"]
    plain = he.family_quintets(Tree("((((H_a5,P_a5),(H_b5,Q_a5)),E_a5),O_a5);"), _species_map(trees),
                               "H", "P", "Q", "E", root_species="O")[0]
    assert seen["families"]["F5"] == plain
    assert "node with one child" not in (tmp_path / "out" / "hybrid_event_call.txt").read_text()


def _species_map(trees):
    return {g: _species(g) for nwk in trees.values() for g in _leaves(nwk)}


def test_call_from_fewer_than_20_families_is_flagged(tmp_path, seen, caplog):
    """docs/limitations.rst: treat a call from fewer than ~20 used families as unreliable (R1 failed with
    2-15 families). The run makes a call from 4 families with no warning and nothing in the call file."""
    gf, imap = _write(tmp_path, TREES)
    with caplog.at_level(logging.WARNING):
        _run(tmp_path, gf, imap)
    call = (tmp_path / "out" / "hybrid_event_call.txt").read_text()
    warned = any("famil" in r.getMessage() for r in caplog.records if r.levelno >= logging.WARNING)
    assert warned and "warning\tfewer than about 20 used families: treat the call as unreliable\n" in call
