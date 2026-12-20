"""Duet round 3, R3-15: the few-data warning of Hybrid_Event counts resampling units.

With --gene_blocks the bootstrap resamples blocks; 25 used families in 1-2 blocks give a support near 1
from almost no independent information, yet the warning looked only at the number of families.
The fit is replaced by a stub (as in test_wd4_addendum.py), so every test runs in well under a second.
"""
import logging

import pytest

from phylotracer import Hybrid_Event as he

N_FAM = 25  # > MIN_FAMILIES
TREE = "((((H_a{i},P_a{i}),(H_b{i},Q_a{i})),E_a{i}),O_a{i});"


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


def _inputs(tmp_path, n_fam, n_blocks=None):
    rows, imap, blocks = [], [], []
    for i in range(n_fam):
        nwk = TREE.format(i=i)
        p = tmp_path / f"F{i:02d}.nwk"
        p.write_text(nwk + "\n")
        rows.append(f"F{i:02d}\t{p}")
        for g in ("H_a", "H_b", "P_a", "Q_a", "E_a", "O_a"):
            imap.append(f"{g}{i}\t{g[0]}")
        if n_blocks:
            blocks.append(f"H_a{i}\tblk{i % n_blocks}")
    (tmp_path / "gf.txt").write_text("\n".join(rows) + "\n")
    (tmp_path / "imap.txt").write_text("\n".join(imap) + "\n")
    kw = {}
    if n_blocks:
        (tmp_path / "blocks.txt").write_text("\n".join(blocks) + "\n")
        kw["gene_blocks"] = str(tmp_path / "blocks.txt")
    return str(tmp_path / "gf.txt"), str(tmp_path / "imap.txt"), kw


def _run(tmp_path, n_fam, n_blocks, caplog):
    gf, imap, kw = _inputs(tmp_path, n_fam, n_blocks)
    with caplog.at_level(logging.WARNING):
        he.hybrid_event_main(gf, imap, "H", "P", "Q", "E", str(tmp_path / "out"), root_species="O", n_boot=100,
                             **kw)
    warnings = [r.getMessage() for r in caplog.records if r.levelno >= logging.WARNING]
    call = (tmp_path / "out" / "hybrid_event_call.txt").read_text()
    return warnings, call


@pytest.mark.parametrize("n_blocks", [1, 2])
def test_few_blocks_are_flagged_although_families_are_many(tmp_path, seen, caplog, n_blocks):
    warnings, call = _run(tmp_path, N_FAM, n_blocks, caplog)
    assert len(seen["families"]) == N_FAM and len(set(seen["blocks"].values())) == n_blocks
    assert any(f"only {n_blocks} resampling units" in w for w in warnings), warnings
    assert "warning\tfewer than about 20 resampling units (blocks): treat the call as unreliable\n" in call
    assert f"resampling_units\t{n_blocks} (blocks)\n" in call


def test_enough_blocks_give_no_warning(tmp_path, seen, caplog):
    warnings, call = _run(tmp_path, N_FAM, N_FAM, caplog)
    assert not [w for w in warnings if "unreliable" in w], warnings
    assert "\nwarning\t" not in call


@pytest.mark.parametrize("n_fam,flagged", [(N_FAM, False), (4, True)])
def test_family_mode_unchanged(tmp_path, seen, caplog, n_fam, flagged):
    warnings, call = _run(tmp_path, n_fam, None, caplog)
    assert seen["blocks"] is None
    msgs = [w for w in warnings if "unreliable" in w]
    line = "warning\tfewer than about 20 used families: treat the call as unreliable\n"
    if flagged:
        assert msgs == [f"Hybrid_Event: only {n_fam} used families; treat a call from fewer than about 20 used "
                        "families as unreliable (see the limitations in the documentation)"]
        assert line in call
    else:
        assert not msgs and line not in call
    assert f"resampling_units\t{n_fam} (families)\n" in call
