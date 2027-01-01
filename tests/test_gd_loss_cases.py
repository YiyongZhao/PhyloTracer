"""GD_Loss_Tracker on hand-built families.

Species tree ((((X,Y),V),(Z,W)),O); numbered S0 = (X,Y), S1 = ((X,Y),V),
S2 = (Z,W), S3 = MRCA of V and Z, S4 = root (docs/gd_loss_tracker.rst).

F1: GD at S3, both copies hold V, Z, W only; X and Y are in the family (outside
    the GD). X and Y: path S3(2)->S1(2)->S0(0)->leaf(0), one direct 2_0 at S0;
    terminal 2_0 (copy AB lost).
F2: copy A = {V, Z, W}, copy B = {X, V, Z, W}; Y is in the family. X: 2_1 at S0
    (copy A lost), terminal 2_1. Y: 2_1 at S0 then 1_0 at Y, terminal 2_0, i.e.
    two transitions and the same terminal class as F1.
F3: GD at S2 with three Z genes in copy A and one in copy B: terminal 2_2.

Parsimony: X and Y share one drop at S0 -> one assignment per GD; accumulate:
two records (one per species path). Numeric paths are identical in both modes.
"""

import os
from pathlib import Path
import shutil
import subprocess
import sys

import pandas as pd
import pytest

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))

SP = "((((X,Y),V),(Z,W)),O);"
FAMILIES = {
    "F1": "(((V_1:1,(Z_1:1,W_1:1)100:1)100:1,(V_2:1,(Z_2:1,W_2:1)100:1)100:1)100:1,((X_1:1,Y_1:1)100:1,O_1:1)100:1);",
    "F2": "(((V_1:1,(Z_1:1,W_1:1)100:1)100:1,((X_2:1,V_2:1)100:1,(Z_2:1,W_2:1)100:1)100:1)100:1,(Y_1:1,O_1:1)100:1);",
    "F3": "((((((Z_1:1,Z_2:1)100:1,Z_3:1)100:1,W_1:1)100:1,(Z_4:1,W_2:1)100:1)100:1,X_1:1)100:1,O_1:1);",
}


def _write(tmp_path):
    imap, gf = [], []
    for fam, nwk in FAMILIES.items():
        for sp in "XYVZWO":
            for i in range(1, 5):
                nwk = nwk.replace(f"{sp}_{i}:", f"{fam}{sp}_{i}:")
        (tmp_path / f"{fam}.nwk").write_text(nwk + "\n")
        gf.append(f"{fam}\t{tmp_path / (fam + '.nwk')}")
        for sp in "XYVZWO":
            for i in range(1, 5):
                if f"{fam}{sp}_{i}:" in nwk:
                    imap.append(f"{fam}{sp}_{i}\t{sp}")
    (tmp_path / "gf.tsv").write_text("\n".join(gf) + "\n")
    (tmp_path / "imap.tsv").write_text("\n".join(imap) + "\n")
    (tmp_path / "sp.nwk").write_text(SP + "\n")


def _run(tmp_path, out, *extra, expect=0):
    _write(tmp_path)
    env = dict(os.environ, PYTHONPATH=REPO_ROOT, PYTHONHASHSEED="0")
    p = subprocess.run(
        [sys.executable, "-m", "phylotracer.Phylo_Tracer", "GD_Loss_Tracker", "--input_GF_list", "gf.tsv",
         "--input_imap", "imap.tsv", "--input_sps_tree", "sp.nwk", *extra, "--output_dir", out],
        cwd=tmp_path, env=env, capture_output=True, text=True)
    assert p.returncode == expect, p.stderr[-2000:]
    return p


def _tables(tmp_path, out):
    csv = pd.read_csv(tmp_path / out / "gd_loss.csv", dtype=str, keep_default_na=False)
    summ = pd.read_csv(tmp_path / out / "gd_loss_node_summary.tsv", sep="\t", dtype=str,
                       keep_default_na=False).set_index("Node")
    return csv, summ


def copy_legacy_results(destination):
    """Frozen hand-built output of 2018932, for legacy visualization tests only."""
    shutil.copytree(Path(__file__).parent / "data" / "gd_loss_legacy", destination)


def test_accumulate_rejected_before_running(tmp_path):
    p = _run(tmp_path, "removed", "--node_count_mode", "accumulate", expect=2)
    assert "accumulate" in p.stderr and "parsimony" in p.stderr
    assert not (tmp_path / "removed").exists()


@pytest.fixture(scope="module")
def current_and_archived(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("loss")
    _run(tmp, "pars", "--node_count_mode", "parsimony")
    copy_legacy_results(tmp / "acc")
    return _tables(tmp, "pars"), _tables(tmp, "acc")


def _row(csv, fam, species):
    r = csv[(csv["Tree ID"] == fam) & (csv["Species"] == species)]
    assert len(r) == 1
    return r.iloc[0]


def test_terminal_classes_and_paths(current_and_archived):
    (csv, _), _ = current_and_archived
    assert _row(csv, "F1", "X")["GD loss path"] == "S3(2)->S1(2)->S0(0)->X(0)"
    assert _row(csv, "F1", "X")["Species final loss type"] == "2_0"
    assert _row(csv, "F2", "X")["GD loss path"] == "S3(2)->S1(2)->S0(1)->X(1)"
    assert _row(csv, "F2", "X")["Species final loss type"] == "2_1"
    assert _row(csv, "F2", "X")["Lost copy"] == "A"
    assert _row(csv, "F2", "Y")["GD loss path"] == "S3(2)->S1(2)->S0(1)->Y(0)"
    assert _row(csv, "F2", "Y")["Species final loss type"] == "2_0"
    z = _row(csv, "F3", "Z")
    assert (z["GD subclade A gene count"], z["GD subclade B gene count"]) == ("3", "1")
    assert z["Species final loss type"] == "2_2"


def test_numeric_paths_identical_in_current_and_archived(current_and_archived):
    (pars, _), (acc, _) = current_and_archived
    key = ["Tree ID", "GD node", "Species", "GD loss path", "Species final loss type"]
    assert pars[key].sort_values(key).values.tolist() == acc[key].sort_values(key).values.tolist()


def test_shared_drop_counts_once_in_parsimony_and_per_path_in_accumulate(current_and_archived):
    (_, pars), (_, acc) = current_and_archived
    # S0: F1 has one direct 2_0 shared by X and Y; F2 one 2_1 shared by X and Y
    assert (pars.loc["S0", "P2_2"], pars.loc["S0", "P2_1"], pars.loc["S0", "P2_0"]) == ("0", "1", "1")
    assert (acc.loc["S0", "C2_0"], acc.loc["S0", "C2_1"], acc.loc["S0", "C1_0"]) == ("2", "2", "0")
    # F2/Y: 1_0 transition is preserved in archived accumulate output, excluded from formal P2_2/P2_1/P2_0 summary
    assert acc.loc["Y", "C1_0"] == "1"
    assert "Y" not in pars.index
    assert pars.loc["S3", "GD event count"] == "2" and pars.loc["S2", "GD event count"] == "1"


def test_gd_node_exact_mrca(tmp_path):
    _run(tmp_path, "zw", "--gd_node", "Z,W")
    csv, _ = _tables(tmp_path, "zw")
    assert set(csv["Tree ID"]) == {"F3"} and set(csv["GD burst node"]) == {"S2"}
    _run(tmp_path, "xz", "--gd_node", "X,Z")
    csv, _ = _tables(tmp_path, "xz")
    assert set(csv["Tree ID"]) == {"F1", "F2"}


@pytest.mark.parametrize("pairs", [["Z,W", "Q,Z"], ["Q,R"]])
def test_gd_node_with_an_unknown_species_stops(tmp_path, pairs):
    # mixed and all-invalid pairs are input errors (exit 2), never silently dropped
    extra = [a for p in pairs for a in ("--gd_node", p)]
    _run(tmp_path, "bad", *extra, expect=2)


@pytest.mark.parametrize("option, value", [
    ("--parsimony_min_support_species", "0"),
])
def test_parsimony_gate_out_of_range_is_refused(tmp_path, option, value):
    # a ratio above 1 rejected every internal clade and silently removed its losses
    p = _run(tmp_path, "gate", option, value, expect=2)
    assert option in p.stderr


def test_parsimony_ratio_option_is_removed(tmp_path):
    # The clade cover selects only
    # fully affected clades, so the affected fraction was always 1 and the option had no effect
    p = _run(tmp_path, "ratio", "--parsimony_min_support_ratio", "0.5", expect=2)
    assert "unrecognized arguments" in p.stderr


def test_parsimony_species_gate_skips_clade_without_reexpansion(tmp_path):
    # documented: a rejected clade is skipped, not re-expanded to its species
    _run(tmp_path, "g3", "--parsimony_min_support_species", "3")
    _, summ = _tables(tmp_path, "g3")
    assert "S0" not in summ.index
    assert "X" not in summ.index and "Y" not in summ.index
    assert summ.loc["S1", "P2_2"] == "2"
