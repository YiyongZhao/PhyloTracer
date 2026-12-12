"""A gene tree without branch lengths must not come back with invented lengths.

Audit 2026-12-11 (item P1, zero versus missing branch lengths): ete3 gives every
branch of a Newick tree without lengths the default length 1.0, and every
command that writes trees wrote that value (``:1``; after collapsing, merged
edges ``:2``). A cladogram thus came back as a tree with unit branch lengths
that no inference program produced. Zero lengths are real values and stay.

OrthoFilter_LB needs branch lengths: since audit round 2 it skips a tree without
any length (skipped_trees.tsv, category no_branch_lengths) instead of writing it.
"""

import os
import re
import subprocess
import sys

import pytest

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))

NO_LENGTHS = "(((A_1,B_1)90,(A_2,B_2)80)70,(C_1,D_1)60);"
ZERO_LENGTHS = "(((A_1:0,B_1:0.1)90:0,(A_2:0.2,B_2:0)80:0.3)70:0.1,(C_1:0.4,D_1:0)60:0.2);"
LENGTH = re.compile(r":[+-]?(?:\d+\.?\d*|\.\d+)")

COMMANDS = {
    "PhyloTree_CollapseExpand": ["--support_value", "50"],
    "PhyloSupport_Scaler": ["--scale_to", "1"],
    "BranchLength_NumericConverter": ["--decimal_place", "3"],
    "Phylo_Rooter": ["--input_imap", "imap.tsv", "--input_sps_tree", "sp.nwk"],
    "OrthoFilter_LB": ["--input_imap", "imap.tsv"],
}


def _run(tmp_path, command):
    (tmp_path / "nolen.nwk").write_text(NO_LENGTHS + "\n")
    (tmp_path / "zero.nwk").write_text(ZERO_LENGTHS + "\n")
    (tmp_path / "gf.tsv").write_text(f"NL\t{tmp_path / 'nolen.nwk'}\nZL\t{tmp_path / 'zero.nwk'}\n")
    (tmp_path / "imap.tsv").write_text("".join(f"{g}\t{g[0]}\n" for g in
                                               ["A_1", "A_2", "B_1", "B_2", "C_1", "D_1"]))
    (tmp_path / "sp.nwk").write_text("((A,B),(C,D));\n")
    env = dict(os.environ, PYTHONPATH=REPO_ROOT, PYTHONHASHSEED="0", MPLBACKEND="Agg")
    out = tmp_path / f"out_{command}"
    p = subprocess.run([sys.executable, "-m", "phylotracer.Phylo_Tracer", command, "--input_GF_list", "gf.tsv",
                        *COMMANDS[command], "--output_dir", str(out)],
                       cwd=tmp_path, env=env, capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-2000:]
    found = {}
    for root, _, files in os.walk(out):
        for name in files:
            if name in ("NL.nwk", "ZL.nwk"):
                found[name[:2]] = open(os.path.join(root, name)).read().strip()
    if command == "OrthoFilter_LB":
        skipped = (out / "skipped_trees.tsv").read_text().splitlines()[1:]
        assert len(skipped) == 1 and skipped[0].startswith("NL\t") and "\tno_branch_lengths\t" in skipped[0]
        assert set(found) == {"ZL"}
    else:
        assert set(found) == {"NL", "ZL"}
    return found


@pytest.mark.parametrize("command", sorted(COMMANDS))
def test_missing_lengths_stay_missing_and_zero_lengths_stay_zero(tmp_path, command):
    out = _run(tmp_path, command)
    if "NL" in out:
        assert not LENGTH.search(out["NL"]), out["NL"]
        assert sorted(re.findall(r"[A-D]_\d", out["NL"])) == ["A_1", "A_2", "B_1", "B_2", "C_1", "D_1"]
    # negative control: the tree with lengths keeps them, zeros included
    lengths = [float(x[1:]) for x in LENGTH.findall(out["ZL"])]
    assert lengths and 0.0 in lengths and 0.4 in lengths
