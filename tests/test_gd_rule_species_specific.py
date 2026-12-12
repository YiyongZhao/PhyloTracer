"""GD_Detector and GD_Loss_Tracker report the same duplications (5_revision/56).

A duplication mapped to a species-tree leaf is a species-specific duplication, not a GD:
GD types and loss paths are defined on the descendant lineages of an internal species-tree
node. With --dup_species_num 1 find_dup_node returns such nodes; GD_Detector skipped them
but GD_Loss_Tracker reported them, so the two modules gave different GD sets from the same
inputs and thresholds. Both now use drop_species_specific_duplications.
"""
import os
import subprocess
import sys

import pandas as pd

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))

SP = "((A,B),C);"
# (A_1,A_2): species-specific duplication (maps to leaf A);
# ((A_1,A_2),B_1) | (A_3,B_2): GD at the (A,B) node; root: speciation.
GENE = "((((A_1:1,A_2:1)100:1,B_1:1)100:1,(A_3:1,B_2:1)100:1)100:1,C_1:1);"


def _write(tmp_path):
    (tmp_path / "t.nwk").write_text(GENE + "\n")
    (tmp_path / "gf.tsv").write_text(f"F1\t{tmp_path / 't.nwk'}\n")
    (tmp_path / "imap.tsv").write_text("A_1\tA\nA_2\tA\nA_3\tA\nB_1\tB\nB_2\tB\nC_1\tC\n")
    (tmp_path / "sp.nwk").write_text(SP + "\n")


def _run(tmp_path, command, out):
    env = dict(os.environ, PYTHONPATH=REPO_ROOT, PYTHONHASHSEED="0")
    p = subprocess.run(
        [sys.executable, "-m", "phylotracer.Phylo_Tracer", command, "--input_GF_list", "gf.tsv",
         "--input_imap", "imap.tsv", "--input_sps_tree", "sp.nwk", "--gd_support", "0",
         "--subclade_support", "0", "--dup_species_num", "1", "--output_dir", str(tmp_path / out)],
        cwd=tmp_path, env=env, capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-2000:]


def test_detector_and_loss_tracker_report_the_same_gds(tmp_path):
    _write(tmp_path)
    _run(tmp_path, "GD_Detector", "det")
    _run(tmp_path, "GD_Loss_Tracker", "loss")
    det = pd.read_csv(tmp_path / "det" / "gd_result_relaxed.txt", sep="\t", dtype=str)
    loss = pd.read_csv(tmp_path / "loss" / "gd_loss.csv", dtype=str, keep_default_na=False)
    det_gds = set(zip(det["#tree_ID"], det["gd_node"]))
    loss_gds = set(zip(loss["Tree ID"], loss["GD node"]))
    assert det_gds == loss_gds, (det_gds, loss_gds)
    assert len(det_gds) == 1
    # no row is a species-specific duplication: the GD maps to an internal node
    assert set(loss["GD burst node"]) == set(det["level"]) and "A" not in set(loss["GD burst node"])
