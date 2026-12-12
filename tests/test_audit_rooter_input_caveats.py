"""Phylo_Rooter on cladograms and polytomies (audit round 2).

A polytomy is resolved arbitrarily in the written tree; the run says how many
trees are affected. The composite score with BLV and MAD/MinVar candidates was
removed in 1.1.0 (5_revision/41). These runs have fewer than 20 trees to learn the
EBc score (5_revision/45, which uses branch lengths) and use the 1.1.0 rules, which
do not use branch lengths, so cladograms are rooted like trees with lengths.
"""

import os
import subprocess
import sys

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))

SP = "((((A,B),C),(D,E)),O);"
TREES = {
    "LEN": "(((A_1:1,B_1:1)90:1,C_1:1)90:1,(D_1:1,E_1:1)90:1,O_1:1);",
    "CLAD": "(((A_1,B_1)90,C_1)90,(D_1,E_1)90,O_1);",
    "POLY": "((A_1:1,B_1:1,C_1:1)90:1,(D_1:1,E_1:1)90:1,O_1:1);",
}


def test_rooter_reports_cladograms_and_polytomies(tmp_path):
    (tmp_path / "sp.nwk").write_text(SP + "\n")
    rows = []
    for tid, nwk in TREES.items():
        (tmp_path / f"{tid}.nwk").write_text(nwk + "\n")
        rows.append(f"{tid}\t{tmp_path / (tid + '.nwk')}")
    (tmp_path / "gf.tsv").write_text("\n".join(rows) + "\n")
    (tmp_path / "imap.tsv").write_text("".join(f"{g}_1\t{g}\n" for g in "ABCDEO"))
    env = dict(os.environ, PYTHONPATH=REPO_ROOT)
    p = subprocess.run(
        [sys.executable, "-m", "phylotracer.Phylo_Tracer", "Phylo_Rooter", "--input_GF_list", "gf.tsv",
         "--input_imap", "imap.tsv", "--input_sps_tree", "sp.nwk", "--output_dir", "o"],
        cwd=tmp_path, env=env, capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-1500:]
    assert "no branch lengths" not in p.stderr
    assert "1 gene tree(s) contain polytomies (first: POLY)" in p.stderr
    # the polytomy is written resolved, with the inserted split marked 0:0
    assert ")0:0" in (tmp_path / "o" / "POLY.nwk").read_text()


# Simulated S4 family (S4_high_r02 F00090, IQ-TREE and true tree alike), written
# without lengths. With BLV and MAD/MinVar on node counts (before 1.1.0) the root fell between
# ((E,F),Ha_a) and (O,Ha_b); the true root separates the outgroup gene O.
SP_S4 = "(((((P1a,P1b),(Ha,Hb)),(P2a,P2b)),(E,F)),O);"
CLAD_S4 = "(O_F00090_O,((E_F00090_E,F_F00090_F),Ha_F00090_Ha_a),Ha_F00090_Ha_b);"


def test_cladogram_is_rooted_on_the_outgroup(tmp_path):
    from ete3 import Tree

    (tmp_path / "sp.nwk").write_text(SP_S4 + "\n")
    (tmp_path / "F.nwk").write_text(CLAD_S4 + "\n")
    (tmp_path / "gf.tsv").write_text(f"F\t{tmp_path / 'F.nwk'}\n")
    genes = Tree(CLAD_S4, format=9).get_leaf_names()
    (tmp_path / "imap.tsv").write_text("".join(f"{g}\t{g.split('_')[0]}\n" for g in genes))
    env = dict(os.environ, PYTHONPATH=REPO_ROOT)
    p = subprocess.run(
        [sys.executable, "-m", "phylotracer.Phylo_Tracer", "Phylo_Rooter", "--input_GF_list", "gf.tsv",
         "--input_imap", "imap.tsv", "--input_sps_tree", "sp.nwk", "--output_dir", "o"],
        cwd=tmp_path, env=env, capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-1500:]
    rooted = Tree((tmp_path / "o" / "F.nwk").read_text(), format=1)
    sides = sorted(sorted(child.get_leaf_names()) for child in rooted.get_children())
    assert ["O_F00090_O"] in sides, sides
