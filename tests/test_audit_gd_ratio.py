"""GD_Detector gd_type_<mode>.tsv: GD, NUM and GD_ratio (audit round 2).

GD_ratio = GD / NUM is GD events per mapped gene-tree clade, so two successive
duplications in one clade give GD 2, NUM 1, GD_ratio 200 %. The behaviour is
pinned here and must be documented (it was not), so nobody reads the column as
the share of clades with a duplication.
"""

import os
import subprocess
import sys

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))

SP = "((A,B),C);"
# Two nested duplications at the (A,B) node, rooted on C.
GENE = ("((((A_1:1,B_1:1)100:1,(A_2:1,B_2:1)100:1)100:1,"
        "((A_3:1,B_3:1)100:1,(A_4:1,B_4:1)100:1)100:1)100:1,C_1:1);")


def test_gd_ratio_is_events_per_mapped_clade(tmp_path):
    (tmp_path / "sp.nwk").write_text(SP + "\n")
    (tmp_path / "t.nwk").write_text(GENE + "\n")
    (tmp_path / "gf.tsv").write_text(f"F1\t{tmp_path / 't.nwk'}\n")
    genes = [f"{s}_{i}" for s in "AB" for i in range(1, 5)] + ["C_1"]
    (tmp_path / "imap.tsv").write_text("".join(f"{g}\t{g[0]}\n" for g in genes))
    env = dict(os.environ, PYTHONPATH=REPO_ROOT)
    p = subprocess.run(
        [sys.executable, "-m", "phylotracer.Phylo_Tracer", "GD_Detector", "--input_GF_list", "gf.tsv",
         "--input_imap", "imap.tsv", "--input_sps_tree", "sp.nwk", "--output_dir", "o"],
        cwd=tmp_path, env=env, capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-2000:]
    rows = [line.rstrip("\n").split("\t") for line in open(tmp_path / "o" / "gd_type_relaxed.tsv")]
    head = rows[0]
    by_node = {r[0]: dict(zip(head, r)) for r in rows[1:]}
    ab = [r for r in by_node.values() if r["GD"] == "3"]
    assert len(ab) == 1, by_node
    assert ab[0]["NUM"] == "1" and ab[0]["GD_ratio"] == "300.00%"


def test_gd_type_columns_are_documented():
    readme = open(os.path.join(REPO_ROOT, "README.md")).read()
    docs = open(os.path.join(REPO_ROOT, "docs", "analyze.rst")).read()
    for text in (readme, docs):
        assert "GD_ratio" in text and "exceed 100 %" in text
        assert "NUM" in text
