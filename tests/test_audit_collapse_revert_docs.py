"""PhyloTree_CollapseExpand --revert (audit round 2).

--revert collapses low-support branches and then resolves every polytomy into an
arbitrary binary order; the inserted branches have length 0 and support 0 and
the original split is not restored. The help and docs said "revert" / "expand
back", which suggests the input tree comes back.
"""

import os
import subprocess
import sys

from ete3 import Tree

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))


def test_revert_gives_inserted_zero_support_branches_not_the_input(tmp_path):
    # (A,B) and (A,B,C) have support 10 and are collapsed into one 5-way polytomy
    (tmp_path / "t.nwk").write_text("((((A:1,B:1)10:1,C:1)10:1,D:1)95:1,E:1,F:1);\n")
    (tmp_path / "gf.tsv").write_text(f"T\t{tmp_path / 't.nwk'}\n")
    env = dict(os.environ, PYTHONPATH=REPO_ROOT)
    p = subprocess.run(
        [sys.executable, "-m", "phylotracer.Phylo_Tracer", "PhyloTree_CollapseExpand", "--input_GF_list",
         "gf.tsv", "--support_value", "50", "--revert", "--output_dir", "o"],
        cwd=tmp_path, env=env, capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-1500:]
    out = Tree((tmp_path / "o" / "T.nwk").read_text(), format=0)
    inner = [n for n in out.traverse() if not n.is_leaf() and not n.is_root()]
    assert all(len(n.children) == 2 for n in out.traverse() if not n.is_leaf() and not n.is_root())
    assert any(n.support == 0 and n.dist == 0 for n in inner)
    assert 10 not in {n.support for n in inner}   # the input's supports do not come back


def test_revert_is_documented_as_arbitrary_not_restoring():
    readme = open(os.path.join(REPO_ROOT, "README.md")).read()
    docs = open(os.path.join(REPO_ROOT, "docs", "analyze.rst")).read()
    for text in (readme, docs):
        assert "back to binary form" not in text and "Revert the 'comb'" not in text
        assert "arbitrary binary" in text
