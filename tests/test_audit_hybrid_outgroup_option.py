"""Hybrid_Tracer --outgroup_species without --mrca_node (audit round 2).

The option only applies to the GD node chosen with --mrca_node. Without it the
run used to log "ignored" at INFO level and carry on, so the user's outgroup
was silently not used. It is now a usage error (exit 2).
"""

import os
import subprocess
import sys

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))


def _inputs(d):
    (d / "sp.nwk").write_text("((A,B),C);\n")
    (d / "t.nwk").write_text("((A_1:1,B_1:1)100:1,C_1:1);\n")
    (d / "a.fa").write_text(">A_1\nACGTACGTAC\n>B_1\nACGTACGTAA\n>C_1\nACGTACGTTT\n")
    (d / "gf.tsv").write_text(f"F1\t{d / 't.nwk'}\n")
    (d / "seq.tsv").write_text(f"F1\t{d / 'a.fa'}\n")
    (d / "imap.tsv").write_text("A_1\tA\nB_1\tB\nC_1\tC\n")


def _run(d, *extra):
    env = dict(os.environ, PYTHONPATH=REPO_ROOT)
    return subprocess.run(
        [sys.executable, "-m", "phylotracer.Phylo_Tracer", "Hybrid_Tracer", "--input_GF_list", "gf.tsv",
         "--input_Seq_GF_list", "seq.tsv", "--input_imap", "imap.tsv", "--input_sps_tree", "sp.nwk",
         *extra, "--output_dir", "o"],
        cwd=d, env=env, capture_output=True, text=True)


def test_outgroup_species_without_mrca_node_is_refused(tmp_path):
    _inputs(tmp_path)
    p = _run(tmp_path, "--outgroup_species", "C")
    assert p.returncode == 2, (p.returncode, p.stderr[-1500:])
    assert "--outgroup_species needs --mrca_node" in p.stderr


def test_outgroup_species_with_mrca_node_is_accepted(tmp_path):
    _inputs(tmp_path)
    p = _run(tmp_path, "--outgroup_species", "C", "--mrca_node", "A,B")
    assert "--outgroup_species needs --mrca_node" not in p.stderr
    assert p.returncode == 0, p.stderr[-1500:]
