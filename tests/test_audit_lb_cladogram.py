"""OrthoFilter_LB on a tree without branch lengths (audit round 2).

ete3 reads missing lengths as 1, so RRBR = (d - mean) / mean measured node
depth: in a pectinate cladogram of 12 tips the deepest tips have
RRBR (11 - 6.42) / 6.42 = 0.71 and were removed with --rrbr_cutoff 0.5 although
the tree says nothing about branch lengths.
Such a tree is now skipped (category no_branch_lengths); a tree with lengths
is filtered as before.
"""

import os
import subprocess
import sys

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
NAMES = [f"S{i}_1" for i in range(1, 13)]


def _comb(with_lengths):
    s = NAMES[0] + (":1" if with_lengths else "")
    for n in NAMES[1:]:
        s = f"({s},{n}:1):1" if with_lengths else f"({s},{n})"
    return s + ";"


def test_cladogram_is_skipped_tree_with_lengths_is_filtered(tmp_path):
    (tmp_path / "clad.nwk").write_text(_comb(with_lengths=False) + "\n")
    (tmp_path / "len.nwk").write_text(_comb(with_lengths=True) + "\n")
    (tmp_path / "gf.tsv").write_text(f"CLAD\t{tmp_path / 'clad.nwk'}\nLEN\t{tmp_path / 'len.nwk'}\n")
    (tmp_path / "imap.tsv").write_text("".join(f"{n}\tsp{n[1:].split('_')[0]}\n" for n in NAMES))
    env = dict(os.environ, PYTHONPATH=REPO_ROOT)
    p = subprocess.run(
        [sys.executable, "-m", "phylotracer.Phylo_Tracer", "OrthoFilter_LB", "--input_GF_list", "gf.tsv",
         "--input_imap", "imap.tsv", "--rrbr_cutoff", "0.5", "--output_dir", "o"],
        cwd=tmp_path, env=env, capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-1500:]
    skipped = (tmp_path / "o" / "skipped_trees.tsv").read_text().splitlines()[1:]
    assert len(skipped) == 1 and skipped[0].startswith("CLAD\t") and "\tno_branch_lengths\t" in skipped[0]
    clad_del = tmp_path / "o" / "delete_gene" / "CLAD.delete_gene.tsv"
    assert not clad_del.exists() or clad_del.read_text().splitlines()[1:] == []
    len_del = (tmp_path / "o" / "delete_gene" / "LEN.delete_gene.tsv").read_text().splitlines()[1:]
    assert len_del, "the deepest tips exceed RRBR 0.5 when the lengths are real"
