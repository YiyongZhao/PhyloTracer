"""OrthoFilter_Mono --method purity: --max_remove_fraction as a per-tree cap (audit, Q3).

Tree: 30 target tips (clade T) with one alien tip (x, y, z) nested in each of
three blocks of ten. Purity 30/33 = 0.909 < 0.95, so pruning starts. The cap
is max(int(fraction * 33), 1) tips for the whole tree, counted over all
pruning rounds, target clades and lineages.

Before the fix the cap was recomputed in every round on the pruned tree, so
with fraction 0.05 (cap 1) the run removed x in round 1 and y in round 2.
"""

import os
import subprocess
import sys

import pytest
from ete3 import Tree

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))


def _comb(names):
    s = names[0] + ":1"
    for n in names[1:]:
        s = f"({s},{n}:1)90:1"
    return s


def _write(d):
    t = [f"s{i}_1" for i in range(1, 31)]
    tree = ("((" + _comb(t[0:10] + ["x_1"]) + "," + _comb(t[10:20] + ["y_1"]) + ")90:1,"
            + _comb(t[20:30] + ["z_1"]) + ");")
    (d / "t.nwk").write_text(tree + "\n")
    (d / "gf.tsv").write_text(f"F1\t{d / 't.nwk'}\n")
    genes = t + ["x_1", "y_1", "z_1"]
    (d / "imap.tsv").write_text("".join(f"{g}\t{g.split('_')[0]}\n" for g in genes))
    (d / "taxa.tsv").write_text(
        "".join(f"{g}\t{'T' if g.startswith('s') else g[0].upper()}\n" for g in genes))
    sp = _comb([f"s{i}" for i in range(1, 31)])
    (d / "sp.nwk").write_text(f"({sp},(x:1,(y:1,z:1)90:1)90:1);\n")


def _removed(tmp_path, fraction):
    _write(tmp_path)
    out = tmp_path / f"o_{fraction}"
    env = dict(os.environ, PYTHONPATH=REPO_ROOT, PYTHONHASHSEED="0")
    p = subprocess.run(
        [sys.executable, "-m", "phylotracer.Phylo_Tracer", "OrthoFilter_Mono",
         "--input_GF_list", "gf.tsv", "--input_taxa", "taxa.tsv", "--input_imap", "imap.tsv",
         "--input_sps_tree", "sp.nwk", "--method", "purity", "--max_remove_fraction", str(fraction),
         "--output_dir", str(out)],
        cwd=tmp_path, env=env, capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-2000:]
    rows = (out / "delete_gene" / "F1.delete_gene.tsv").read_text().splitlines()[1:]
    removed = sorted(r.split("\t")[7] for r in rows if r.strip())
    pruned = (out / "pruned_tree" / "F1.nwk").read_text()
    kept = [g for g in [f"s{i}_1" for i in range(1, 31)] + ["x_1", "y_1", "z_1"] if g + ":" in pruned]
    return removed, kept


@pytest.mark.parametrize("fraction, expected", [
    (0.05, ["x_1"]),          # cap max(int(1.65), 1) = 1 for the whole tree
    (0.0, ["x_1"]),           # floor of one tip, as before
    (0.5, ["x_1", "y_1"]),    # cap 16 not binding; purity 30/31 >= 0.95 stops pruning
])
def test_cap_counts_every_round(tmp_path, fraction, expected):
    removed, kept = _removed(tmp_path, fraction)
    assert removed == expected
    assert len(kept) == 33 - len(expected)
    assert not set(expected) & set(kept)


def _write_two_lineages(d):
    """Clade T split into two paralogous lineages (10 tips + one alien each),
    separated by a pure clade O. Root purity of T is 20/32, so each block is
    its own dominant lineage and both are pruned in the same round."""
    t1 = [f"s{i}_1" for i in range(1, 11)]
    t2 = [f"s{i}_2" for i in range(1, 11)]
    o = [f"o{i}_1" for i in range(1, 11)]
    tree = "(" + _comb(t1 + ["x_1"]) + ",(" + _comb(o) + "," + _comb(t2 + ["y_1"]) + ")90:1);"
    (d / "t.nwk").write_text(tree + "\n")
    (d / "gf.tsv").write_text(f"F1\t{d / 't.nwk'}\n")
    genes = t1 + t2 + o + ["x_1", "y_1"]
    (d / "imap.tsv").write_text("".join(f"{g}\t{g.split('_')[0]}\n" for g in genes))
    (d / "taxa.tsv").write_text("".join(
        f"{g}\t{'T' if g.startswith('s') else ('O' if g.startswith('o') else g[0].upper())}\n"
        for g in genes))
    sp_t = _comb([f"s{i}" for i in range(1, 11)])
    sp_o = _comb([f"o{i}" for i in range(1, 11)])
    (d / "sp.nwk").write_text(f"(({sp_t},{sp_o})90:1,(x:1,y:1)90:1);\n")
    return len(genes)


@pytest.mark.parametrize("fraction, n_removed", [
    (0.05, 1),   # tree cap max(int(1.6), 1) = 1: the second lineage gets nothing
    (0.1, 2),    # tree cap 3 not binding: each lineage loses its alien
])
def test_cap_is_shared_by_lineages_in_one_round(tmp_path, fraction, n_removed):
    n = _write_two_lineages(tmp_path)
    out = tmp_path / "o"
    env = dict(os.environ, PYTHONPATH=REPO_ROOT, PYTHONHASHSEED="0")
    p = subprocess.run(
        [sys.executable, "-m", "phylotracer.Phylo_Tracer", "OrthoFilter_Mono",
         "--input_GF_list", "gf.tsv", "--input_taxa", "taxa.tsv", "--input_imap", "imap.tsv",
         "--input_sps_tree", "sp.nwk", "--method", "purity", "--max_remove_fraction", str(fraction),
         "--output_dir", str(out)],
        cwd=tmp_path, env=env, capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-2000:]
    rows = (out / "delete_gene" / "F1.delete_gene.tsv").read_text().splitlines()[1:]
    removed = sorted(r.split("\t")[7] for r in rows if r.strip())
    assert len(removed) == n_removed and set(removed) <= {"x_1", "y_1"}
    pruned = Tree((out / "pruned_tree" / "F1.nwk").read_text().strip(), format=0)
    assert len(pruned.get_leaves()) == n - n_removed


def _write_two_clades(d):
    """Two target clades, T and U (10 tips each), each with one alien tip nested
    inside. Both are pruned in the same round and draw on one tree cap."""
    t = [f"s{i}_1" for i in range(1, 11)]
    u = [f"u{i}_1" for i in range(1, 11)]
    tree = "(" + _comb(t + ["x_1"]) + "," + _comb(u + ["y_1"]) + ");"
    (d / "t.nwk").write_text(tree + "\n")
    (d / "gf.tsv").write_text(f"F1\t{d / 't.nwk'}\n")
    genes = t + u + ["x_1", "y_1"]
    (d / "imap.tsv").write_text("".join(f"{g}\t{g.split('_')[0]}\n" for g in genes))
    (d / "taxa.tsv").write_text("".join(
        f"{g}\t{'T' if g.startswith('s') else ('U' if g.startswith('u') else g[0].upper())}\n"
        for g in genes))
    sp_t = _comb([f"s{i}" for i in range(1, 11)])
    sp_u = _comb([f"u{i}" for i in range(1, 11)])
    (d / "sp.nwk").write_text(f"(({sp_t},{sp_u})90:1,(x:1,y:1)90:1);\n")
    return len(genes)


@pytest.mark.parametrize("fraction, n_removed", [
    (0.05, 1),   # tree cap max(int(1.1), 1) = 1 shared by clades T and U
    (0.1, 2),    # tree cap 2: each clade loses its alien
])
def test_cap_is_shared_by_target_clades_in_one_round(tmp_path, fraction, n_removed):
    n = _write_two_clades(tmp_path)
    out = tmp_path / "o"
    env = dict(os.environ, PYTHONPATH=REPO_ROOT, PYTHONHASHSEED="0")
    p = subprocess.run(
        [sys.executable, "-m", "phylotracer.Phylo_Tracer", "OrthoFilter_Mono",
         "--input_GF_list", "gf.tsv", "--input_taxa", "taxa.tsv", "--input_imap", "imap.tsv",
         "--input_sps_tree", "sp.nwk", "--method", "purity", "--max_remove_fraction", str(fraction),
         "--output_dir", str(out)],
        cwd=tmp_path, env=env, capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-2000:]
    rows = (out / "delete_gene" / "F1.delete_gene.tsv").read_text().splitlines()[1:]
    removed = sorted(r.split("\t")[7] for r in rows if r.strip())
    assert len(removed) == n_removed and set(removed) <= {"x_1", "y_1"}
    pruned = Tree((out / "pruned_tree" / "F1.nwk").read_text().strip(), format=0)
    assert len(pruned.get_leaves()) == n - n_removed
