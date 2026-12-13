"""Species named S<number> (audit round 2).

Commands that reconcile gene trees with the species tree name its internal
nodes S0, S1, ... and look them up by name. With species named S1..S4,
GD_Detector skipped the tree ('Node not found') and GD_Loss_Tracker reported
one of the two GD events. Such names are now refused before any output (exit 2);
the same data with other names runs as before.
"""

import os
import subprocess
import sys

import pytest

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
GENE_TREE = ("(((a_1:1,b_1:1)100:1,(a_2:1,b_2:1)100:1)100:1,"
             "((c_1:1,d_1:1)100:1,(c_2:1,d_2:1)100:1)100:1);")


def _run(tmp_path, prefix, command):
    (tmp_path / "sp.nwk").write_text(f"(({prefix}1,{prefix}2),({prefix}3,{prefix}4));\n")
    (tmp_path / "t.nwk").write_text(GENE_TREE + "\n")
    (tmp_path / "gf.tsv").write_text(f"F1\t{tmp_path / 't.nwk'}\n")
    (tmp_path / "imap.tsv").write_text("".join(
        f"{g}_{k}\t{prefix}{i}\n" for i, g in enumerate("abcd", 1) for k in (1, 2)))
    env = dict(os.environ, PYTHONPATH=REPO_ROOT)
    return subprocess.run(
        [sys.executable, "-m", "phylotracer.Phylo_Tracer", command, "--input_GF_list", "gf.tsv",
         "--input_imap", "imap.tsv", "--input_sps_tree", "sp.nwk", "--output_dir", "o"],
        cwd=tmp_path, env=env, capture_output=True, text=True)


@pytest.mark.parametrize("command", ["GD_Detector", "GD_Loss_Tracker"])
def test_species_named_s_number_are_refused(tmp_path, command):
    p = _run(tmp_path, "S", command)
    assert p.returncode == 2, (p.returncode, p.stderr[-1500:])
    assert "species named S1, S2, S3, S4 have the form S<number>" in p.stderr


def test_other_names_find_both_gd_events(tmp_path):
    p = _run(tmp_path, "X", "GD_Loss_Tracker")
    assert p.returncode == 0, p.stderr[-1500:]
    rows = (tmp_path / "o" / "gd_loss.csv").read_text().splitlines()[1:]
    assert {r.split(",")[1] for r in rows} == {"1", "2"}


def test_phylo_rooter_roots_a_species_named_s12(tmp_path):
    """Phylo_Rooter does not number the species tree (folder 70, item 5): a species named S12 is
    accepted and its gene tree is rooted on it, exactly as with another name."""
    from ete3 import Tree
    from _release_helpers import cli, write_inputs
    tree = ("((E_1:1.04,D_1:0.46):0.26,((C_1:0.09,(B_1:0.36,A_1:1.42):0.08):1.23,"
            "(C_2:0.34,B_2:1.45):1.64):1.8);")
    rooted = {}
    for name in ("S12", "Z"):
        d = tmp_path / name
        d.mkdir()
        write_inputs(d, {"T": tree.replace("E_1", f"{name}_1")}, species_tree=f"(((A,B),(C,D)),{name});")
        p = cli(d, "Phylo_Rooter", "--input_GF_list", "gf.txt", "--input_imap", "imap",
                "--input_sps_tree", "sp.nwk", "--output_dir", "o")
        assert p.returncode == 0, p.stderr[-1500:]
        rooted[name] = (d / "o" / "T.nwk").read_text()
    root_sides = sorted(sorted(c.get_leaf_names()) for c in Tree(rooted["S12"]).children)
    assert ["S12_1"] in root_sides
    assert rooted["S12"] == rooted["Z"].replace("Z_1", "S12_1")
