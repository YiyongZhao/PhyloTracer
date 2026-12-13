"""Fixes of watchdog round 1 (5_revision/58_watchdog_r1_fixes): WD1-06 to WD1-12.

The G2/G3 harness (test_wd1_g2_determinism.py, test_wd1_g3_malformed_inputs.py) checks that a
run is no longer silent; these tests pin what the run now does.
"""

import os

from ete3 import Tree

from _wd1_helpers import run_cli
from test_wd1_g3_malformed_inputs import COMMANDS, write_clean, _tree, _rw, GF1, GF2
from phylotracer.input_checks import note_tree_values

IMAP = {f"{s}_{i}": s for s in "ABCDE" for i in range(1, 6)}


def _warnings(proc):
    return [line for line in proc.stderr.splitlines() if "WARNING" in line.upper()]


def _rows(path):
    with open(path) as handle:
        return [line.rstrip("\n").split("\t") for line in handle][1:]


# --- shared counts (note_tree_values) -------------------------------------------------------

def test_polytomy_count_needs_a_species_in_two_child_subtrees():
    poly = Tree("((A_1,B_1,A_2,B_2)90,E_1);")
    inside_child = Tree("(((A_1,A_2)90,B_1,C_1)80,E_1);")  # the duplication is a bifurcating node
    assert note_tree_values(poly, IMAP)["polytomy_duplicated_species"] == 1
    assert note_tree_values(inside_child, IMAP)["polytomy_duplicated_species"] == 0


def test_support_scale_counts():
    mixed = note_tree_values(Tree("(((A_1,B_1)0.9,C_1)90,(D_1,E_1)1);"))
    assert mixed["support_mixed_scale"] == 1          # 0.9 flagged, an integer 1 (bootstrap 1 %) is not
    assert note_tree_values(Tree("(((A_1,B_1)0.9,C_1)0.5,D_1);"))["support_mixed_scale"] == 0  # 0-1 tree
    assert note_tree_values(Tree("(((A_1,B_1)990,C_1)90,D_1);"))["support_above_100"] == 1
    assert note_tree_values(Tree("((A_1:1,B_1:-2):1,C_1:1);"))["negative_branch_length"] == 1


# --- WD1-12 GD_Detector / GD_Loss_Tracker polytomy warning ----------------------------------

def test_gd_commands_warn_about_polytomies_with_a_duplicated_species(tmp_path):
    for command in ("GD_Detector", "GD_Loss_Tracker"):
        work = tmp_path / command
        write_clean(str(work))
        _tree(str(work), "GF1", "((((A_1:1,B_1:1,A_2:1,B_2:1)90:1,(C_1:1,C_2:1)90:1)95:1,"
                                "(D_1:1,D_2:1)95:1)99:1,E_1:3);")
        proc = run_cli(work, [*COMMANDS[command], "--output_dir", "out"])
        assert proc.returncode == 0, proc.stderr[-1000:]
        hits = [w for w in _warnings(proc) if "polytomous node" in w]
        assert len(hits) == 1 and "1 gene tree(s) have 1 polytomous node(s)" in hits[0] and "GF1" in hits[0]


# --- WD1-06/08 negative branch lengths, WD1-09 support scales ------------------------------

def test_negative_branch_lengths_are_counted_once_per_run(tmp_path):
    write_clean(str(tmp_path))
    _tree(str(tmp_path), "GF2", GF2.replace("E_3:2", "E_3:-2"))
    for command in ("OrthoFilter_LB", "Phylo_Rooter"):
        proc = run_cli(tmp_path, [*COMMANDS[command], "--output_dir", f"out_{command}"])
        assert proc.returncode == 0, proc.stderr[-1000:]
        hits = [w for w in _warnings(proc) if "negative length" in w]
        assert len(hits) == 1 and "1 gene tree(s) have 1 branch(es)" in hits[0] and "GF2" in hits[0]


def test_collapse_expand_warns_that_a_fraction_in_a_percent_tree_is_read_as_percent(tmp_path):
    write_clean(str(tmp_path))
    _tree(str(tmp_path), "GF1", GF1.replace(")90:1,C_1", ")0.9:1,C_1"))
    proc = run_cli(tmp_path, [*COMMANDS["PhyloTree_CollapseExpand"], "--output_dir", "out"])
    assert proc.returncode == 0, proc.stderr[-1000:]
    assert any("between 0 and 1" in w and "GF1" in w for w in _warnings(proc))


def test_clean_example_like_supports_do_not_warn(tmp_path):
    """0-100 trees with an integer support of 1 (73 of the 100 example trees) are not flagged."""
    write_clean(str(tmp_path))
    _tree(str(tmp_path), "GF1", GF1.replace(")90:1,C_1", ")1:1,C_1"))
    proc = run_cli(tmp_path, [*COMMANDS["PhyloTree_CollapseExpand"], "--output_dir", "out"])
    assert proc.returncode == 0
    assert not any("support" in w and "scale" in w for w in _warnings(proc))


# --- WD1-07 unrooted gene trees in the filters ----------------------------------------------

def test_filters_skip_unrooted_gene_trees(tmp_path):
    write_clean(str(tmp_path))
    _tree(str(tmp_path), "GF2", "(((A_3:1,B_3:1)80:1,C_3:1)85:1,D_3:1,E_3:2);")
    for command in ("OrthoFilter_LB", "OrthoFilter_Mono"):
        out = f"out_{command}"
        proc = run_cli(tmp_path, [*COMMANDS[command], "--output_dir", out])
        assert proc.returncode == 0, proc.stderr[-1000:]
        skipped = _rows(tmp_path / out / "skipped_trees.tsv")
        assert [(r[0], r[3]) for r in skipped] == [("GF2", "unrooted_gene_tree")]
        assert not os.path.exists(tmp_path / out / "pruned_tree" / "GF2.nwk")
        assert os.path.exists(tmp_path / out / "pruned_tree" / "GF1.nwk")


# --- WD1-10/11 Tree_Comparator species tree --------------------------------------------------

def _comparator(tmp_path, sptree, *extra):
    write_clean(str(tmp_path))
    _rw(str(tmp_path), "sp.nwk", lambda s: sptree)
    return run_cli(tmp_path, [*COMMANDS["Tree_Comparator"], *extra, "--output_dir", "out"])


def test_unrooted_species_tree_is_refused_for_rooted_distances(tmp_path):
    proc = _comparator(tmp_path / "a", "(((A,B),C),D,E);\n")
    assert proc.returncode == 2 and "unrooted species tree" in proc.stderr
    proc = _comparator(tmp_path / "b", "(((A,B),C),D,E);\n", "--metric", "mulrf", "--rooted")
    assert proc.returncode == 2
    proc = _comparator(tmp_path / "c", "(((A,B),C),D,E);\n", "--metric", "mulrf")
    assert proc.returncode == 0, proc.stderr[-1000:]


def test_rooted_species_tree_gives_zero_for_an_agreeing_gene_tree(tmp_path):
    proc = _comparator(tmp_path, "((((A,B),C),D),E);\n")
    assert proc.returncode == 0, proc.stderr[-1000:]
    out = tmp_path / "out" / "tree_comparator_mode2.tsv"
    lines = open(out).read().splitlines()
    header = lines[0].split("\t")
    gf1 = next(line.split("\t") for line in lines[1:] if line.startswith("GF1\t"))
    assert gf1[header.index("distance")] == "0"


def test_species_missing_from_the_species_tree_are_named(tmp_path):
    write_clean(str(tmp_path))
    _rw(str(tmp_path), "imap", lambda s: s.replace("E_3\tE", "E_3\tZ"))
    proc = run_cli(tmp_path, [*COMMANDS["Tree_Comparator"], "--output_dir", "out"])
    assert proc.returncode == 0, proc.stderr[-1000:]
    assert any("not leaves of the species tree" in w and ": Z." in w for w in _warnings(proc))
