"""Confirmed items of the external review of release/v1.1.0-prep (5_revision/51_external_review_check),
fixed in 5_revision/52_external_review_fixes. Each test failed on b2485e6e.

S1/S2  OrthoFilter_Mono: lineage labels were written into leaf names and read back up to the first "_";
       a label with "_" was truncated and a gene without a label became the lineage "<voucher>".
M3     A missing support on a 0-1 scale tree was ete3's default 1.0 (= 100 %).
M8     Ortho_Retriever: a tie between the two sides of a duplication was decided by Newick child order.
M9     Ortho_Retriever: a gene without a length counted as length 0, silently.
M14    Tree_Comparator species_rf read an unrooted gene tree (root with > 2 children) as rooted.
M15    The gene-to-species map was parsed twice (stripped in the checks, not stripped in the commands).
M6     Species of the species tree that are not in --input_imap were accepted without a message.
"""
import csv
import glob
import math
import os
import subprocess
import sys

import pytest
from ete3 import Tree

from phylotracer import gene_id_transfer, get_node_support, read_tree, support_passes
from phylotracer.Ortho_Retriever import get_preferred_sister_subclade

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
EXAMPLES = os.path.join(REPO, "example_data")


def cli(cwd, *args):
    return subprocess.run(
        [sys.executable, "-m", "phylotracer.Phylo_Tracer", *args],
        cwd=cwd, env=dict(os.environ, PYTHONPATH=REPO, PYTHONHASHSEED="0", QT_QPA_PLATFORM="offscreen"),
        capture_output=True, text=True)


def write(path, text):
    path.write_text(text)
    return str(path)


def caterpillar(names):
    nwk = names[0]
    for n in names[1:]:
        nwk = f"({nwk},{n})"
    return nwk


# ---------------------------------------------------------------- S1 / S2: OrthoFilter_Mono labels

T = [f"T{i}_g" for i in range(12)]
B = [f"B{i}_g" for i in range(9)]
NESTED = "B9_g"   # sits next to T1_g inside lineage T


def mono(tmp_path, taxa, *extra, supports=True, stderr=None):
    """Lineage T (12 genes) with B9_g nested next to T1_g, lineage B (9 genes), outgroup O_g."""
    inner = list(T)
    inner[1] = f"({T[1]},{NESTED})"
    t = Tree(f"(({caterpillar(inner)},{caterpillar(B)}),O_g);")
    for n in t.traverse():
        if not n.is_leaf():
            n.support = 100
        n.dist = 0.1
    genes = t.get_leaf_names()
    species = [g.split("_")[0] for g in genes]
    sp = f"(({caterpillar([s for s in species if s.startswith('T')])},{caterpillar(sorted(s for s in species if s.startswith('B')))}),O);"
    write(tmp_path / "GF1.nwk", t.write(format=0 if supports else 5) + "\n")
    write(tmp_path / "gf.list", f"GF1\t{tmp_path / 'GF1.nwk'}\n")
    write(tmp_path / "imap", "".join(f"{g}\t{g.split('_')[0]}\n" for g in genes))
    write(tmp_path / "taxa", "".join(f"{g}\t{taxa[g]}\n" for g in genes if g in taxa))
    write(tmp_path / "sp.nwk", sp + "\n")
    p = cli(tmp_path, "OrthoFilter_Mono", "--input_GF_list", "gf.list", "--input_imap", "imap", "--input_taxa", "taxa",
            "--input_sps_tree", "sp.nwk", "--output_dir", "out", *extra)
    assert p.returncode == 0, p.stderr
    if stderr is not None:
        stderr.append(p.stderr)
    out = Tree(open(glob.glob(str(tmp_path / "out" / "pruned_tree" / "GF1*"))[0]).read().strip())
    rows = list(csv.DictReader(open(tmp_path / "out" / "delete_gene" / "GF1.delete_gene.tsv"), delimiter="\t"))
    return set(genes), set(out.get_leaf_names()), rows


def labels(t="Clade_T", b="Clade_B", o="Clade_O"):
    return {**{g: t for g in T}, **{g: b for g in B + [NESTED]}, "O_g": o}


@pytest.mark.parametrize("method", ["nested", "purity"])
def test_mono_label_with_underscore_is_not_truncated(tmp_path, method):
    genes, kept, rows = mono(tmp_path, labels(), "--method", method)
    # b2485e6e: every label became "Clade", nothing was removed, leaves were written as "B_xyz_1"
    assert genes - kept == {NESTED}
    assert kept <= genes
    removed = [r for r in rows if r["removed_flag"] == "1"]
    assert [r["removed_tips_original"] for r in removed] == [NESTED]
    if method == "nested":
        assert removed[0]["host_clade"] == "Clade_T"


@pytest.mark.parametrize("method", ["nested", "purity"])
def test_mono_unlabelled_gene_is_never_removed_and_keeps_its_name(tmp_path, method):
    taxa = labels("T", "B", "O")
    del taxa[NESTED]
    genes, kept, rows = mono(tmp_path, taxa, "--method", method)
    # b2485e6e: B9_g was read as lineage "<voucher>", removed, and other leaves could be written as "1"
    assert kept == genes
    assert not [r for r in rows if r["removed_flag"] == "1"]


def test_mono_unlabelled_gene_in_sister_set_blocks_the_removal(tmp_path):
    """Documented rule: an unlabelled gene counts as an unknown lineage, never as the host."""
    taxa = labels("T", "B", "O")
    del taxa[T[1]]  # the sister of the nested B gene has no label
    genes, kept, _ = mono(tmp_path, taxa)
    assert kept == genes


@pytest.mark.parametrize("cutoff, warned", [("70", True), ("0", False)])
def test_mono_warns_when_support_cutoff_cannot_be_applied(tmp_path, cutoff, warned):
    """Coordinator item (52): a tree without support values counts every nesting as 100 %; say so once."""
    err = []
    genes, kept, _ = mono(tmp_path, labels(), "--support_cutoff", cutoff, supports=False, stderr=err)
    assert genes - kept == {NESTED}            # removal behaviour unchanged (topology alone)
    assert ("1 of 1 gene trees have no support values" in err[0]) is warned


# ---------------------------------------------------------------- M3: missing support

def test_missing_support_is_unknown_not_one():
    t = read_tree("((A_1,B_1)0.3,(A_2,B_2));")
    right = t.children[1]
    assert math.isnan(right.support)
    assert get_node_support(t, 1.0) == 0.3          # root edge: the labelled side (was 1.0)
    assert not support_passes(t, 50, 1.0)


def test_missing_inner_support_passes_no_positive_cutoff(caplog):
    t = read_tree("(((A,B),C)0.9,(D,E)0.9);")
    ab = t.get_common_ancestor("A", "B")
    assert math.isnan(get_node_support(ab, 1.0))
    assert not support_passes(ab, 0.01, 1.0) and not support_passes(ab, 50, 1.0)
    assert support_passes(ab, 0, 1.0)              # cutoff 0 = no filter (watchdog 81 M1)
    assert "1 internal node(s) have no support value" in caplog.text


def test_tree_without_any_support_keeps_current_behaviour():
    t = read_tree("(((A,B),C),(D,E));")
    assert all(n.support == 1.0 for n in t.traverse())
    assert support_passes(t.get_common_ancestor("A", "B"), 50, 1.0)


def _gd_run(tmp_path, newick, tag):
    d = tmp_path / tag
    d.mkdir()
    write(d / "t.nwk", newick + "\n")
    write(d / "gf.txt", f"f1\t{d / 't.nwk'}\n")
    write(d / "imap.txt", "A_1\tA\nB_1\tB\nA_2\tA\nB_2\tB\n")
    write(d / "sp.nwk", "(A,B);\n")
    p = cli(d, "GD_Detector", "--input_GF_list", "gf.txt", "--input_imap", "imap.txt", "--input_sps_tree", "sp.nwk",
            "--gd_support", "50", "--output_dir", "out")
    assert p.returncode == 0, p.stderr
    rows = [line for line in open(d / "out" / "gd_result_relaxed.txt") if line.strip() and not line.startswith("#")]
    return rows


def test_gd_detector_root_edge_uses_labelled_side(tmp_path):
    # b2485e6e: max(0.3, 1.0) = 100 % passed --gd_support 50
    assert _gd_run(tmp_path, "((A_1,B_1)0.3,(A_2,B_2));", "partial") == []
    assert _gd_run(tmp_path, "((A_1,B_1)0.3,(A_2,B_2)0.3);", "full") == []
    assert _gd_run(tmp_path, "((A_1,B_1)0.9,(A_2,B_2));", "high") != []
    assert _gd_run(tmp_path, "((A_1,B_1),(A_2,B_2));", "none") != []   # no supports at all: unchanged


def test_scaler_does_not_invent_100(tmp_path):
    write(tmp_path / "t.nwk", "(((A:1,B:1):1,C:1)0.9:1,(D:1,E:1)0.8:1);\n")
    write(tmp_path / "gf.txt", f"t\t{tmp_path / 't.nwk'}\n")
    p = cli(tmp_path, "PhyloSupport_Scaler", "--input_GF_list", "gf.txt", "--scale_to", "100", "--output_dir", "out")
    assert p.returncode == 0, p.stderr
    out = open(tmp_path / "out" / "t.nwk").read().strip()
    assert out == "(((A:1,B:1):1,C:1)90:1,(D:1,E:1)80:1);"   # was (A:1,B:1)100:1


# ---------------------------------------------------------------- M8 / M9: Ortho_Retriever

def _ortho(tmp_path, newick, tag, lengths):
    d = tmp_path / tag
    d.mkdir()
    write(d / "t.nwk", newick + "\n")
    write(d / "gf.txt", f"f1\t{d / 't.nwk'}\n")
    write(d / "imap.txt", "A_1\tA\nB_1\tB\nA_2\tA\nB_2\tB\nC_1\tC\n")
    write(d / "len.txt", "".join(f"{g}\t{n}\n" for g, n in lengths.items()))
    return d, cli(d, "Ortho_Retriever", "--input_GF_list", "gf.txt", "--input_imap", "imap.txt",
                  "--input_gene_length", "len.txt", "--output_dir", "out")


EQUAL = {g: 100 for g in ("A_1", "B_1", "A_2", "B_2", "C_1")}


def test_ortho_retriever_tie_does_not_depend_on_child_order(tmp_path):
    a = "(((A_1:1,B_1:1):1,(A_2:1,B_2:1):1):1,C_1:1);"
    b = "(((A_2:1,B_2:1):1,(A_1:1,B_1:1):1):1,C_1:1);"
    outs = []
    for tag, nwk in (("a", a), ("b", b)):
        d, p = _ortho(tmp_path, nwk, tag, EQUAL)
        assert p.returncode == 0, p.stderr
        outs.append(open(d / "out" / "ortho_retriever_summary.txt").read())
    # b2485e6e: the first-written copy (A_1,B_1 in a, A_2,B_2 in b) went with C_1
    assert outs[0] == outs[1]
    # the input has no supports, so none is written (Duet R3-20; was "(A_1:1,B_1:1)1:2")
    assert outs[0].splitlines()[1:] == ["f1_T1_3\t((A_1:1,B_1:1):2,C_1:1);", "f1_T2_2\t(A_2:1,B_2:1);"]


def test_sister_subclade_tie_does_not_depend_on_child_order():
    picked = []
    for nwk in ("((X_1,Y_1),((A_2,A_3),(B_2,B_3)));", "((X_1,Y_1),((B_2,B_3),(A_2,A_3)));"):
        t = Tree(nwk)
        picked.append(sorted(get_preferred_sister_subclade(t.get_common_ancestor("X_1", "Y_1")).get_leaf_names()))
    # b2485e6e: the first-written clade; now the clade with the alphabetically last gene (as for single genes)
    assert picked == [["B_2", "B_3"], ["B_2", "B_3"]]
    t = Tree("((X_1,Y_1),(A_2,B_2));")
    assert get_preferred_sister_subclade(t.get_common_ancestor("X_1", "Y_1")).name == "B_2"  # unchanged rule


def test_gene_without_length_is_an_input_error(tmp_path):
    lengths = dict(EQUAL)
    del lengths["A_2"]
    d, p = _ortho(tmp_path, "(((A_1:1,B_1:1):1,(A_2:1,B_2:1):1):1,C_1:1);", "nolen", lengths)
    # b2485e6e: exit 0, A_2 counted as length 0
    assert p.returncode == 2
    assert "1 gene(s) of the gene trees" in p.stderr and "A_2" in p.stderr
    assert not os.path.exists(d / "out" / "ortho_retriever_summary.txt")


def test_example_14_lists_a_length_for_every_gene():
    folder = os.path.join(EXAMPLES, "14_Ortho_Retriever")
    lengths = {line.split("\t")[0] for line in open(os.path.join(folder, "gene2length.imap")) if line.strip()}
    missing = set()
    for line in open(os.path.join(folder, "GF_ID2path.imap")):
        if line.strip():
            path = os.path.join(folder, line.rstrip("\n").split("\t")[1])
            missing |= set(Tree(path, format=1).get_leaf_names()) - lengths
    assert not missing


# ---------------------------------------------------------------- M14: Tree_Comparator on unrooted trees

def _comparator(tmp_path, tag, *extra):
    d = tmp_path / tag
    d.mkdir()
    write(d / "u.nwk", "(A_1,B_1,(C_1,D_1));\n")   # unrooted
    write(d / "r.nwk", "((A_1,B_1),(C_1,D_1));\n")   # rooted
    write(d / "gf.txt", f"u\t{d / 'u.nwk'}\nr\t{d / 'r.nwk'}\n")
    write(d / "imap.txt", "A_1\tA\nB_1\tB\nC_1\tC\nD_1\tD\n")
    write(d / "sp.nwk", "((A,B),(C,D));\n")
    p = cli(d, "Tree_Comparator", "--mode", "2", "--input_GF_list", "gf.txt", "--input_imap", "imap.txt",
            "--input_sps_tree", "sp.nwk", "--output_dir", "out", *extra)
    assert p.returncode == 0, p.stderr
    rows = list(csv.DictReader(open(d / "out" / "tree_comparator_mode2.tsv"), delimiter="\t"))
    skipped = list(csv.DictReader(open(d / "out" / "skipped_trees.tsv"), delimiter="\t"))
    return [r["tre_id"] for r in rows], [(s["tree_id"], s["category"]) for s in skipped]


@pytest.mark.parametrize("extra", [(), ("--metric", "mulrf", "--rooted")])
def test_rooted_comparison_skips_unrooted_gene_tree(tmp_path, extra):
    ids, skipped = _comparator(tmp_path, "rooted", *extra)
    # b2485e6e: u got a row (distance 1 for this writing, 3 or 0 for others), rooted=true
    assert ids == ["r"]
    assert skipped == [("u", "unrooted_gene_tree")]


def test_unrooted_mulrf_keeps_unrooted_gene_tree(tmp_path):
    ids, skipped = _comparator(tmp_path, "mulrf", "--metric", "mulrf")
    assert sorted(ids) == ["r", "u"] and skipped == []


# ---------------------------------------------------------------- M15 / M6: gene-to-species map

def test_imap_fields_are_stripped_and_bom_removed(tmp_path):
    p = tmp_path / "imap.txt"
    p.write_bytes("﻿A_1\tA \nB_1\t B\n".encode("utf-8"))
    gene2new, _, voucher2taxa, _ = gene_id_transfer(str(p))
    assert set(gene2new) == {"A_1", "B_1"}
    assert set(voucher2taxa.values()) == {"A", "B"}


def test_imap_trailing_space_runs_like_clean_imap(tmp_path):
    d = tmp_path / "m15"
    d.mkdir()
    write(d / "t.nwk", "((A_1,B_1)90,(A_2,B_2)90);\n")
    write(d / "gf.txt", f"f1\t{d / 't.nwk'}\n")
    write(d / "imap.txt", "A_1\tA \nB_1\tB\nA_2\tA \nB_2\tB\n")
    write(d / "sp.nwk", "(A,B);\n")
    p = cli(d, "GD_Detector", "--input_GF_list", "gf.txt", "--input_imap", "imap.txt", "--input_sps_tree", "sp.nwk",
            "--output_dir", "out")
    # b2485e6e: the checks accepted "A", the command read "A " and the tree failed with "Node not found" (exit 1)
    assert p.returncode == 0, p.stderr
    assert "unexpected_error" not in p.stderr


def test_species_tree_species_without_genes_are_named_in_a_warning(tmp_path):
    d = tmp_path / "m6"
    d.mkdir()
    write(d / "t.nwk", "((A_1,B_1)90,(A_2,B_2)90);\n")
    write(d / "gf.txt", f"f1\t{d / 't.nwk'}\n")
    write(d / "imap.txt", "A_1\tA\nB_1\tB\nA_2\tA\nB_2\tB\n")
    write(d / "sp.nwk", "((A,B),X);\n")
    p = cli(d, "GD_Detector", "--input_GF_list", "gf.txt", "--input_imap", "imap.txt", "--input_sps_tree", "sp.nwk",
            "--output_dir", "out")
    assert p.returncode == 0, p.stderr
    assert "1 species of the species tree" in p.stderr and "(e.g. X)" in p.stderr
