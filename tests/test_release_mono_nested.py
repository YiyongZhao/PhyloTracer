"""OrthoFilter_Mono default rule (--method nested), 2026-12-11.

Background: the legacy purity rule examines a lineage only at purity >= 0.9 and stops at --purity_cutoff 0.95,
so one misplaced gene was removed only when its host lineage had 9-18 genes (injection test,
5_revision/07_filter_injection_test). The nested rule decides per gene: a gene whose sister subtree and aunt
subtree both belong to one other lineage sits inside it and is removed if the nesting split is supported.
"""
import csv
import glob
import os
import subprocess
import sys

import pytest
from ete3 import Tree

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))


def caterpillar(names):
    nwk = names[0]
    for n in names[1:]:
        nwk = f"({nwk},{n})"
    return nwk


def run(tmp_path, tag, gene_nwk, sptree, *extra, fill_support=True):
    """Gene names are <species>_g; species T*, B*, C*, O; lineage = first letter."""
    d = tmp_path / tag
    d.mkdir()
    t = Tree(gene_nwk, format=0)
    for n in t.traverse():
        if fill_support and not n.is_leaf():
            n.support = 100
        n.dist = 0.1
    genes = t.get_leaf_names()
    (d / "GF1.nwk").write_text(t.write(format=0) + "\n")
    (d / "gf.list").write_text(f"GF1\t{d / 'GF1.nwk'}\n")
    (d / "imap").write_text("".join(f"{g}\t{g.split('_')[0]}\n" for g in genes))
    (d / "taxa").write_text("".join(f"{g}\t{g[0]}\n" for g in genes))
    (d / "sptree.nwk").write_text(sptree + "\n")
    p = subprocess.run(
        [sys.executable, "-m", "phylotracer.Phylo_Tracer", "OrthoFilter_Mono", "--input_GF_list", "gf.list",
         "--input_imap", "imap", "--input_taxa", "taxa", "--input_sps_tree", "sptree.nwk", "--output_dir", "out", *extra],
        cwd=d, env=dict(os.environ, PYTHONPATH=REPO, PYTHONHASHSEED="0"), capture_output=True, text=True)
    if p.returncode != 0:
        return p
    kept = set(Tree(open(glob.glob(str(d / "out" / "pruned_tree" / "GF1*"))[0]).read().strip()).get_leaf_names())
    rows = list(csv.DictReader(open(d / "out" / "delete_gene" / "GF1.delete_gene.tsv"), delimiter="\t"))
    return set(genes) - kept, rows


def lineage_tree(k, alien="B9_g", nested=True):
    """T lineage of k genes with one B gene inside it (next to T1), B lineage of 9 more genes, outgroup O."""
    T = [f"T{i}_g" for i in range(k)]
    if nested:
        T[1] = f"({T[1]},{alien})"
    t_clade = caterpillar(T)
    if not nested:
        t_clade = f"({t_clade},{alien})"
    return f"(({t_clade},{caterpillar([f'B{i}_g' for i in range(9)])}),O_g);"


def sptree(k_max=30, inner=None):
    B = caterpillar([f"B{i}" for i in range(10)])
    C = caterpillar([f"C{i}" for i in range(3)])
    if inner == "C_in_T":   # T is paraphyletic: C sits inside it, next to T1
        T = caterpillar(["T0", f"(T1,{C})"] + [f"T{i}" for i in range(2, k_max)])
        return f"(({T},{B}),O);"
    T = caterpillar([f"T{i}" for i in range(k_max)])
    return f"((({T},{B}),{C}),O);"


@pytest.mark.parametrize("k", [2, 5, 12, 25])
def test_one_nested_gene_is_removed_whatever_the_host_lineage_size(tmp_path, k):
    removed, rows = run(tmp_path, f"k{k}", lineage_tree(k), sptree())
    assert removed == {"B9_g"}
    assert [(r["host_clade"], r["candidate_type"], r["removed_flag"]) for r in rows] == [("T", "tip", "1")]


@pytest.mark.parametrize("k,expected", [(5, set()), (12, {"B9_g"}), (25, set())])
def test_legacy_purity_rule_is_kept_behind_the_option(tmp_path, k, expected):
    removed, _ = run(tmp_path, f"p{k}", lineage_tree(k), sptree(), "--method", "purity")
    assert removed == expected


def test_a_gene_next_to_a_lineage_is_not_inside_it(tmp_path):
    removed, rows = run(tmp_path, "sister", lineage_tree(6, nested=False), sptree())
    assert removed == set() and rows == []


@pytest.mark.parametrize("support,cutoff,expected", [(30, "70", set()), (95, "70", {"B9_g"}), (0.3, "70", set()),
                                                     (0.95, "70", {"B9_g"}), (30, "0", {"B9_g"})])
def test_the_nesting_split_must_be_supported(tmp_path, support, cutoff, expected):
    t = Tree(lineage_tree(6), format=0)
    for n in t.traverse():
        if not n.is_leaf():
            n.support = 100 if support > 1 else 1.0
    (t & "B9_g").up.support = support
    removed, _ = run(tmp_path, f"s{support}_{cutoff}", t.write(format=0), sptree(), "--support_cutoff", cutoff,
                     fill_support=False)
    assert removed == expected


def test_nested_clusters_are_reported_by_default_and_removed_on_request(tmp_path):
    T = [f"T{i}_g" for i in range(8)]
    T[1] = f"({T[1]},(B7_g,(B8_g,B9_g)))"
    nwk = f"(({caterpillar(T)},{caterpillar([f'B{i}_g' for i in range(7)])}),O_g);"
    removed, rows = run(tmp_path, "c_default", nwk, sptree())
    assert removed == set()
    assert [(r["candidate_type"], r["candidate_leaf_count"], r["removed_flag"]) for r in rows] == [("cluster", "3", "0")]
    removed, rows = run(tmp_path, "c_remove", nwk, sptree(), "--remove_clusters")
    assert removed == {"B7_g", "B8_g", "B9_g"}


def test_a_cluster_not_smaller_than_its_host_is_kept(tmp_path):
    nwk = f"(((T0_g,(T1_g,(B7_g,(B8_g,B9_g)))),{caterpillar([f'B{i}_g' for i in range(7)])}),O_g);"
    removed, rows = run(tmp_path, "big", nwk, sptree(), "--remove_clusters")
    assert removed == set() and rows == []


def test_a_whole_lineage_beside_one_misplaced_host_gene_is_not_a_cluster(tmp_path):
    # ((T lineage, B9), other B): B9 is the odd gene; the T lineage must not be reported as nested in B
    removed, rows = run(tmp_path, "whole", lineage_tree(6, nested=False), sptree(), "--remove_clusters")
    assert removed == set() and rows == []


def test_a_lineage_the_species_tree_places_inside_the_host_is_expected_there(tmp_path):
    nwk = f"((({caterpillar(['T0_g', '(T1_g,C0_g)', 'T2_g', 'T3_g'])},(C1_g,C2_g)),{caterpillar([f'B{i}_g' for i in range(4)])}),O_g);"
    removed, _ = run(tmp_path, "flat", nwk, sptree())
    assert removed == {"C0_g"}
    removed, _ = run(tmp_path, "para", nwk, sptree(inner="C_in_T"))
    assert removed == set()


def test_remove_clusters_needs_the_nested_method(tmp_path):
    p = run(tmp_path, "bad", lineage_tree(6), sptree(), "--method", "purity", "--remove_clusters")
    assert p.returncode != 0 and "--remove_clusters applies only to --method nested" in (p.stderr + p.stdout)


def test_empty_lineage_label_is_refused(tmp_path):
    """82 OneKP species without an order label became one pseudo-lineage "nan" (manuscript recompute, 12-12)."""
    d = tmp_path / "e"
    d.mkdir()
    genes = ["T0_g", "T1_g", "B0_g", "B1_g", "O_g"]
    (d / "GF1.nwk").write_text("((((T0_g,T1_g)100,(B0_g,B1_g)100)100),O_g);\n")
    (d / "gf.list").write_text(f"GF1\t{d / 'GF1.nwk'}\n")
    (d / "imap").write_text("".join(f"{g}\t{g.split('_')[0]}\n" for g in genes))
    (d / "taxa").write_text("T0_g\tT\nT1_g\tT\nB0_g\t\nB1_g\t\nO_g\tO\n")
    (d / "sptree.nwk").write_text("(((T0,T1),(B0,B1)),O);\n")
    p = subprocess.run(
        [sys.executable, "-m", "phylotracer.Phylo_Tracer", "OrthoFilter_Mono", "--input_GF_list", "gf.list",
         "--input_imap", "imap", "--input_taxa", "taxa", "--input_sps_tree", "sptree.nwk", "--output_dir", "out"],
        cwd=d, env=dict(os.environ, PYTHONPATH=REPO, PYTHONHASHSEED="0"), capture_output=True, text=True)
    assert p.returncode != 0
    assert "2 gene(s) have an empty lineage label" in p.stderr and "line 3 (B0_g)" in p.stderr
    assert "Traceback" not in p.stderr
    assert not (d / "out" / "pruned_tree").exists() or not os.listdir(d / "out" / "pruned_tree")


def test_unlisted_genes_stay_unlabeled(tmp_path):
    from phylotracer.input_checks import read_gene_to_lineage

    f = tmp_path / "taxa"
    f.write_text("a\tX\n\nb\tY\n")
    assert read_gene_to_lineage(str(f)) == {"a": "X", "b": "Y"}


def test_purity_method_warns_that_it_is_the_earlier_rule(tmp_path):
    from phylotracer import Phylo_Tracer as cli_module
    from types import SimpleNamespace
    from unittest import mock
    args = SimpleNamespace(input_GF_list="gf", input_imap="imap", input_taxa="taxa", input_sps_tree="sp",
                           purity_cutoff=0.95, max_remove_fraction=0.5, remove_clusters=False, method="purity",
                           visual=False, support_cutoff=70)
    with mock.patch.multiple(cli_module, gene_id_transfer=mock.Mock(return_value=({}, {}, {}, {})),
                             read_and_return_dict=mock.Mock(return_value={}), read_gene_to_lineage=mock.Mock(return_value={}),
                             read_phylo_tree=mock.Mock(), rename_input_tre=mock.Mock(), prune_main_Mono=mock.Mock(),
                             report_execution_time=mock.Mock()):
        with mock.patch.object(cli_module.logger, "warning") as warn:
            cli_module.handle_ortho_filter_mono(args)
            assert any("--method purity is the earlier rule" in str(c.args[0]) for c in warn.call_args_list)
            warn.reset_mock()
            args.method = "nested"
            cli_module.handle_ortho_filter_mono(args)
            assert not any("purity" in str(c.args[0]) for c in warn.call_args_list)
