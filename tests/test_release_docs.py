"""Check the published instructions against the command-line interface."""

import os
import re

from ete3 import PhyloTree, Tree

from _release_helpers import REPO, cli, write_inputs
from phylotracer import annotate_gene_tree, find_dup_node, num_sptree


def _text(*parts):
    with open(os.path.join(REPO, *parts), encoding="utf-8") as handle:
        return handle.read()


DOCUMENTS = [("README.md",), ("docs", "analyze.rst"), ("docs", "run_behaviour.rst"), ("example_data", "README.md")]


# ----------------------------------------------------------------------
# plain errors
# ----------------------------------------------------------------------

def test_documents_name_the_dotplot_files_that_haplofinder_writes():
    source = _text("phylotracer", "HaploFinder.py")
    # The HaploFinder CLI sets the prefix.
    assert "'haplofinder_pairs'" in _text("phylotracer", "Phylo_Tracer.py") and 'out_prefix + "_dotplot"' in source
    for parts in DOCUMENTS:
        text = _text(*parts)
        assert "gd_pairs_dotplot" not in text, parts
    assert "haplofinder_pairs_dotplot.png" in _text("README.md")
    assert "haplofinder_pairs_dotplot.svg" in _text("README.md")
    assert "haplofinder_pairs_dotplot.png" in _text("docs", "analyze.rst")
    assert "haplofinder_pairs_dotplot.svg" in _text("docs", "analyze.rst")


def test_docs_requirements_are_the_declared_dependencies():
    declared = re.search(r"^dependencies = \[(.*?)^\]", _text("pyproject.toml"), re.S | re.M).group(1)
    declared = set(re.findall(r'"([^"]+)"', declared))
    listed = {line.strip() for line in _text("docs", "requirements.txt").splitlines()
              if line.strip() and not line.startswith("#")}
    assert listed == declared | {"sphinx", "sphinx_rtd_theme", "pyqt5>=5.15,!=5.15.12,<6"}
    for stale in ("time", "pypdf4", "HyDe"):
        assert stale not in listed


def test_deepvar_is_not_described_as_a_variance():
    for parts in [("README.md",), ("docs", "analyze.rst"), ("phylotracer", "Phylo_Tracer.py")]:
        text = _text(*parts).lower()
        assert "depth-variance" not in text and "variance of depth" not in text, parts


def test_new_behaviour_is_documented(tmp_path):
    readme = _text("README.md")
    for word in ("skipped_trees.tsv", "run_info.json", "--version", "--threads", "Exit codes",
                 "Tree_Comparator", "single_copy_lineage", "Complementary loss"):
        assert word in readme, word
    assert "run_behaviour.rst" in _text("docs", "index.rst")
    for command in ("Phylo_Rooter", "GD_Detector"):
        assert "--threads" in cli(tmp_path, command, "--help").stdout


# ----------------------------------------------------------------------
# the documented blind spots are what the code does
# ----------------------------------------------------------------------

SPECIES_TREE = "((((A,B),C),D),E);"


def _dup_nodes(gene_newick, **options):
    species_tree = PhyloTree(SPECIES_TREE)
    num_sptree(species_tree)
    gene_tree = PhyloTree(gene_newick)
    gene_tree.set_species_naming_function(lambda name: name.split("_")[0])
    annotate_gene_tree(gene_tree, species_tree)
    return find_dup_node(gene_tree, species_tree, **options)


def test_duplication_with_two_shared_species_is_found():
    assert len(_dup_nodes("(((A_1,B_1),C_1),((A_2,B_2),C_2));")) == 1


def test_complementary_loss_is_never_detected():
    # duplication at the root of (A,B,C,D); A and B kept copy 1, C and D kept copy 2
    assert _dup_nodes("((A_1,B_1),(C_2,D_2));", dup_species_num=1, max_topology_distance=99) == []


def test_one_shared_species_is_not_reported_with_the_default_threshold():
    newick = "(((A_1,B_1),C_1),(A_2,D_2));"
    assert _dup_nodes(newick) == []
    assert len(_dup_nodes(newick, dup_species_num=1, max_topology_distance=99)) == 1


def test_ladder_like_loss_is_dropped_by_the_default_deepvar():
    # the clade maps to the root of ((((A,B),C),D),E); both copies survive only in A and B (two levels deeper)
    newick = "((((A_1,B_1),C_1),D_1),((A_2,B_2),E_2));"
    assert _dup_nodes(newick, max_topology_distance=1) == []
    assert len(_dup_nodes(newick, max_topology_distance=3)) == 1


# ----------------------------------------------------------------------
# AXBB / AABX follow the writing order of the species tree; single_copy_lineage does not
# ----------------------------------------------------------------------

def _gd_rows(tmp_path, name, species_newick):
    work = tmp_path / name
    work.mkdir()
    write_inputs(work, {"OG1": "((((A_1,B_1)90,(C_1,D_1)90)90,(A_2,B_2)90)90,O_1);"}, species_tree=species_newick)
    result = cli(work, "GD_Detector", "--input_GF_list", "gf.txt", "--input_imap", "imap",
                 "--input_sps_tree", "sp.nwk", "--output_dir", "out")
    assert result.returncode == 0, result.stderr
    with open(work / "out" / "gd_result_relaxed.txt", encoding="utf-8") as handle:
        header, *rows = [line.rstrip("\n").split("\t") for line in handle]
    assert rows, "no GD reported"
    numbered = Tree(str(work / "out" / "numed_sptree.nwk"), format=1)
    return header, rows, numbered


def test_axbb_and_aabx_swap_with_the_species_tree_order_but_the_single_copy_lineage_is_the_same(tmp_path):
    header, first, tree_first = _gd_rows(tmp_path, "ab_first", "(((A,B),(C,D)),O);")
    _, second, tree_second = _gd_rows(tmp_path, "cd_first", "(((C,D),(A,B)),O);")
    type_column = next(i for i, name in enumerate(header) if name.lower().replace(" ", "_") in ("gd_type", "type"))
    lineage_column = header.index("single_copy_lineage")
    # one GD, several rows (one per gene pair): each run uses one type and one lineage label
    types_first = {row[type_column] for row in first}
    types_second = {row[type_column] for row in second}
    labels_first = {row[lineage_column] for row in first}
    labels_second = {row[lineage_column] for row in second}
    assert len(types_first) == len(types_second) == len(labels_first) == len(labels_second) == 1
    # the two types swap with the writing order ...
    assert types_first | types_second == {"AXBB", "AABX"}
    # ... the S<number> label of the lineage changes with it ...
    assert labels_first != labels_second
    # ... but it is the same lineage: C and D kept one copy
    species_first = set((tree_first & labels_first.pop()).get_leaf_names())
    species_second = set((tree_second & labels_second.pop()).get_leaf_names())
    assert species_first == species_second == {"C", "D"}


def test_hybrid_tracer_documents_the_simulation_result(tmp_path):
    """Keep benchmark counts and their interpretation with the replicate data."""
    help_text = " ".join(cli(tmp_path, "Hybrid_Tracer", "--help").stdout.split())
    assert 'see the README, section "Hybrid_Tracer"' in help_text
    assert "/50" not in help_text
    benchmark = " ".join(_text("benchmarks", "accuracy", "README.md").split())
    for text in (help_text, _text("README.md"), _text("docs", "analyze.rst"), benchmark):
        assert "not evidence of hybrid origin on its own" in " ".join(text.split())
    assert "pre-registered" in benchmark
    assert "1,000 families, base condition" in benchmark
    assert "22/50 = 0.44 (95 % interval 0.300-0.587)" in benchmark
    assert "17/20 = 0.85 (0.621-0.968)" in benchmark
    assert "17/50" in benchmark
    assert "performance of the default five event batches" in benchmark
    for text in (_text("README.md"), _text("docs", "analyze.rst")):
        for result in ("22/50", "17/20", "68/120", "70/120"):
            assert result in benchmark and result not in text
        assert "--hyde" in text and "--split_groups" in text
