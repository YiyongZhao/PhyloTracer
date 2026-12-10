"""Genes missing from the gene-to-species map (ruling Q3 of the 2026-12-10 review).

* Default: the run stops before any output (exit code 2). The message names the
  number of affected trees, the first trees and genes, and a file that lists
  every tree and gene.
* ``--skip_trees_with_unmapped_genes``: those trees are skipped, listed in
  ``skipped_trees.tsv``, and a warning gives their number.
* A species is never guessed from a gene name.

Every command that reads a gene-tree list and a gene-to-species map follows
this rule, ``Ortho_Retriever`` included. Hybrid_Tracer and HaploFinder need
alignments or genome annotations to run, so their skip mode is tested on the
shared pre-flight step; their default (stop) is tested on the command line.
"""

import argparse
import json
import re

import pytest

from _release_helpers import cli, no_traceback, skipped_rows, write_inputs

# D_9 is not in the map. Its name starts with a real species code (D), so a
# species guessed from the gene name would silently be D.
TREE_UNMAPPED = "(((A_1:1,B_1:1)90:1,(C_1:1,D_9:1)90:1)95:1,E_1:3);"
TREE_OK = "(((A_1:1,B_1:1)90:1,(C_1:1,D_1:1)90:1)95:1,E_1:3);"

COMMANDS = {
    "Phylo_Rooter": ("--input_imap", "imap", "--input_sps_tree", "sp.nwk", "--output_dir", "out"),
    "GD_Detector": ("--input_imap", "imap", "--input_sps_tree", "sp.nwk", "--output_dir", "out"),
    "GD_Loss_Tracker": ("--input_imap", "imap", "--input_sps_tree", "sp.nwk", "--output_dir", "out"),
    "OrthoFilter_LB": ("--input_imap", "imap", "--output_dir", "out"),
    "OrthoFilter_Mono": ("--input_taxa", "taxa", "--input_imap", "imap", "--input_sps_tree", "sp.nwk",
                         "--output_dir", "out"),
    "TreeTopology_Summarizer": ("--input_imap", "imap", "--visual_top", "1", "--output_dir", "out"),
    "Tree_Visualizer": ("--input_imap", "imap", "--output_dir", "out"),
    "SpeciesCluster_Distance": ("--mode", "1", "--input_imap", "imap", "--output", "dist.tsv"),
    "SpeciesCluster_Distance_mode2": ("--mode", "2", "--input_imap", "imap", "--input_sps_tree", "sp.nwk",
                                      "--output", "dist.tsv"),
    "MulRF_Distance": ("--mode", "1", "--input_imap", "imap", "--output", "dist.tsv"),
    "Ortho_Retriever": ("--input_imap", "imap", "--input_gene_length", "len", "--output_dir", "out"),
    "Hybrid_Tracer": ("--input_Seq_GF_list", "aln.txt", "--input_sps_tree", "sp.nwk", "--input_imap", "imap",
                      "--output_dir", "out"),
    "HaploFinder": ("--input_imap", "imap", "--input_sps_tree", "sp.nwk", "--species_a", "A", "--species_b", "B",
                    "--species_a_gff", "a.gff", "--species_b_gff", "b.gff", "--species_a_lens", "a.lens",
                    "--species_b_lens", "b.lens", "--output_dir", "out"),
}
RUN_ON_COMMAND_LINE = sorted(set(COMMANDS) - {"Hybrid_Tracer", "HaploFinder"})


def _command(name):
    return name.split("_mode")[0]


def _inputs(tmp_path, trees):
    write_inputs(tmp_path, trees)
    imap = tmp_path / "imap"
    imap.write_text("".join(line for line in imap.read_text().splitlines(True) if not line.startswith("D_9\t")))
    (tmp_path / "taxa").write_text("".join(
        f"{line.split()[0]}\t{'AB' if line[0] in 'AB' else 'CDE'}\n" for line in imap.read_text().splitlines()))
    (tmp_path / "aln.txt").write_text("".join(f"{name}\t{tmp_path / (name + '.fa')}\n" for name in trees))
    for name in trees:
        (tmp_path / f"{name}.fa").write_text(">A_1\nACGT\n")
    for name in ("a.gff", "b.gff"):
        (tmp_path / name).write_text("chr1\t.\tgene\t1\t10\t.\t+\t.\tID=A_1\n")
    for name in ("a.lens", "b.lens"):
        (tmp_path / name).write_text("chr1\t1000\n")


def _run(tmp_path, name, *extra):
    return cli(tmp_path, _command(name), "--input_GF_list", "gf.txt", *COMMANDS[name], *extra)


def _full_list(stderr):
    match = re.search(r"full list \(tree_id, tree_path, gene\): (\S+)", stderr)
    assert match, stderr[-2000:]
    return open(match.group(1)).read().splitlines()


@pytest.mark.parametrize("name", sorted(COMMANDS))
def test_default_stops_before_any_output_and_names_trees_and_genes(tmp_path, name):
    _inputs(tmp_path, {"GF1": TREE_UNMAPPED, "GF2": TREE_OK})
    p = _run(tmp_path, name)
    assert p.returncode == 2, (p.returncode, p.stderr[-2000:])
    assert no_traceback(p), p.stderr[-2000:]
    assert "Input error" in p.stderr and "--input_imap: 1 of 2 gene trees" in p.stderr
    assert "GF1 (1: D_9)" in p.stderr and "does not guess a species from a gene name" in p.stderr
    assert "--skip_trees_with_unmapped_genes" in p.stderr
    assert _full_list(p.stderr) == ["tree_id\ttree_path\tgene", f"GF1\t{tmp_path / 'GF1.nwk'}\tD_9"]
    assert not (tmp_path / "out").exists(), "nothing may be written"
    assert not list(tmp_path.glob("dist.tsv*")), "nothing may be written"


@pytest.mark.parametrize("name", RUN_ON_COMMAND_LINE)
def test_option_skips_and_records_the_trees_with_a_warning(tmp_path, name):
    _inputs(tmp_path, {"GF1": TREE_UNMAPPED, "GF2": TREE_OK})
    p = _run(tmp_path, name, "--skip_trees_with_unmapped_genes")
    assert p.returncode == 0 and no_traceback(p), (p.returncode, p.stderr[-2000:])
    side = (tmp_path / "dist.tsv.skipped_trees.tsv") if "Distance" in name else (tmp_path / "out" / "skipped_trees.tsv")
    rows = skipped_rows(side)
    assert [r["tree_id"] for r in rows] == ["GF1"]
    assert rows[0]["stage"] == "input_check"
    assert "1 of 5 genes are not in --input_imap" in rows[0]["reason"] and "D_9" in rows[0]["reason"]
    # warned at the start (pre-flight) and at the end of the run
    assert "1 of 2 gene trees contain 1 gene(s) that are not in --input_imap" in p.stderr
    assert "1 gene trees were SKIPPED because they contain 1 gene(s)" in p.stderr
    info_path = (tmp_path / "dist.tsv.run_info.json") if "Distance" in name else (tmp_path / "out" / "run_info.json")
    info = json.loads(info_path.read_text())
    assert (info["n_trees_listed"], info["n_trees_skipped"]) == (2, 1)
    if "Distance" in name:
        assert "GF1" not in (tmp_path / "dist.tsv").read_text()


@pytest.mark.parametrize("command", ["Hybrid_Tracer", "HaploFinder"])
def test_option_skips_the_trees_in_the_pre_flight_of_the_heavy_commands(tmp_path, command):
    from phylotracer import input_checks

    _inputs(tmp_path, {"GF1": TREE_UNMAPPED, "GF2": TREE_OK})
    for skip in (False, True):
        input_checks.reset_skipped_trees()
        args = argparse.Namespace(
            command=command, input_GF_list=str(tmp_path / "gf.txt"), input_imap=str(tmp_path / "imap"),
            input_sps_tree=str(tmp_path / "sp.nwk"), skip_trees_with_unmapped_genes=skip,
        )
        if not skip:
            with pytest.raises(input_checks.InputError, match="1 of 2 gene trees"):
                input_checks.preflight(args)
            continue
        report = input_checks.preflight(args)
        assert (report.n_trees_skipped, report.n_trees_unmapped, report.n_genes_unmapped) == (1, 1, 1)
        assert [row[0] for row in input_checks.skipped_trees()] == ["GF1"]
    input_checks.reset_skipped_trees()


def test_ortho_retriever_follows_the_same_rule(tmp_path):
    """Before: Ortho_Retriever warned and wrote the ortholog groups without the unmapped genes."""
    _inputs(tmp_path, {"GF1": TREE_UNMAPPED, "GF2": TREE_OK})
    assert _run(tmp_path, "Ortho_Retriever").returncode == 2
    p = _run(tmp_path, "Ortho_Retriever", "--skip_trees_with_unmapped_genes")
    assert p.returncode == 0, p.stderr[-2000:]
    assert [r["tree_id"] for r in skipped_rows(tmp_path / "out" / "skipped_trees.tsv")] == ["GF1"]
    assert "subtrees containing them are not written" not in p.stderr


def test_many_affected_trees_are_counted_and_all_listed_in_the_file(tmp_path):
    trees = {f"GF{i:02d}": TREE_UNMAPPED.replace("D_9", f"D_9{i:02d}") for i in range(12)}
    trees["OK"] = TREE_OK
    _inputs(tmp_path, trees)
    imap = tmp_path / "imap"
    imap.write_text("".join(line for line in imap.read_text().splitlines(True) if not line.startswith("D_9")))
    p = _run(tmp_path, "GD_Detector")
    assert p.returncode == 2, p.stderr[-2000:]
    assert "12 of 13 gene trees" in p.stderr and "12 gene(s)" in p.stderr
    assert "and 2 more" in p.stderr
    rows = _full_list(p.stderr)[1:]
    assert len(rows) == 12 and {row.split("\t")[2] for row in rows} == {f"D_9{i:02d}" for i in range(12)}


def test_the_distance_module_never_guesses_a_species_from_a_gene_name():
    from ete3 import Tree

    from phylotracer.SpeciesCluster_Distance import build_species_map

    tree = Tree("((A_1,B_1),(C_1,D_9));")
    full = {"A_1": "A", "B_1": "B", "C_1": "C", "D_9": "D"}
    assert build_species_map(tree, full) == full
    with pytest.raises(ValueError, match="'D_9' is not in the gene-to-species map"):
        build_species_map(tree, {k: v for k, v in full.items() if k != "D_9"})


def test_every_command_with_a_tree_list_and_a_map_has_the_option():
    from phylotracer import Phylo_Tracer

    subparsers = next(a for a in Phylo_Tracer.parser._actions if isinstance(a, argparse._SubParsersAction))
    with_both = sorted(
        name for name, sub in subparsers.choices.items()
        if {"input_GF_list", "input_imap"} <= {action.dest for action in sub._actions}
    )
    assert with_both == sorted(Phylo_Tracer.COMMANDS_WITH_TREE_LIST_AND_MAP)
    for name in with_both:
        dests = {action.dest for action in subparsers.choices[name]._actions}
        assert "skip_trees_with_unmapped_genes" in dests, name
