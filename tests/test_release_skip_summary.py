"""Skipped trees are visible (risk 4.3.1 of the 2026-12-10 progress review).

* ``skipped_trees.tsv`` has a ``category`` column. Every category except
  ``unexpected_error`` is an expected input problem.
* Every run with a gene-tree list ends with one summary line: the number of
  skipped trees per category (also when nothing was skipped), and
  ``run_info.json`` holds the same counts.
* A tree that fails with an unexpected error (an exception, most likely a bug)
  is still skipped and the other trees are still written, but the exit code is
  1, unless ``--skip_trees_with_errors`` is given.

Phylo_Rooter, GD_Detector and GD_Loss_Tracker are covered by
``test_release_input_validation.py``; the other commands that isolate the work
of each tree are covered here.
"""

import importlib
import json

import pytest

from _release_helpers import (
    TREE_GD,
    TREE_NO_GD,
    TREE_UNROOTED,
    cli,
    no_traceback,
    run_main,
    skipped_rows,
    write_inputs,
)

TREE_GD_2 = TREE_GD.replace("_1", "_3").replace("_2", "_4")
THREE_FAMILIES = {"GF1": TREE_GD, "GF2": TREE_NO_GD.replace("_1", "_5"), "GF3": TREE_GD_2}  # GF2: 5 leaves


def _gd_detector(tmp_path, *extra):
    return cli(tmp_path, "GD_Detector", "--input_GF_list", "gf.txt", "--input_imap", "imap",
               "--input_sps_tree", "sp.nwk", "--output_dir", "out", *extra)


def test_summary_line_and_run_info_count_skipped_trees_per_category(tmp_path):
    write_inputs(tmp_path, {"GF1": TREE_GD, "GF2": TREE_UNROOTED, "GF3": TREE_GD_2, "GF4": TREE_GD})
    (tmp_path / "GF4.nwk").unlink()
    p = _gd_detector(tmp_path)
    assert p.returncode == 0 and no_traceback(p), p.stderr[-2000:]  # expected problems only
    rows = skipped_rows(tmp_path / "out" / "skipped_trees.tsv")
    assert [(r["tree_id"], r["stage"], r["category"]) for r in rows] == [
        ("GF4", "input_check", "tree_file_missing"), ("GF2", "GD_Detector", "unrooted_gene_tree")]
    assert ("Skipped trees: 2 of 4 listed gene trees were skipped "
            "(tree_file_missing: 1, unrooted_gene_tree: 1); reasons are in") in p.stderr
    info = json.loads((tmp_path / "out" / "run_info.json").read_text())
    assert info["n_trees_skipped_by_category"] == {"tree_file_missing": 1, "unrooted_gene_tree": 1}
    assert info["status"] == "finished" and info["exit_code"] == 0


def test_a_clean_run_prints_a_summary_line_too(tmp_path):
    write_inputs(tmp_path, {"GF1": TREE_GD, "GF3": TREE_GD_2})
    p = _gd_detector(tmp_path)
    assert p.returncode == 0, p.stderr[-2000:]
    assert "Skipped trees: 0 of 2 listed gene trees." in p.stderr
    info = json.loads((tmp_path / "out" / "run_info.json").read_text())
    assert info["n_trees_skipped_by_category"] == {}


def _failing(original):
    """Wrap a per-tree function so that it raises for the five-leaf tree (GF2)."""
    def patched(*args, **kwargs):
        tree = args[0] if args else next(iter(kwargs.values()))
        if len(tree) == 5:
            raise RuntimeError("planted failure")
        return original(*args, **kwargs)
    return patched


# command, extra options, module, per-tree function to break, stage name, output that must exist for GF1
CASES = {
    "PhyloTree_CollapseExpand": (("--support_value", "50", "--output_dir", "out"),
                                 "PhyloTree_CollapseExpand", "collapse_nodes", "out/GF1.nwk"),
    "PhyloSupport_Scaler": (("--scale_to", "100", "--output_dir", "out"),
                            "PhyloSupport_Scaler", "scale_support", "out/GF1.nwk"),
    "BranchLength_NumericConverter": (("--output_dir", "out"),
                                      "BranchLength_NumericConverter", "trans_branch_length", "out/GF1.nwk"),
    "OrthoFilter_LB": (("--input_imap", "imap", "--output_dir", "out"),
                       "OrthoFilter_LB", "num_tre_node", "out/pruned_tree/GF1.nwk"),
    "OrthoFilter_Mono": (("--input_taxa", "taxa", "--input_imap", "imap", "--input_sps_tree", "sp.nwk",
                          "--output_dir", "out"),
                         "OrthoFilter_Mono", "num_tre_node", "out/pruned_tree/GF1.nwk"),
    "SpeciesCluster_Distance": (("--mode", "1", "--input_imap", "imap", "--output", "dist.tsv"),
                                "SpeciesCluster_Distance", "_precompute_gene_tree_features", "dist.tsv"),
    "SpeciesCluster_Distance_mode2": (("--mode", "2", "--input_imap", "imap", "--input_sps_tree", "sp.nwk",
                                       "--output", "dist.tsv"),
                                      "SpeciesCluster_Distance", "compute_species_cluster_distance", "dist.tsv"),
}


@pytest.mark.parametrize("accept", [False, True], ids=["default", "skip_trees_with_errors"])
@pytest.mark.parametrize("name", sorted(CASES))
def test_unexpected_error_in_one_tree_gives_exit_code_1_unless_accepted(tmp_path, monkeypatch, name, accept):
    options, module_name, function_name, output = CASES[name]
    command = name.split("_mode")[0]
    write_inputs(tmp_path, THREE_FAMILIES)
    (tmp_path / "taxa").write_text("".join(
        f"{line.split()[0]}\t{'AB' if line[0] in 'AB' else 'CDE'}\n" for line in (tmp_path / "imap").read_text().splitlines()))
    module = importlib.import_module(f"phylotracer.{module_name}")
    monkeypatch.setattr(module, function_name, _failing(getattr(module, function_name)))
    extra = ["--skip_trees_with_errors"] if accept else []
    code = run_main(monkeypatch, tmp_path, command, "--input_GF_list", "gf.txt", *options, *extra)
    assert code == (0 if accept else 1)
    side = tmp_path / ("dist.tsv.skipped_trees.tsv" if "Distance" in name else "out/skipped_trees.tsv")
    rows = skipped_rows(side)
    assert [(r["tree_id"], r["stage"], r["category"], r["reason"]) for r in rows] == [
        ("GF2", command, "unexpected_error", "RuntimeError: planted failure")]
    assert (tmp_path / output).exists(), "the other trees are still processed and written"
    info = json.loads((tmp_path / ("dist.tsv.run_info.json" if "Distance" in name else "out/run_info.json")).read_text())
    assert info["n_trees_skipped_by_category"] == {"unexpected_error": 1}
    assert info["status"] == ("finished" if accept else "failed")
    if not accept:
        assert info["error"] == "1 gene tree(s) failed with an unexpected error"


def test_the_error_message_names_the_tree_and_the_option(tmp_path, monkeypatch, caplog):
    write_inputs(tmp_path, THREE_FAMILIES)
    module = importlib.import_module("phylotracer.PhyloSupport_Scaler")
    monkeypatch.setattr(module, "scale_support", _failing(module.scale_support))
    with caplog.at_level("INFO"):
        code = run_main(monkeypatch, tmp_path, "PhyloSupport_Scaler", "--input_GF_list", "gf.txt",
                        "--scale_to", "100", "--output_dir", "out")
    assert code == 1
    assert "1 gene tree(s) failed with an unexpected error" in caplog.text
    assert "GF2 (PhyloSupport_Scaler): RuntimeError: planted failure" in caplog.text
    assert "--skip_trees_with_errors" in caplog.text
    assert "Skipped trees: 1 of 3 listed gene trees were skipped (unexpected_error: 1)" in caplog.text


def test_every_command_that_isolates_tree_errors_has_the_option():
    import argparse

    from phylotracer import Phylo_Tracer

    subparsers = next(a for a in Phylo_Tracer.parser._actions if isinstance(a, argparse._SubParsersAction))
    for name in Phylo_Tracer.COMMANDS_ISOLATING_TREE_ERRORS:
        assert "skip_trees_with_errors" in {a.dest for a in subparsers.choices[name]._actions}, name
    for name in set(CASES) | {"Phylo_Rooter", "GD_Detector", "GD_Loss_Tracker"}:
        assert name.split("_mode")[0] in Phylo_Tracer.COMMANDS_ISOLATING_TREE_ERRORS


def test_the_documentation_names_every_category_and_the_option():
    import os

    from phylotracer.input_checks import EXPECTED_SKIP_CATEGORIES, UNEXPECTED_ERROR

    repo = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    for name in ("README.md", os.path.join("docs", "run_behaviour.rst")):
        text = " ".join(open(os.path.join(repo, name)).read().split())
        for category in (*EXPECTED_SKIP_CATEGORIES, UNEXPECTED_ERROR):
            assert category in text, (name, category)
        assert "--skip_trees_with_errors" in text, name
