"""Standalone module entry points go through the PhyloTracer CLI; dropped GD events are reported."""
import logging
import os
import subprocess
import sys

import pytest
from ete3 import PhyloTree

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MODULES = ["BranchLength_NumericConverter", "GD_Detector", "GD_Loss_Tracker", "GD_Loss_Visualizer", "GD_Visualizer",
           "HaploFinder", "Hybrid_Visualizer", "OrthoFilter_LB", "OrthoFilter_Mono", "Ortho_Retriever",
           "PhyloSupport_Scaler", "PhyloTree_CollapseExpand", "TreeTopology_Summarizer", "Tree_Visualizer"]


@pytest.mark.parametrize("module", MODULES)
def test_running_a_module_directly_is_the_cli_command(module):
    env = dict(os.environ, PYTHONPATH=REPO)
    p = subprocess.run([sys.executable, "-m", f"phylotracer.{module}", "--help"], capture_output=True, text=True,
                       env=env, cwd=REPO, timeout=300)
    assert p.returncode == 0, p.stderr[-500:]
    assert f"PhyloTracer {module}" in p.stdout


@pytest.mark.parametrize("args", [[], ["--help"]])
def test_top_level_usage_names_the_installed_command(args):
    """The usage line names the console script, not a PhyloTracer.py file that does not exist."""
    env = dict(os.environ, PYTHONPATH=REPO)
    p = subprocess.run([sys.executable, "-m", "phylotracer.Phylo_Tracer", *args], capture_output=True, text=True,
                       env=env, cwd=REPO, timeout=300)
    assert p.returncode == 0, p.stderr[-500:]
    assert "Usage: PhyloTracer [-h] [--version] {BranchLength_NumericConverter," in p.stdout
    assert "PhyloTracer.py" not in p.stdout


def test_gd_loss_visualizer_reports_events_at_unknown_nodes(tmp_path, caplog):
    from phylotracer.GD_Loss_Visualizer import get_fallback_parsimony_counts

    sptree = PhyloTree("((A,B)N2,C)N1;", format=1)
    f = tmp_path / "loss.tsv"
    f.write_text(
        "Tree ID\tGD ID\tGD burst node\tSpecies\tSpecies final loss type\n"
        "t1\t1\tN2\tA\t2_0\n"
        "t2\t2\tNX\tB\t2_1\n"
    )
    with caplog.at_level(logging.WARNING):
        counts = get_fallback_parsimony_counts(str(f), sptree)
    assert counts["A"]["2_0"] == 1
    assert "1 GD event(s) name a node that is not in the species tree" in caplog.text and "NX (1)" in caplog.text
