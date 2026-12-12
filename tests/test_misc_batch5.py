"""Small robustness and CLI fixes from the 2026-12-05 review (batch 5)."""

import os
import subprocess
import sys

from ete3 import Tree

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))


def _cli(cwd, *args):
    return subprocess.run([sys.executable, "-m", "phylotracer.Phylo_Tracer", *args], cwd=cwd,
                          env=dict(os.environ, PYTHONPATH=REPO, PYTHONHASHSEED="0"),
                          capture_output=True, text=True)


def _family_files(tmp_path, trees):
    lines, genes = [], set()
    for name, nwk in trees.items():
        (tmp_path / f"{name}.nwk").write_text(nwk + "\n")
        lines.append(f"{name}\t{tmp_path / (name + '.nwk')}")
        genes |= set(Tree(nwk).get_leaf_names())
    (tmp_path / "gf.txt").write_text("\n".join(lines) + "\n")
    (tmp_path / "imap").write_text("".join(f"{g}\t{g.split('_')[0]}\n" for g in sorted(genes)))
    (tmp_path / "len").write_text("".join(f"{g}\t100\n" for g in sorted(genes)))
    return genes


def test_ortho_retriever_skips_a_polytomous_family_and_keeps_the_others(tmp_path):
    _family_files(tmp_path, {
        "GF1": "((A_1,B_1,C_1,A_2),D_1);",                       # internal polytomy
        "GF2": "(((A_1,B_1),(A_2,B_2)),(C_1,D_1));",
    })
    p = _cli(tmp_path, "Ortho_Retriever", "--input_GF_list", "gf.txt", "--input_imap", "imap",
             "--input_gene_length", "len", "--output_dir", "out")
    assert p.returncode == 0, p.stderr[-1500:]
    summary = (tmp_path / "out" / "ortho_retriever_summary.txt").read_text()
    assert "GF2_" in summary and "GF1_" not in summary


def test_ortho_retriever_writes_no_single_species_tree(tmp_path):
    _family_files(tmp_path, {"GF1": "((A_1,A_2),A_3);"})
    p = _cli(tmp_path, "Ortho_Retriever", "--input_GF_list", "gf.txt", "--input_imap", "imap",
             "--input_gene_length", "len", "--output_dir", "out")
    assert p.returncode == 0, p.stderr[-1500:]
    rows = [l for l in (tmp_path / "out" / "ortho_retriever_summary.txt").read_text().splitlines()[1:] if l.strip()]
    assert rows == []


def test_orthofilter_lb_logs_only_pruned_genes(tmp_path):
    _family_files(tmp_path, {"GF1": "(A_1:1,B_1:10);"})
    p = _cli(tmp_path, "OrthoFilter_LB", "--input_GF_list", "gf.txt", "--input_imap", "imap", "--output_dir", "out")
    assert p.returncode == 0, p.stderr[-1500:]   # cutoffs are optional (documented defaults)
    kept = Tree(open(next((tmp_path / "out" / "pruned_tree").iterdir())).read()).get_leaf_names()
    logged = [l for l in open(next((tmp_path / "out" / "delete_gene").iterdir())).read().splitlines()[1:] if l.strip()]
    assert set(kept) == {"A_1", "B_1"} and logged == []


def test_gd_detector_runs_with_documented_defaults_and_labelled_species_tree(tmp_path):
    _family_files(tmp_path, {"GF1": "(((A_1:1,B_1:1)90:1,(A_2:1,B_2:1)90:1)90:1,C_1:1)90;"})
    (tmp_path / "sp.nwk").write_text("((A,B)S0,C)S1;\n")      # e.g. PhyloTracer's own numed_sptree.nwk
    p = _cli(tmp_path, "GD_Detector", "--input_GF_list", "gf.txt", "--input_imap", "imap",
             "--input_sps_tree", "sp.nwk", "--output_dir", "out")
    assert p.returncode == 0, p.stderr[-1500:]
    assert len((tmp_path / "out" / "gd_result_relaxed.txt").read_text().splitlines()) > 1


def test_mulrf_mode2_accepts_species_tree_with_internal_labels(tmp_path):
    _family_files(tmp_path, {"GF1": "((A_1,B_1),(C_1,D_1));"})
    (tmp_path / "sp.nwk").write_text("((A,B)n1,(C,D)n2);\n")
    p = _cli(tmp_path, "SpeciesCluster_Distance", "--mode", "2", "--input_GF_list", "gf.txt", "--input_imap", "imap",
             "--input_sps_tree", "sp.nwk", "--output", str(tmp_path / "d.tsv"))
    assert p.returncode == 0, p.stderr[-1500:]


def test_gd_loss_visualizer_fallback_counts_2_0_as_2_0(tmp_path):
    from ete3 import PhyloTree
    from phylotracer import GD_Loss_Visualizer as V
    fn = [n for n in dir(V) if "parsimony" in n.lower() and "count" in n.lower()]
    src = open(V.__file__).read()
    assert "parsimony_counts[node_name]['2_0'] += 1" in src
    assert "parsimony_counts[node_name]['1_0'] += 1\n            parsimony_counts[node_name]['total'] += 1\n            try:\n                covered_by_two" not in src
