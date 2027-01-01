"""Command-line options and boundary cases."""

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
    p = _cli(tmp_path, "Tree_Comparator", "--mode", "2", "--input_GF_list", "gf.txt", "--input_imap", "imap",
             "--input_sps_tree", "sp.nwk", "--output_dir", str(tmp_path / "d"))
    assert p.returncode == 0, p.stderr[-1500:]


def test_gd_loss_visualizer_fallback_counts_2_0_as_2_0(tmp_path):
    from phylotracer import GD_Loss_Visualizer as V

    sptree = Tree("((A,B)S1,(C,D)S2)S0;", format=1)

    # 1. Species-loss fallback: 2_0 -> 2_0, 2_1 -> 2_1, legacy 1_0 ignored and never fabricated as 2_2.
    fallback_csv = tmp_path / "gd_loss_fallback.csv"
    fallback_csv.write_text(
        "Tree ID,GD ID,GD burst node,Species,Species final loss type\n"
        "T1,GD1,S0,A,2_0\n"
        "T1,GD1,S0,B,2_0\n"
        "T1,GD1,S0,C,2_1\n"
        "T1,GD1,S0,D,1_0\n",
        encoding="utf-8",
    )
    fallback_counts = V.get_fallback_parsimony_counts(str(fallback_csv), sptree)
    assert set(fallback_counts) == {"S1", "C"}
    assert fallback_counts["S1"] == {"2_2": 0, "2_1": 0, "2_0": 1, "total": 1, "state_total": 1}
    assert fallback_counts["C"] == {"2_2": 0, "2_1": 1, "2_0": 0, "total": 1, "state_total": 1}
    assert "D" not in fallback_counts
    assert all("1_0" not in slot and slot["2_2"] == 0 for slot in fallback_counts.values())

    # 2. Node-event fallback: deduplicates per (Tree ID, GD ID, node, type) and ignores legacy 1_0.
    events_csv = tmp_path / "gd_loss_events.csv"
    events_csv.write_text(
        "Tree ID,GD ID,Node loss events\n"
        "T1,GD1,S1:2_0;C:2_1;D:1_0\n"
        "T1,GD1,S1:2_0;C:2_1;D:1_0\n",
        encoding="utf-8",
    )
    event_counts, used = V.get_node_event_counts(str(events_csv), "parsimony")
    assert used is True
    assert set(event_counts) == {"S1", "C"}
    assert event_counts["S1"] == {"2_2": 0, "2_1": 0, "2_0": 1, "total": 1, "state_total": 1}
    assert event_counts["C"] == {"2_2": 0, "2_1": 1, "2_0": 0, "total": 1, "state_total": 1}
    assert "D" not in event_counts
    assert all("1_0" not in slot and slot["2_2"] == 0 for slot in event_counts.values())

    # 3. Path-level fallback: counts 2->0 as 2_0 and 2->1 as 2_1; ignores 1->0 without fabricating 2_2.
    paths_csv = tmp_path / "gd_loss_paths.csv"
    paths_csv.write_text(
        "Tree ID,GD ID,GD loss path\n"
        "T1,GD1,S0(2)->S1(0)\n"
        "T1,GD1,S0(2)->S2(1)->D(0)\n",
        encoding="utf-8",
    )
    path_counts = V.get_cumulative_counts_from_paths(str(paths_csv))
    assert set(path_counts) == {"S1", "S2"}
    assert path_counts["S1"] == {"2_2": 0, "2_1": 0, "2_0": 1, "total": 1, "state_total": 1}
    assert path_counts["S2"] == {"2_2": 0, "2_1": 1, "2_0": 0, "total": 1, "state_total": 1}
    assert "D" not in path_counts
    assert all("1_0" not in slot and slot["2_2"] == 0 for slot in path_counts.values())
