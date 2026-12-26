"""Automated tests for PhyloTracer v1.1.2 target-first Hybrid_Tracer (T1-T6 + HyDe gate)."""
from __future__ import annotations

import csv
import re
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from phylotracer import hybrid_prescreen as hp

REPO = Path(__file__).resolve().parent.parent


def _run_cli(cwd: Path, *args: str) -> subprocess.CompletedProcess:
    env = os.environ.copy()
    env["PYTHONPATH"] = str(REPO) + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    env.setdefault("QT_QPA_PLATFORM", "offscreen")
    env.setdefault("MPLBACKEND", "Agg")
    return subprocess.run(
        [sys.executable, "-B", "-m", "phylotracer.Phylo_Tracer", *args],
        cwd=str(cwd),
        env=env,
        capture_output=True,
        text=True,
    )


def _write_dataset(base: Path, trees: dict[str, str], seqs_by_og: dict[str, dict[str, str]] | None = None,
                   sptree: str = "((((P1,H),P2),O),ROOT);\n",
                   imap: dict[str, str] | None = None):
    base.mkdir(parents=True, exist_ok=True)
    (base / "sptree.nwk").write_text(sptree, encoding="utf-8")
    if imap is None:
        imap = {
            "H_1": "H", "H_2": "H", "H_3": "H",
            "P1_1": "P1", "P1_2": "P1",
            "P2_1": "P2", "P2_2": "P2",
            "O_1": "O", "ROOT_1": "ROOT",
        }
    (base / "imap.txt").write_text("\n".join(f"{g}\t{s}" for g, s in imap.items()) + "\n", encoding="utf-8")
    mapping=[]
    gf_lines = []
    aln_lines = []
    default_seq = "ACGT" * 50
    for og, nwk in trees.items():
        tp = base / f"{og}.nwk"
        # Gene IDs are unique across families, including the FASTA and the map.
        mapping.extend(f"{g}.{og}\t{sp}\n" for g,sp in imap.items())
        nwk=re.sub(r"[A-Za-z0-9_]+(?=:)",lambda m,og=og: m[0]+'.'+og if m[0] in imap else m[0],nwk)
        tp.write_text(nwk, encoding="utf-8")
        gf_lines.append(f"{og}\t{tp}")
        ap = base / f"{og}.fas"
        seq_map = (seqs_by_og or {}).get(og)
        if seq_map is None:
            seq_map = {g: default_seq for g in imap}
        ap.write_text("".join(f">{g}.{og}\n{s}\n" for g, s in seq_map.items()), encoding="utf-8")
        aln_lines.append(f"{og}\t{ap}")
    (base / "imap.txt").write_text("".join(mapping))
    (base / "gf.txt").write_text("\n".join(gf_lines) + "\n", encoding="utf-8")
    (base / "aln.txt").write_text("\n".join(aln_lines) + "\n", encoding="utf-8")


def test_prescreen_all_topologies_and_filters(tmp_path: Path):
    trees = {
        "t1": "((((P1_1:0.1,H_1:0.1)90:0.1,(P2_1:0.1,H_2:0.1)85:0.1)95:0.1,O_1:0.2)100:0.1,ROOT_1:0.3);\n",
        "t2": "((((P1_1:0.1,H_1:0.1)80:0.1,H_2:0.1)90:0.1,O_1:0.2)100:0.1,ROOT_1:0.3);\n",
        "t3": "((((P2_1:0.1,H_1:0.1)80:0.1,H_2:0.1)90:0.1,O_1:0.2)100:0.1,ROOT_1:0.3);\n",
        "t4": "(((H_1:0.1,H_2:0.1)95:0.1,O_1:0.2)100:0.1,ROOT_1:0.3);\n",
        "t5a": "(((((P1_1:0.1,H_1:0.1)80:0.1,P2_1:0.1)75:0.1,H_2:0.1)90:0.1,O_1:0.2)100:0.1,ROOT_1:0.3);\n",
        "t5b": "(((((P2_1:0.1,H_1:0.1)80:0.1,P1_1:0.1)75:0.1,H_2:0.1)90:0.1,O_1:0.2)100:0.1,ROOT_1:0.3);\n",
        "t6": "(((((P1_1:0.1,P2_1:0.1)80:0.1,H_1:0.1)75:0.1,H_2:0.1)90:0.1,O_1:0.2)100:0.1,ROOT_1:0.3);\n",
        "both_p1": "((((P1_1:0.1,H_1:0.1)90:0.1,(P1_2:0.1,H_2:0.1)90:0.1)95:0.1,O_1:0.2)100:0.1,ROOT_1:0.3);\n",
        "low_lca": "((((P1_1:0.1,H_1:0.1)90:0.1,H_2:0.1)30:0.1,O_1:0.2)100:0.1,ROOT_1:0.3);\n",
        "missing_sister_sup": "((((P1_1:0.1,H_1:0.1):0.1,H_2:0.1)90:0.1,O_1:0.2)100:0.1,ROOT_1:0.3);\n",
        "unrooted": "((P1_1:0.1,H_1:0.1)90:0.1,(P2_1:0.1,H_2:0.1)85:0.1,O_1:0.2);\n",
        "no_outgroup": "(((P1_1:0.1,H_1:0.1)90:0.1,(P2_1:0.1,H_2:0.1)85:0.1)95:0.1,ROOT_1:0.3);\n",
    }
    _write_dataset(tmp_path / "in", trees)
    p = _run_cli(
        tmp_path,
        "Hybrid_Tracer", "--min_pair", "1", "--min_classified", "1",
        "--input_GF_list", "in/gf.txt",
        "--input_Seq_GF_list", "in/aln.txt",
        "--input_sps_tree", "in/sptree.nwk",
        "--input_imap", "in/imap.txt",
        "--mrca_node", "H,P2",
        "--target_species", "H",
        "--outgroup_species", "O",
        "--sister_support", "50",
        "--output_dir", "out1",
    )
    assert p.returncode == 0, p.stderr
    info = json.loads((tmp_path / "out1/hybrid_decision.json").read_text())
    c = info["topology_counts"]
    assert c["T1"] == 2 and c["T2"] == 1 and c["T3"] == 1 and c["T4"] == 1
    assert c["T5a"] == 1 and c["T5b"] == 1 and c["T6"] == 1
    assert c["Other_both_P1"] == 1
    assert c["Filtered_low_LCA_support"] == 1
    assert c["Filtered_low_sister_support"] == 1
    # Unrooted tree skipped and recorded
    skip_txt = (tmp_path / "out1/skipped_trees.tsv").read_text()
    assert "unrooted" in skip_txt and "unrooted_gene_tree" in skip_txt
    assert (tmp_path / "out1/numed_sptree.nwk").exists()
    assert (tmp_path / "out1/run_info.json").exists()
    # Self-explanatory concrete biological meaning and status columns present in topo_summary.tsv
    summary_rows = list(csv.DictReader((tmp_path / "out1/topo_summary.tsv").open(), delimiter="\t"))
    t1_row = next(r for r in summary_rows if r["topology"] == "T1")
    assert t1_row["status"] == "classified"
    assert "two_parent_allopolyploid" in t1_row["biological_meaning"]


def test_prescreen_two_clades_mode_and_determinism(tmp_path: Path):
    trees = {
        "tandem_t1": "(((((H_1:0.05,H_3:0.05)99:0.05,P1_1:0.1)90:0.1,(P2_1:0.1,H_2:0.1)85:0.1)95:0.1,O_1:0.2)100:0.1,ROOT_1:0.3);\n",
        "auto_t4": "(((H_1:0.1,H_2:0.1)95:0.1,O_1:0.2)100:0.1,ROOT_1:0.3);\n",
    }
    _write_dataset(tmp_path / "in", trees)
    common = [
        "Hybrid_Tracer", "--min_pair", "1", "--min_classified", "1",
        "--input_GF_list", "in/gf.txt", "--input_Seq_GF_list", "in/aln.txt",
        "--input_sps_tree", "in/sptree.nwk", "--input_imap", "in/imap.txt",
        "--mrca_node", "H,P2", "--target_species", "H", "--outgroup_species", "O",
    ]
    p_strict = _run_cli(tmp_path, *common, "--copy_mode", "strict_2_genes", "--output_dir", "out_strict")
    p_c1 = _run_cli(tmp_path, *common, "--copy_mode", "two_clades", "--output_dir", "out_c1")
    p_c2 = _run_cli(tmp_path, *common, "--copy_mode", "two_clades", "--output_dir", "out_c2")
    assert p_strict.returncode == 0 and p_c1.returncode == 0 and p_c2.returncode == 0
    s_info = json.loads((tmp_path / "out_strict/hybrid_decision.json").read_text())
    c1_info = json.loads((tmp_path / "out_c1/hybrid_decision.json").read_text())
    assert s_info["usable_families"] == 0 and s_info["topology_counts"]["T4"] == 1
    assert c1_info["usable_families"] == 1 and c1_info["topology_counts"]["T1"] == 1 and c1_info["topology_counts"]["T4"] == 1
    assert (tmp_path / "out_c1/diagnostics/parent_candidates.tsv").exists()
    for fn in ("topo_summary.tsv", "sister_pair_matrix.tsv", "per_unit_topologies.tsv", "hybrid_summary.txt", "diagnostics/parent_candidates.tsv"):
        assert (tmp_path / "out_c1" / fn).read_bytes() == (tmp_path / "out_c2" / fn).read_bytes()


def test_prescreen_stage2_hyde_detects_true_allopolyploid_signal(tmp_path: Path):
    """Build 25 T1 + 25 T2 + 25 T3 families with clean allopolyploid DNA sequences:
    H_1 matches P1 (BBAA sites), H_2 matches P2 (ABBA sites), minimal BABA noise ->
    Stage-2 HyDe must run on request and detect P1 x P2 -> H with Z > 3, P < 0.01, Gamma ~ 0.5!
    """
    t1_nwk = "((((P1_1:0.1,H_1:0.1)90:0.1,(P2_1:0.1,H_2:0.1)85:0.1)95:0.1,O_1:0.2)100:0.1,ROOT_1:0.3);\n"
    t2_nwk = "((((P1_1:0.1,H_1:0.1)80:0.1,H_2:0.1)90:0.1,O_1:0.2)100:0.1,ROOT_1:0.3);\n"
    t3_nwk = "((((P2_1:0.1,H_1:0.1)80:0.1,H_2:0.1)90:0.1,O_1:0.2)100:0.1,ROOT_1:0.3);\n"

    # 300 sites per block: 200 invariant + 45 P1=H_1 derived + 45 P2=H_2 derived + 10 small noise
    seq_o = "A" * 200 + "A" * 45 + "A" * 45 + "A" * 5 + "A" * 5
    seq_p1 = "A" * 200 + "C" * 45 + "A" * 45 + "G" * 5 + "A" * 5
    seq_p2 = "A" * 200 + "A" * 45 + "G" * 45 + "G" * 5 + "T" * 5
    seq_h1 = "A" * 200 + "C" * 45 + "A" * 45 + "A" * 5 + "A" * 5  # shares derived C with P1
    seq_h2 = "A" * 200 + "A" * 45 + "G" * 45 + "A" * 5 + "T" * 5  # shares derived G/T with P2

    trees = {}
    seqs_by_og = {}
    for i in range(25):
        for prefix, nwk in (("T1_", t1_nwk), ("T2_", t2_nwk), ("T3_", t3_nwk)):
            og = f"{prefix}{i:02d}"
            trees[og] = nwk
            seqs_by_og[og] = {
                "O_1": seq_o, "P1_1": seq_p1, "P2_1": seq_p2,
                "H_1": seq_h1, "H_2": seq_h2, "ROOT_1": seq_o,
            }
    imap = {"O_1": "O", "P1_1": "P1", "P2_1": "P2", "H_1": "H", "H_2": "H", "ROOT_1": "ROOT"}
    _write_dataset(tmp_path / "in", trees, seqs_by_og=seqs_by_og, imap=imap)

    p = _run_cli(
        tmp_path,
        "Hybrid_Tracer", "--hyde",
        "--input_GF_list", "in/gf.txt", "--input_Seq_GF_list", "in/aln.txt",
        "--input_sps_tree", "in/sptree.nwk", "--input_imap", "in/imap.txt",
        "--mrca_node", "H,P2", "--target_species", "H", "--outgroup_species", "O",
        "--output_dir", "out_hyde",
    )
    assert p.returncode == 0, p.stderr
    info = json.loads((tmp_path / "out_hyde/hybrid_decision.json").read_text())
    assert info["call"] == "two"
    assert info["hyde_attempted"] is True
    assert (tmp_path / "out_hyde/diagnostics/hyde_stage2_results.tsv").exists()
    assert (tmp_path / "out_hyde/diagnostics/hyde_stage2_site_patterns.tsv").exists()

    # Check Stage-2 pooled HyDe detects P1 x P2 -> H strongly with Gamma ~ 0.5
    pooled_t1 = info["stage2_hyde"]["T1_only_diagnostic"]["pooled"]
    h_row = next(r for r in pooled_t1 if r["Hybrid"] == "H")
    assert h_row["Zscore"] > 5.0
    assert h_row["Pvalue"] < 1e-5
    assert 0.35 <= h_row["Gamma"] <= 0.65
    assert info["stage2_hyde"]["T1_only_diagnostic"]["site_pattern_distortion_warning"] is False


def test_prescreen_cli_validation_and_output_protection(tmp_path: Path):
    trees = {"t1": "((((P1_1:0.1,H_1:0.1)90:0.1,(P2_1:0.1,H_2:0.1)85:0.1)95:0.1,O_1:0.2)100:0.1,ROOT_1:0.3);\n"}
    _write_dataset(tmp_path / "in", trees)
    base = [
        "Hybrid_Tracer",
        "--input_GF_list", "in/gf.txt", "--input_Seq_GF_list", "in/aln.txt",
        "--input_sps_tree", "in/sptree.nwk", "--input_imap", "in/imap.txt",
    ]
    # Mutually exclusive with --integrated
    assert _run_cli(tmp_path, *base, "--hyde", "--integrated", "--mrca_node", "H,P2",
                    "--target_species", "H", "--outgroup_species", "O", "--output_dir", "e1").returncode == 2
    # Missing --target_species
    assert _run_cli(tmp_path, *base, "--hyde", "--mrca_node", "H,P2",
                    "--outgroup_species", "O", "--output_dir", "e2").returncode == 2
    # Missing --outgroup_species
    assert _run_cli(tmp_path, *base, "--hyde", "--mrca_node", "H,P2",
                    "--target_species", "H", "--output_dir", "e3").returncode == 2
    # --target_species outside --mrca_node
    assert _run_cli(tmp_path, *base, "--hyde", "--mrca_node", "P1,H",
                    "--target_species", "P2", "--outgroup_species", "O", "--output_dir", "e4").returncode == 2
    # --outgroup_species inside --mrca_node
    assert _run_cli(tmp_path, *base, "--hyde", "--mrca_node", "H,P2",
                    "--target_species", "H", "--outgroup_species", "P1", "--output_dir", "e5").returncode == 2
    # Topology-only mode accepts a target without a mode flag
    assert _run_cli(tmp_path, *base, "--mrca_node", "H,P2",
                    "--target_species", "H", "--outgroup_species", "O", "--output_dir", "e6").returncode == 0
    # Existing output dir rejected on second run
    p1 = _run_cli(tmp_path, *base, "--min_pair", "1", "--min_classified", "1", "--mrca_node", "H,P2",
                  "--target_species", "H", "--outgroup_species", "O", "--output_dir", "e_reuse")
    assert p1.returncode == 0
    p2 = _run_cli(tmp_path, *base, "--min_pair", "1", "--min_classified", "1", "--mrca_node", "H,P2",
                  "--target_species", "H", "--outgroup_species", "O", "--output_dir", "e_reuse")
    assert p2.returncode == 2
    assert "not empty" in p2.stderr


def votes(pair=0,a=0,b=0,direct=0,ac=0,observed='ABC'):
    from phylotracer.hybrid_parents import vote_summary
    rows=[]
    for k,hits,rel in [(pair,'AB','pair'),(a,'A','single'),(b,'B','single'),(direct,'','direct_H'),(ac,'AC','pair')]:
        rows.extend([dict(hits=list(hits),present=set(observed),relation=rel,status='usable')]*k)
    return vote_summary(rows,'ABC',10,20,50,.1)


def test_decision_gate_all_modes():
    assert votes(25,40,30,100)['call']=='two'
    assert votes(2,200,0,150)['parents']==['A']
    assert votes(0,1,180,150)['parents']==['B']
    assert votes(1,3,2,300)['call']=='zero'
    assert votes(2,2,1,2)['call']=='insufficient'
    assert votes(25,ac=25)['call']=='ambiguous'
    assert votes(direct=100,observed='')['call']=='insufficient'
