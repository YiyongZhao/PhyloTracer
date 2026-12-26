"""Comprehensive P0, P1, and P2 regression tests for target-first Hybrid_Tracer (v1.1.2 target-first)."""
from __future__ import annotations

import csv
import itertools
import json
import math
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from phylotracer import hybrid_prescreen as hp
from phylotracer import read_phylo_tree
from phylotracer.input_checks import InputError

REPO = Path(__file__).resolve().parent.parent


def _run_cli(cwd: Path, *args: str, hashseed: str = "0") -> subprocess.CompletedProcess:
    env = os.environ.copy()
    env["PYTHONPATH"] = str(REPO) + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    env["PYTHONHASHSEED"] = hashseed
    env.setdefault("QT_QPA_PLATFORM", "offscreen")
    env.setdefault("MPLBACKEND", "Agg")
    return subprocess.run(
        [sys.executable, "-B", "-m", "phylotracer.Phylo_Tracer", *args],
        cwd=str(cwd),
        env=env,
        capture_output=True,
        text=True,
    )


def _strict_json_loads(text: str):
    def _reject(tok):
        raise ValueError(f"Non-standard JSON constant: {tok}")
    return json.loads(text, parse_constant=_reject)


# ----------------------------------------------------------------------
# P0-01: Constant sequences, invalid estimates, strict JSON
# ----------------------------------------------------------------------

def test_p0_constant_and_invalid_estimates(tmp_path: Path):
    # 1. Unit-level validation of _evaluate_hyde_triple
    # Negative Z with 0 < Gamma < 1 is VALID (not significant, not invalid)
    st, ok, z, p, g, pt = hp._evaluate_hyde_triple({"Zscore": -5.0, "Pvalue": 0.9999, "Gamma": 0.4})
    assert st == hp.STATUS_VALID and ok is True and z == -5.0 and pt == 0.9999
    # Positive Z with rounded Pvalue==0 recovers erfc tail
    st, ok, z, p, g, pt = hp._evaluate_hyde_triple({"Zscore": 10.0, "Pvalue": 0.0, "Gamma": 0.5})
    assert st == hp.STATUS_VALID and ok is True and pt is not None and 0 < pt < 1e-20
    # NaN / Inf / sentinel / out-of-bounds Gamma -> invalid_estimate
    for bad in (
        {"Zscore": 3.16, "Pvalue": 0.00078, "Gamma": float("nan")},
        {"Zscore": float("inf"), "Pvalue": 0.0, "Gamma": 0.5},
        {"Zscore": 99999.9, "Pvalue": 0.0, "Gamma": 0.5},
        {"Zscore": 5.0, "Pvalue": 1e-5, "Gamma": 0.0},
        {"Zscore": 5.0, "Pvalue": 1e-5, "Gamma": 1.0},
        {"Zscore": 5.0, "Pvalue": 1e-5, "Gamma": 1.5},
        {"Zscore": 5.0, "Pvalue": -0.1, "Gamma": 0.5},
    ):
        st, ok, _, _, _, pt = hp._evaluate_hyde_triple(bad)
        assert st == hp.STATUS_INVALID_ESTIMATE and ok is False and pt is None

    # 2. Full CLI negative control: 60 families with constant 'A' * 100
    d = tmp_path / "const"
    d.mkdir()
    (d / "sp.nwk").write_text("((((A,H),B),O),R);\n", encoding="utf-8")
    imap, gf, aln = [], [], []
    seq = "A" * 100
    for i in range(20):
        for kind, tmpl in (
            ("t1", "((((A_{k}:0.1,H_{k}a:0.1)95:0.1,(B_{k}:0.1,H_{k}b:0.1)95:0.1)95:0.1,O_{k}:0.2)95:0.1,R_{k}:0.2);"),
            ("t2", "((((A_{k}:0.1,H_{k}a:0.1)95:0.1,H_{k}b:0.1)95:0.1,O_{k}:0.2)95:0.1,R_{k}:0.2);"),
            ("t3", "((((B_{k}:0.1,H_{k}a:0.1)95:0.1,H_{k}b:0.1)95:0.1,O_{k}:0.2)95:0.1,R_{k}:0.2);"),
        ):
            k = f"{kind}{i}"
            og = f"{kind}_{i:02d}"
            tp = d / f"{og}.nwk"
            ap = d / f"{og}.fas"
            tp.write_text(tmpl.format(k=k) + "\n", encoding="utf-8")
            genes = [f"A_{k}", f"B_{k}", f"H_{k}a", f"H_{k}b", f"O_{k}", f"R_{k}"]
            ap.write_text("".join(f">{g}\n{seq}\n" for g in genes), encoding="utf-8")
            gf.append(f"{og}\t{tp}")
            aln.append(f"{og}\t{ap}")
            for g, s in zip(genes, ("A", "B", "H", "H", "O", "R")):
                imap.append(f"{g}\t{s}")
    (d / "imap.txt").write_text("\n".join(imap) + "\n", encoding="utf-8")
    (d / "gf.txt").write_text("\n".join(gf) + "\n", encoding="utf-8")
    (d / "aln.txt").write_text("\n".join(aln) + "\n", encoding="utf-8")

    p = _run_cli(
        tmp_path,
        "Hybrid_Tracer", "--hyde",
        "--input_GF_list", str(d / "gf.txt"),
        "--input_Seq_GF_list", str(d / "aln.txt"),
        "--input_sps_tree", str(d / "sp.nwk"),
        "--input_imap", str(d / "imap.txt"),
        "--mrca_node", "H,B", "--target_species", "H", "--outgroup_species", "O",
        "--output_dir", str(tmp_path / "out_const"),
    )
    assert p.returncode == 0, p.stderr
    raw_json = (tmp_path / "out_const/hybrid_decision.json").read_text(encoding="utf-8")
    info = _strict_json_loads(raw_json)
    assert info["call"] == "two"
    assert info["hyde_attempted"] is True
    assert info["hyde_completed"] is False
    assert info["n_valid_tests"] == 0
    assert info["n_invalid_tests"] > 0
    assert info["final_interpretation"] == "NO_VALID_HYDE_ESTIMATES"
    # Every Stage-2 row must be no_informative_sites and valid=False
    rows = list(csv.DictReader((tmp_path / "out_const/diagnostics/hyde_stage2_results.tsv").open(), delimiter="\t"))
    assert len(rows) > 0
    assert all(r["status"] == hp.STATUS_NO_INFORMATIVE_SITES and r["valid"] == "False" for r in rows)
    # Site patterns must have Delta == NA
    prows = list(csv.DictReader((tmp_path / "out_const/diagnostics/hyde_stage2_site_patterns.tsv").open(), delimiter="\t"))
    assert all(r["Delta"] == "NA" and r["pattern_status"] == hp.STATUS_NO_INFORMATIVE_SITES for r in prows)


# ----------------------------------------------------------------------
# P1-01: Unified node support scale
# ----------------------------------------------------------------------

@pytest.mark.parametrize("frac,pct,cutoff,expected", [
    ("0.95", "95", 50, "T1"),
    ("0.80", "80", 80, "T1"),
    ("0.50", "50", 50, "T1"),
    ("0.29", "29", 29, "T1"),
    ("0.29", "29", 30, "Filtered_low_LCA_support"),
    ("0.50", "50", 0.5, "T1"),
    ("0.95", "95", 1, "T1"),
    ("0.95", "95", 100, "Filtered_low_LCA_support"),
    ("0.95", "95", 0, "T1"),
])
def test_p1_support_scale_equivalence(frac, pct, cutoff, expected):
    g2s = {"A1": "A", "B1": "B", "H1": "H", "H2": "H", "O1": "O", "R1": "R"}
    nwk_f = f"((((A1:0.1,H1:0.1){frac}:0.1,(B1:0.1,H2:0.1){frac}:0.1){frac}:0.1,O1:0.2)1.0:0.1,R1:0.2);"
    nwk_p = f"((((A1:0.1,H1:0.1){pct}:0.1,(B1:0.1,H2:0.1){pct}:0.1){pct}:0.1,O1:0.2)100:0.1,R1:0.2);"
    tf, tp = read_phylo_tree(nwk_f), read_phylo_tree(nwk_p)
    sf, _, hnf = hp._tree_support_metadata(tf, nwk_f)
    sp, _, hnp = hp._tree_support_metadata(tp, nwk_p)
    uf = hp.maximal_pure_clades(tf, {"A", "B", "H"}, g2s)[0]
    up = hp.maximal_pure_clades(tp, {"A", "B", "H"}, g2s)[0]
    cf = hp.classify_two_copy_unit(uf, uf & "H1", uf & "H2", {"H"}, "A", {"A"}, "B", {"B"}, g2s, cutoff, sf, hnf)
    cp = hp.classify_two_copy_unit(up, up & "H1", up & "H2", {"H"}, "A", {"A"}, "B", {"B"}, g2s, cutoff, sp, hnp)
    assert cf["topo_class"] == expected
    assert cp["topo_class"] == expected


def test_p1_support_dual_and_missing_labels():
    g2s = {"A1": "A", "B1": "B", "H1": "H", "H2": "H", "O1": "O", "R1": "R"}
    # Dual SH-aLRT/UFBoot label (80/95 -> first value 80)
    nwk_dual = "((((A1:0.1,H1:0.1)80/95:0.1,(B1:0.1,H2:0.1)80/95:0.1)80/95:0.1,O1:0.2)100/100:0.1,R1:0.2);"
    td = read_phylo_tree(nwk_dual)
    sd, _, hnd = hp._tree_support_metadata(td, nwk_dual)
    ud = hp.maximal_pure_clades(td, {"A", "B", "H"}, g2s)[0]
    assert hp.classify_two_copy_unit(ud, ud & "H1", ud & "H2", {"H"}, "A", {"A"}, "B", {"B"}, g2s, 80, sd, hnd)["topo_class"] == "T1"
    assert hp.classify_two_copy_unit(ud, ud & "H1", ud & "H2", {"H"}, "A", {"A"}, "B", {"B"}, g2s, 85, sd, hnd)["topo_class"] == "Filtered_low_LCA_support"

    # Unlabeled tree: passes (consistent with core), but reports NA rather than 1 or 100
    nwk_unlab = "((((A1:0.1,H1:0.1):0.1,(B1:0.1,H2:0.1):0.1):0.1,O1:0.2):0.1,R1:0.2);"
    tu = read_phylo_tree(nwk_unlab)
    su, src, hnu = hp._tree_support_metadata(tu, nwk_unlab)
    assert src == "unlabeled_tree_default" and hnu is False
    uu = hp.maximal_pure_clades(tu, {"A", "B", "H"}, g2s)[0]
    cu = hp.classify_two_copy_unit(uu, uu & "H1", uu & "H2", {"H"}, "A", {"A"}, "B", {"B"}, g2s, 50, su, hnu)
    assert cu["topo_class"] == "T1" and cu["lca_support"] == "NA"


# ----------------------------------------------------------------------
# P1-02: Copy-to-sister binding & exact og00016 counterexample
# ----------------------------------------------------------------------

def test_p1_copy_sister_alignment():
    # Exact Codex counterexample: og00016 unit_idx=8
    nwk = "(((BAVAChr12g01245:0.1,(BAVAChr12g01246:0.1,CECAChr03g01389:0.1)95:0.1)95:0.1,QUSA1:0.2)100:0.1,R1:0.2);"
    g2s = {"BAVAChr12g01245": "BAVA", "BAVAChr12g01246": "BAVA", "CECAChr03g01389": "CECA", "QUSA1": "QUSA", "R1": "R"}
    t = read_phylo_tree(nwk)
    u = hp.maximal_pure_clades(t, {"BAVA", "CECA", "TAIN"}, g2s)[0]
    cls = hp.classify_two_copy_unit(
        u, u & "BAVAChr12g01245", u & "BAVAChr12g01246",
        {"BAVA"}, "CECA", {"CECA"}, "TAIN", {"TAIN"}, g2s, 50.0, 100.0, True,
    )
    assert cls["topo_class"] == "T2"
    assert cls["copy1_genes"] == ("BAVAChr12g01246",)
    assert cls["sister1"] == "CECA"
    assert cls["sister1_genes"] == ("CECAChr03g01389",)
    assert cls["copy2_genes"] == ("BAVAChr12g01245",)
    assert cls["sister2"] == "none"
    assert cls["copy1_role"] == "inner" and cls["copy2_role"] == "outer"
    # T1 canonical ordering: copy1 always sister to P1, copy2 always sister to P2
    nwk_t1_rev = "((((B1:0.1,H_b:0.1)90:0.1,(A1:0.1,H_a:0.1)90:0.1)95:0.1,O1:0.2)100:0.1,R1:0.2);"
    g2s_t1 = {"A1": "A", "B1": "B", "H_a": "H", "H_b": "H", "O1": "O", "R1": "R"}
    t1 = read_phylo_tree(nwk_t1_rev)
    u1 = hp.maximal_pure_clades(t1, {"A", "B", "H"}, g2s_t1)[0]
    c1 = hp.classify_two_copy_unit(u1, u1 & "H_b", u1 & "H_a", {"H"}, "A", {"A"}, "B", {"B"}, g2s_t1, 50.0, 100.0, True)
    assert c1["topo_class"] == "T1"
    assert c1["copy1_genes"] == ("H_a",) and c1["sister1"] == "A"
    assert c1["copy2_genes"] == ("H_b",) and c1["sister2"] == "B"


# ----------------------------------------------------------------------
# P1-03: Target species & candidate parent constraints
# ----------------------------------------------------------------------

def test_p1_target_and_parent_constraints():
    sp = read_phylo_tree("((((A,H),B),O),R);")
    from types import SimpleNamespace
    from phylotracer.hybrid_parents import design
    a=SimpleNamespace(target_species='H,B',copy_mode='two_clades',mrca_node=['H,B'],outgroup_species='O',
                      compare_outgroups=None,hyde=False,lineage_map=None)
    with pytest.raises(InputError, match='not monophyletic'):
        design(a,sp,{x:x for x in 'AHBO'})
    a.target_species='A,H'
    assert design(a,sp,{x:x for x in 'AHBO'})[2]=={'A','H'}
    a.target_species='H';a.mrca_node=['H,C']
    assert set(design(a,read_phylo_tree('((((H,A),B),C),O);'),{'h':'H'})[3])=={'A','B','C'}


# ----------------------------------------------------------------------
# P1-04: two_clades separates multi-gene pure-H clade from strict T4
# ----------------------------------------------------------------------

def test_p1_two_clades_and_multigene_t4(tmp_path: Path):
    d = tmp_path / "in"
    d.mkdir()
    (d / "sp.nwk").write_text("((((A,H),B),O),R);\n", encoding="utf-8")
    imap = {"A1": "A", "B1": "B", "H1": "H", "H2": "H", "H3": "H", "O1": "O", "R1": "R"}
    (d / "imap.txt").write_text("\n".join(f"{g}\t{s}" for g, s in imap.items()) + "\n", encoding="utf-8")
    (d / "sg.txt").write_text("H1\tsubA\nH2\tsubB\nH3\tsubA\n", encoding="utf-8")
    trees = {
        "strict_t4": "(((H1:0.1,H2:0.1)95:0.1,O1:0.2)100:0.1,R1:0.2);\n",
        "triple_h": "((((H1:0.1,H2:0.1)95:0.1,H3:0.1)98:0.1,O1:0.2)100:0.1,R1:0.2);\n",
        "tandem_t1": "(((((H1:0.05,H3:0.05)99:0.05,A1:0.1)90:0.1,(B1:0.1,H2:0.1)90:0.1)95:0.1,O1:0.2)100:0.1,R1:0.2);\n",
    }
    gf = []
    import re
    (d/'imap.txt').write_text(''.join(f'{g}.{og}\t{sp}\n' for og in trees for g,sp in imap.items()))
    (d/'sg.txt').write_text('H1.tandem_t1\tsubA\nH2.tandem_t1\tsubB\nH3.tandem_t1\tsubA\n')
    for og, nwk in trees.items():
        nwk=re.sub(r'[ABHOR]\d+',lambda m,og=og:m[0]+'.'+og,nwk)
        tp = d / f"{og}.nwk"
        tp.write_text(nwk, encoding="utf-8")
        gf.append(f"{og}\t{tp}")
    (d / "gf.txt").write_text("\n".join(gf) + "\n", encoding="utf-8")

    p = _run_cli(
        tmp_path,
        "Hybrid_Tracer", "--min_classified", "1", "--min_pair", "1",
        "--copy_mode", "two_clades",
        "--subgenome_labels", str(d / "sg.txt"),
        "--input_GF_list", str(d / "gf.txt"),
        "--input_sps_tree", str(d / "sp.nwk"),
        "--input_imap", str(d / "imap.txt"),
        "--mrca_node", "H,B", "--target_species", "H", "--outgroup_species", "O",
        "--output_dir", str(tmp_path / "out"),
    )
    assert p.returncode == 0, p.stderr
    info = _strict_json_loads((tmp_path / "out/hybrid_decision.json").read_text())
    assert info["topology_counts"]["T4"] == 1
    assert info["topology_counts"]["Multi_gene_H_clade"] == 1
    assert info["topology_counts"]["T1"] == 1
    urows = {r["og_id"]: r for r in csv.DictReader((tmp_path / "out/per_unit_topologies.tsv").open(), delimiter="\t")}
    assert urows["triple_h"]["topo_class"] == "Multi_gene_H_clade"
    assert urows["triple_h"]["raw_target_gene_count"] == "3"
    assert urows["triple_h"]["tandem_status"] == "unknown"
    assert urows["tandem_t1"]["copy_complexity"] == "two_clades_with_within_lineage_dup"
    assert urows["tandem_t1"]["subgenome_status"] == "different"


# ----------------------------------------------------------------------
# P1-05: Polytomy invariance & T6 parent clade support
# ----------------------------------------------------------------------

def test_p1_polytomy_and_t6_support():
    g2s = {"A1": "A", "A2": "A", "B1": "B", "H1": "H", "H2": "H", "O1": "O", "R1": "R"}
    # T5 intermediate node has 3 children -> must be Other_polytomy_at_nested_node under ALL child rotations
    p1 = "(((((A1:0.1,H1:0.1)90:0.1,B1:0.1,A2:0.1)90:0.1,H2:0.1)90:0.1,O1:0.2)100:0.1,R1:0.2);"
    p2 = "((((A2:0.1,(A1:0.1,H1:0.1)90:0.1,B1:0.1)90:0.1,H2:0.1)90:0.1,O1:0.2)100:0.1,R1:0.2);"
    for nwk in (p1, p2):
        t = read_phylo_tree(nwk)
        u = hp.maximal_pure_clades(t, {"A", "B", "H"}, g2s)[0]
        c = hp.classify_two_copy_unit(u, u & "H1", u & "H2", {"H"}, "A", {"A"}, "B", {"B"}, g2s, 50.0, 100.0, True)
        assert c["topo_class"] == "Other_polytomy_at_nested_node"

    # T6 with low (A1,B1) parent-clade support=2 must be filtered!
    t6_low = "(((((A1:0.1,B1:0.1)2:0.1,H1:0.1)90:0.1,H2:0.1)90:0.1,O1:0.2)100:0.1,R1:0.2);"
    t6 = read_phylo_tree(t6_low)
    u6 = hp.maximal_pure_clades(t6, {"A", "B", "H"}, g2s)[0]
    c6 = hp.classify_two_copy_unit(u6, u6 & "H1", u6 & "H2", {"H"}, "A", {"A"}, "B", {"B"}, g2s, 50.0, 100.0, True)
    assert c6["topo_class"] == "Filtered_low_sister_support"
    assert c6["filter_reason"] == "low_parent_clade_support"
    assert c6["parent_clade_support"] == "2"


# ----------------------------------------------------------------------
# P1-06: Deterministic multi-unit per OG selection across rotations & hash seeds
# ----------------------------------------------------------------------

def test_p1_multi_unit_deterministic_selection(tmp_path: Path):
    d = tmp_path / "rot"
    d.mkdir()
    (d / "sp.nwk").write_text("((((A,H),B),O),R);\n", encoding="utf-8")
    imap = {"A1": "A", "B1": "B", "A2": "A", "B2": "B", "H1": "H", "H2": "H", "H3": "H", "H4": "H", "O1": "O", "R1": "R"}
    (d / "imap.txt").write_text("\n".join(f"{g}\t{s}" for g, s in imap.items()) + "\n", encoding="utf-8")
    unit_t1 = "((A1:0.1,H1:0.1)90:0.1,(B1:0.1,H2:0.1)90:0.1)90:0.1"
    unit_t4 = "((A2:0.1,B2:0.1)90:0.1,(H3:0.1,H4:0.1)90:0.1)90:0.1"
    nwk0 = f"((({unit_t1},O1:0.2)95:0.1,{unit_t4})95:0.1,R1:0.2);\n"
    nwk1 = f"(({unit_t4},(O1:0.2,{unit_t1})95:0.1)95:0.1,R1:0.2);\n"
    outs = []
    for tag, nwk, seed in (("r0", nwk0, "1"), ("r1", nwk1, "42")):
        tp = d / f"multi_{tag}.nwk"
        tp.write_text(nwk, encoding="utf-8")
        gf = d / f"gf_{tag}.txt"
        gf.write_text(f"multi\t{tp}\n", encoding="utf-8")
        out_dir = tmp_path / f"out_{tag}"
        p = _run_cli(
            tmp_path,
            "Hybrid_Tracer", "--min_classified", "1", "--min_pair", "1",
            "--input_GF_list", str(gf),
            "--input_sps_tree", str(d / "sp.nwk"),
            "--input_imap", str(d / "imap.txt"),
            "--mrca_node", "H,B", "--target_species", "H", "--outgroup_species", "O",
            "--output_dir", str(out_dir),
            hashseed=seed,
        )
        assert p.returncode == 0, p.stderr
        outs.append((out_dir / "per_unit_topologies.tsv").read_text())
    assert outs[0] == outs[1]


# ----------------------------------------------------------------------
# P1-07: Strict FASTA & gene ID QC
# ----------------------------------------------------------------------

def test_p1_fasta_and_id_qc(tmp_path: Path):
    # Duplicate ID
    p_dup = tmp_path / "dup.fas"
    p_dup.write_text(">g1\nAAAA\n>g1\nCCCC\n", encoding="utf-8")
    seqs, err, _ = hp._read_dna_alignment_strict(p_dup)
    assert seqs is None and err is not None and err.startswith("duplicate_fasta_id")

    # Unequal length
    p_uneq = tmp_path / "uneq.fas"
    p_uneq.write_text(">g1\nAAAA\n>g2\nAAAAAA\n", encoding="utf-8")
    seqs, err, _ = hp._read_dna_alignment_strict(p_uneq)
    assert seqs is None and err is not None and err.startswith("unequal_alignment_length")

    # Protein sequence
    p_prot = tmp_path / "prot.fas"
    p_prot.write_text(">g1\nPEPTIDE\n", encoding="utf-8")
    seqs, err, _ = hp._read_dna_alignment_strict(p_prot)
    assert seqs is None and err is not None and err.startswith("invalid_dna_characters")

    # Empty sequence
    p_emp = tmp_path / "emp.fas"
    p_emp.write_text(">g1\n\n>g2\nAAAA\n", encoding="utf-8")
    seqs, err, _ = hp._read_dna_alignment_strict(p_emp)
    assert seqs is None and err is not None and err.startswith("empty_sequence")


# ----------------------------------------------------------------------
# P1-08: Gating thresholds, edge cases A-F, revised vs legacy
# ----------------------------------------------------------------------

def test_p1_gating_thresholds_and_sensitivity():
    from test_hybrid_prescreen import votes
    assert votes(1000)['call']=='two'
    assert votes(19,19,19)['call']=='ambiguous'
    assert votes(20,20,20,1000)['call']=='ambiguous'
    assert votes(0,50,0,1000)['call']=='ambiguous'
    assert votes(19,50,19)['call']=='one'
    assert votes(a=100,direct=50,observed='A')['call']=='insufficient'
    assert votes(10,direct=90)['call']=='ambiguous'


# ----------------------------------------------------------------------
# P1-10: Exhaustive 256 ACGT site patterns & Delta bootstrap
# ----------------------------------------------------------------------

def test_p1_site_pattern_delta_and_bootstrap():
    bases = [ord(c) for c in "ACGT"]
    combos = list(itertools.product(bases, repeat=4))
    assert len(combos) == 256
    arr = np.array(combos, dtype=np.uint8)
    pats = hp._site_pattern_22_counts(arr[:, 0], arr[:, 1], arr[:, 2], arr[:, 3])
    # Each 2:2 pattern has 4*3 = 12 combinations out of 256
    assert pats["O_eq_P1_and_H_eq_P2"] == 12
    assert pats["O_eq_H_and_P1_eq_P2"] == 12
    assert pats["O_eq_P2_and_P1_eq_H"] == 12
    assert pats["informative_22_sites"] == 36
    m = hp._site_pattern_metrics(pats, 256)
    assert m["delta"] == 0.0 and m["site_pattern_distortion_warning"] is False
    # Zero denominator -> NA (None)
    m0 = hp._site_pattern_metrics({"O_eq_P1_and_H_eq_P2": 0, "O_eq_H_and_P1_eq_P2": 0, "O_eq_P2_and_P1_eq_H": 0}, 100)
    assert m0["delta"] is None and m0["pattern_status"] == hp.STATUS_NO_INFORMATIVE_SITES
    # Bootstrap determinism
    triplets = [(10, 20, 10)] * 30
    b1 = hp._bootstrap_delta_ci(triplets, n_boot=200, seed=7)
    b2 = hp._bootstrap_delta_ci(triplets, n_boot=200, seed=7)
    assert b1 == b2 and b1["delta_observed"] == pytest.approx(0.25)


# ----------------------------------------------------------------------
# P2-01 & P2-02: --prescreen_only without --input_Seq_GF_list + --prescreen_plot
# ----------------------------------------------------------------------

def test_p2_prescreen_only_without_seq_list_and_plots(tmp_path: Path):
    d = tmp_path / "in"
    d.mkdir()
    (d / "sp.nwk").write_text("((((P1,H),P2),O),R);\n", encoding="utf-8")
    imap = {"P1_1": "P1", "P2_1": "P2", "H_1": "H", "H_2": "H", "O_1": "O", "R_1": "R"}
    (d / "imap.txt").write_text("\n".join(f"{g}\t{s}" for g, s in imap.items()) + "\n", encoding="utf-8")
    tp = d / "t1.nwk"
    tp.write_text("((((P1_1:0.1,H_1:0.1)90:0.1,(P2_1:0.1,H_2:0.1)90:0.1)95:0.1,O_1:0.2)100:0.1,R_1:0.2);\n", encoding="utf-8")
    (d / "gf.txt").write_text(f"t1\t{tp}\n", encoding="utf-8")

    # Default discovery succeeds WITHOUT --input_Seq_GF_list and generates plots
    p = _run_cli(
        tmp_path,
        "Hybrid_Tracer", "--min_classified", "1", "--min_pair", "1", "--visualize",
        "--input_GF_list", str(d / "gf.txt"),
        "--input_sps_tree", str(d / "sp.nwk"),
        "--input_imap", str(d / "imap.txt"),
        "--mrca_node", "H,P2", "--target_species", "H", "--outgroup_species", "O",
        "--output_dir", str(tmp_path / "out_noseq"),
    )
    assert p.returncode == 0, p.stderr
    assert (tmp_path / "out_noseq/diagnostics/family_qc.tsv").exists()
    assert (tmp_path / "out_noseq/diagnostics/copy_classification.tsv").exists()
    assert (tmp_path / "out_noseq/diagnostics/threshold_sensitivity.tsv").exists()
    assert (tmp_path / "out_noseq/figures/prescreen_topologies.png").exists()
    assert (tmp_path / "out_noseq/figures/prescreen_topologies.svg").exists()
    assert not (tmp_path / "out_noseq/figures/prescreen_topologies.pdf").exists()

    # An explicit HyDe request requires a sequence list.
    p_ord = _run_cli(
        tmp_path,
        "Hybrid_Tracer", "--hyde", "--target_species", "H", "--mrca_node", "H,P2", "--outgroup_species", "O",
        "--input_GF_list", str(d / "gf.txt"),
        "--input_sps_tree", str(d / "sp.nwk"),
        "--input_imap", str(d / "imap.txt"),
        "--output_dir", str(tmp_path / "out_ord_fail"),
    )
    assert p_ord.returncode == 2


def test_p1_stage2_gene_blocks_compare_outgroups_and_all_missing(tmp_path: Path):
    # 1. Stage-2 with --gene_blocks, --compare_outgroups, and --split_groups 3
    d = tmp_path / "s2"
    d.mkdir()
    (d / "sp.nwk").write_text("(((((A,H),B),O1),O2),R);\n", encoding="utf-8")
    t1_nwk = "(((((A_{i}:0.1,H_{i}a:0.1)90:0.1,(B_{i}:0.1,H_{i}b:0.1)90:0.1)95:0.1,O1_{i}:0.2)95:0.1,O2_{i}:0.2)95:0.1,R_{i}:0.3);\n"
    seq_o1 = "A" * 150 + "A" * 40 + "A" * 40 + "A" * 5 + "A" * 5
    seq_o2 = "A" * 150 + "A" * 40 + "A" * 40 + "A" * 5 + "A" * 5
    seq_a = "A" * 150 + "C" * 40 + "A" * 40 + "G" * 5 + "A" * 5
    seq_b = "A" * 150 + "A" * 40 + "G" * 40 + "G" * 5 + "T" * 5
    seq_h1 = "A" * 150 + "C" * 40 + "A" * 40 + "A" * 5 + "A" * 5
    seq_h2 = "A" * 150 + "A" * 40 + "G" * 40 + "A" * 5 + "T" * 5
    imap, gf, aln, blocks = [], [], [], []
    for i in range(25):
        og = f"og{i:02d}"
        tp = d / f"{og}.nwk"
        ap = d / f"{og}.fas"
        tp.write_text(t1_nwk.format(i=i), encoding="utf-8")
        gmap = {
            f"A_{i}": ("A", seq_a), f"B_{i}": ("B", seq_b),
            f"H_{i}a": ("H", seq_h1), f"H_{i}b": ("H", seq_h2),
            f"O1_{i}": ("O1", seq_o1), f"O2_{i}": ("O2", seq_o2), f"R_{i}": ("R", seq_o1),
        }
        ap.write_text("".join(f">{g}\n{s}\n" for g, (_, s) in gmap.items()), encoding="utf-8")
        for g, (sp_n, _) in gmap.items():
            imap.append(f"{g}\t{sp_n}")
        blocks.append(f"H_{i}a\tblk_{i // 3}")
        gf.append(f"{og}\t{tp}")
        aln.append(f"{og}\t{ap}")
    (d / "imap.txt").write_text("\n".join(imap) + "\n", encoding="utf-8")
    (d / "gf.txt").write_text("\n".join(gf) + "\n", encoding="utf-8")
    (d / "aln.txt").write_text("\n".join(aln) + "\n", encoding="utf-8")
    (d / "blocks.txt").write_text("\n".join(blocks) + "\n", encoding="utf-8")

    p = _run_cli(
        tmp_path,
        "Hybrid_Tracer", "--hyde", "--visualize",
        "--input_GF_list", str(d / "gf.txt"),
        "--input_Seq_GF_list", str(d / "aln.txt"),
        "--input_sps_tree", str(d / "sp.nwk"),
        "--input_imap", str(d / "imap.txt"),
        "--mrca_node", "H,B", "--target_species", "H", "--outgroup_species", "O1",
        "--compare_outgroups", "O2",
        "--gene_blocks", str(d / "blocks.txt"),
        "--split_groups", "3", "--seed", "7", "--n_boot", "100",
        "--output_dir", str(tmp_path / "out_s2"),
    )
    assert p.returncode == 0, p.stderr
    info = _strict_json_loads((tmp_path / "out_s2/hybrid_decision.json").read_text())
    assert "eligible_2copy" in info["stage2_hyde"]
    assert info["stage2_hyde"]["eligible_2copy"]["n_resample_units"] == 9
    assert info["hyde_completed"] is True and info["n_valid_tests"] > 0
    assert (tmp_path / "out_s2/diagnostics/stage2_batch_summary.tsv").exists()
    assert (tmp_path / "out_s2/diagnostics/stage2_family_assignments.tsv").exists()
    assert (tmp_path / "out_s2/diagnostics/site_pattern_bootstrap.tsv").exists()
    assert (tmp_path / "out_s2/diagnostics/outgroup_sensitivity.tsv").exists()
    assert (tmp_path / "out_s2/figures/stage2_site_patterns.png").exists()
    assert (tmp_path / "out_s2/figures/stage2_site_patterns.svg").exists()
    assert not (tmp_path / "out_s2/figures/stage2_site_patterns.pdf").exists()

    # 2. All alignments missing -> clean NO_USABLE_ALIGNMENTS + alignment_qc.tsv
    bad_aln = d / "bad_aln.txt"
    bad_aln.write_text("\n".join(f"og{i:02d}\t{d / f'nonexistent_{i}.fas'}" for i in range(25)) + "\n", encoding="utf-8")
    p_miss = _run_cli(
        tmp_path,
        "Hybrid_Tracer", "--hyde",
        "--input_GF_list", str(d / "gf.txt"),
        "--input_Seq_GF_list", str(bad_aln),
        "--input_sps_tree", str(d / "sp.nwk"),
        "--input_imap", str(d / "imap.txt"),
        "--mrca_node", "H,B", "--target_species", "H", "--outgroup_species", "O1",
        "--output_dir", str(tmp_path / "out_miss"),
    )
    assert p_miss.returncode == 0, p_miss.stderr
    info_m = _strict_json_loads((tmp_path / "out_miss/hybrid_decision.json").read_text())
    assert info_m["final_interpretation"] == "NO_USABLE_ALIGNMENTS"
    assert info_m["hyde_attempted"] is True and info_m["hyde_completed"] is False
    assert (tmp_path / "out_miss/diagnostics/alignment_qc.tsv").exists()
