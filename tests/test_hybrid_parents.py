"""Contracts for the target-first Hybrid_Tracer workflow."""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from phylotracer import read_phylo_tree
from phylotracer import hybrid_prescreen as hp
from phylotracer.input_checks import InputError


ROOT = Path(__file__).resolve().parent.parent


def _run(cwd: Path, *args: str) -> subprocess.CompletedProcess:
    env = {**os.environ, "PYTHONPATH": str(ROOT), "QT_QPA_PLATFORM": "offscreen", "MPLBACKEND": "Agg"}
    return subprocess.run(
        [sys.executable, "-B", "-m", "phylotracer.Phylo_Tracer", *args],
        cwd=cwd,
        env=env,
        text=True,
        capture_output=True,
    )


def _dataset(tmp_path: Path) -> tuple[Path, Path, Path]:
    (tmp_path / "sp.nwk").write_text("((((A,H),B),O),R);\n")
    imap = {
        "a": "A", "b": "B", "h1": "H", "h2": "H", "o": "O", "r": "R",
    }
    (tmp_path / "imap.txt").write_text("".join(f"{g}\t{s}\n" for g, s in imap.items()))
    tree = "((((a:0.1,h1:0.1)95:0.1,(b:0.1,h2:0.1)95:0.1)95:0.1,o:0.2)95:0.1,r:0.2);\n"
    (tmp_path / "f1.nwk").write_text(tree)
    (tmp_path / "gf.txt").write_text(f"f1\t{tmp_path / 'f1.nwk'}\n")
    return tmp_path / "sp.nwk", tmp_path / "imap.txt", tmp_path / "gf.txt"


def test_unlabelled_support_is_unknown_but_not_filtered():
    tree = read_phylo_tree("(((a,h1),(b,h2)),o);")
    ok, value = hp._eval_node_support(tree.get_common_ancestor("a", "h1"), 50, 100, False)
    assert ok is True and value is None


def test_hyde_interpretation_distinguishes_valid_negative_signal():
    stage = {
        "arms": {
            "eligible_2copy": {
                "n_families": 10,
                "n_resample_units": 10,
                "pooled": [{
                    "direction_role": "target_H",
                    "valid": True, "Gamma": 0.5,
                    "Zscore": -8.0,
                    "P_tail": 1.0,
                    "log_p_tail": 0.0,
                }],
                "batch_summary": [],
            }
        }
    }
    from phylotracer.hybrid_parents import interpret
    assert interpret(stage, 1) == "TARGET_H_VALID_NOT_SIGNIFICANT"


def test_hyde_interpretation_handles_zero_tail_with_log_probability():
    stage = {
        "arms": {
            "eligible_2copy": {
                "n_families": 10,
                "n_resample_units": 10,
                "pooled": [{
                    "direction_role": "target_H",
                    "valid": True, "Gamma": 0.5,
                    "Zscore": 20.0,
                    "P_tail": 0.0,
                    "log_p_tail": -200.0,
                }],
                "batch_summary": [],
            }
        }
    }
    from phylotracer.hybrid_parents import interpret
    assert interpret(stage, 1) == "EXPLORATORY_POOLED_TARGET_H_SIGNAL"


def test_legacy_prescreen_alias_runs_target_first(tmp_path: Path):
    sp, imap, gf = _dataset(tmp_path)
    out = tmp_path / "out"
    p = _run(
        tmp_path,
        "Hybrid_Tracer", "--prescreen", "--prescreen_only", "--min_classified", "1", "--min_pair", "1",
        "--input_GF_list", str(gf), "--input_imap", str(imap),
        "--input_sps_tree", str(sp), "--mrca_node", "H,B",
        "--target_species", "H", "--outgroup_species", "O",
        "--output_dir", str(out),
    )
    assert p.returncode == 0, p.stderr
    decision = json.loads((out / "hybrid_decision.json").read_text())
    assert decision["call"] == "two"
    assert decision["parents"] == ["A", "B"]
    assert decision["hyde_status"] == "NOT_REQUESTED"


def test_prescreen_requires_fresh_output_dir(tmp_path: Path):
    sp, imap, gf = _dataset(tmp_path)
    out = tmp_path / "out"
    out.mkdir()
    (out / "keep.txt").write_text("do not overwrite")
    p = _run(
        tmp_path,
        "Hybrid_Tracer", "--input_GF_list", str(gf), "--input_imap", str(imap),
        "--input_sps_tree", str(sp), "--mrca_node", "H,B",
        "--target_species", "H", "--output_dir", str(out),
    )
    assert p.returncode == 2
    assert (out / "keep.txt").read_text() == "do not overwrite"


def test_order_candidate_parents_rejects_non_monophyletic_target():
    tree = read_phylo_tree("((((A,H),B),C),O);")
    with pytest.raises(InputError, match="not monophyletic"):
        hp._check_monophyletic(tree, {"H", "B"}, "target")


@pytest.mark.parametrize('tail,log_tail,z,gamma,expected',[
    (0.,-1000.,45.,.5,'EXPLORATORY_POOLED_TARGET_H_SIGNAL'),
    (0.,None,50.,.5,'EXPLORATORY_POOLED_TARGET_H_SIGNAL'),
    (1e-300,None,35.,.5,'EXPLORATORY_POOLED_TARGET_H_SIGNAL'),
    (.05,None,1.64,.5,'TARGET_H_VALID_NOT_SIGNIFICANT'),
    (None,None,55.,.5,'TARGET_H_UNTESTABLE'),
    (0.,-1000.,55.,1.5,'TARGET_H_UNTESTABLE'),
    (0.,-1000.,-1.,.5,'TARGET_H_VALID_NOT_SIGNIFICANT'),
    (float('nan'),None,6.,.5,'TARGET_H_UNTESTABLE')])
def test_tail_boundary(tail,log_tail,z,gamma,expected):
    from phylotracer.hybrid_parents import interpret
    row=dict(direction_role='target_H',Zscore=z,Gamma=gamma,P_tail=tail,log_p_tail=log_tail,valid=True)
    arm=dict(n_families=20,n_resample_units=20,pooled=[row])
    assert interpret(dict(arms=dict(eligible_2copy=arm)),1)==expected


def test_seventeen_commands():
    from phylotracer import Phylo_Tracer as cli
    assert set(cli.COMMAND_HANDLERS)==set(cli.subparsers.choices)==set(cli.DEFAULT_OUTPUT_DIRS)
    assert len(cli.COMMAND_HANDLERS)==17
    assert {c for c in cli.COMMAND_HANDLERS if c.startswith('Hybrid_')}=={'Hybrid_Tracer','Hybrid_Visualizer'}


@pytest.mark.parametrize('extra',[['--hyde','--outgroup_species','O'],['--hyde','--prescreen_only'],['--split_groups','3'],['--copy_support','101'],['--sister_support','-1']])
def test_dependency_and_bounds(tmp_path,extra):
    sp,imap,gf=_dataset(tmp_path)
    p=_run(tmp_path,'Hybrid_Tracer','--input_GF_list',str(gf),'--input_imap',str(imap),'--input_sps_tree',str(sp),
           '--mrca_node','H,B','--target_species','H','--output_dir','out',*extra)
    assert p.returncode==2 and not (tmp_path/'out').exists()


@pytest.mark.parametrize('nwk,mode,cut,expected', [
    ('((((a,h1)91,(b,h2)95)92,o)90,r);','strict_2_genes',80,'usable'),
    ('((((a,h1)41,(b,h2)95)92,o)90,r);','strict_2_genes',0,'low_sister_support'),
    ('((((a,(h1,h3)40)91,(b,h2)95)92,o)90,r);','two_clades',80,'low_copy_support'),
    ('((((a,(h1,h3)90)91,(b,h2)95)92,o)90,r);','two_clades',80,'usable'),
    ('((((a,h1)91,(b,h2)95)31,o)90,r);','strict_2_genes',0,'low_LCA_support'),
    ('(((a,h1,h2)95,o)90,r);','strict_2_genes',0,'polytomy_at_LCA')])
def test_branch_filters(tmp_path,nwk,mode,cut,expected):
    from types import SimpleNamespace
    from phylotracer.hybrid_parents import discover
    tree=tmp_path/'tree';tree.write_text(nwk)
    args=SimpleNamespace(copy_mode=mode,threads=1,outgroup_species='O',hyde=False,sister_support=50,copy_support=cut)
    rows,_,_=discover(args,{'f':str(tree)},dict(a='A',b='B',h1='H',h2='H',h3='H',r='R',o='O'),
                      {'A','B','H'},{'H'},{'A':{'A'},'B':{'B'}},[],{})
    assert rows[0]['status']==expected


def test_hyde_evidence_separates_primary_not_run_and_diagnostics_sensitivity():
    from phylotracer.hybrid_public_tables import build_hyde_evidence

    # 1. Not run: skipped because topology call is zero
    ev_skip = build_hyde_evidence(
        {
            "call": "zero",
            "target_id": "H",
            "hyde_requested": True,
            "hyde_attempted": False,
            "hyde_status": "SKIPPED_ZERO",
            "diagnostics_dir": "diagnostics",
            "threshold_sensitive": False,
        }
    )
    assert ev_skip["primary_direction"]["state"] == "not_run"
    assert ev_skip["primary_direction"]["not_run_reason"] == "skipped_for_topology_call_zero"
    assert ev_skip["sensitivity_diagnostics"]["direction_swap"]["file"] is None
    assert ev_skip["sensitivity_diagnostics"]["threshold_sensitivity"]["file"] == "diagnostics/threshold_sensitivity.tsv"

    # 2. Primary significant + direction swap / batch / outgroup sensitivity in diagnostics/
    ev_sig = build_hyde_evidence(
        {
            "call": "two",
            "target_id": "H",
            "P1": "A",
            "P2": "B",
            "hyde_requested": True,
            "hyde_attempted": True,
            "hyde_status": "EXPLORATORY_REPLICATED_TARGET_H_SIGNAL",
            "split_groups": 5,
            "diagnostics_dir": "diagnostics",
            "threshold_sensitive": True,
            "outgroup_sensitivity": [{"comparison": "O_vs_R", "arm": "eligible_2copy"}],
            "stage2_hyde": {
                "eligible_2copy": {
                    "n_families": 10,
                    "status": "valid",
                    "pooled": [
                        {
                            "direction_role": "target_H",
                            "P1": "A",
                            "P2": "B",
                            "Hybrid": "H",
                            "status": "valid",
                            "valid": True,
                            "Zscore": 7.5,
                            "P_tail": 1e-13,
                            "log_p_tail": -30.0,
                            "Gamma": 0.5,
                        },
                        {
                            "direction_role": "swap_P1_as_H",
                            "P1": "H",
                            "P2": "B",
                            "Hybrid": "A",
                            "status": "invalid_estimate",
                            "valid": False,
                            "Zscore": None,
                            "P_tail": None,
                            "Gamma": None,
                        },
                        {
                            "direction_role": "swap_P2_as_H",
                            "P1": "A",
                            "P2": "H",
                            "Hybrid": "B",
                            "status": "invalid_estimate",
                            "valid": False,
                            "Zscore": None,
                            "P_tail": None,
                            "Gamma": None,
                        },
                    ],
                    "batch_summary": [
                        {"Hybrid": "H", "groups": 5, "nominal_groups": 5, "p_adjusted": 0.004},
                    ],
                }
            },
        }
    )
    assert ev_sig["primary_direction"]["state"] == "significant"
    assert ev_sig["primary_direction"]["replicated_across_batches"] is True
    assert ev_sig["primary_direction"]["Zscore"] == 7.5
    sens = ev_sig["sensitivity_diagnostics"]
    assert sens["direction_swap"]["file"] == "diagnostics/hyde_stage2_results.tsv"
    assert [r["direction_role"] for r in sens["direction_swap"]["results"]] == ["swap_P1_as_H", "swap_P2_as_H"]
    assert sens["batch_replication"]["file"] == "diagnostics/stage2_batch_summary.tsv"
    assert sens["outgroup_sensitivity"]["file"] == "diagnostics/outgroup_sensitivity.tsv"
    assert sens["outgroup_sensitivity"]["n_comparisons"] == 1
    assert sens["threshold_sensitivity"]["threshold_sensitive"] is True

    # 3. Primary valid but not significant
    ev_ns = build_hyde_evidence(
        {
            "call": "two",
            "target_id": "H",
            "hyde_requested": True,
            "hyde_attempted": True,
            "hyde_status": "TARGET_H_VALID_NOT_SIGNIFICANT",
            "diagnostics_dir": "diagnostics",
            "stage2_hyde": {
                "eligible_2copy": {
                    "pooled": [
                        {
                            "direction_role": "target_H",
                            "P1": "A",
                            "P2": "B",
                            "Hybrid": "H",
                            "status": "valid",
                            "valid": True,
                            "Zscore": 0.5,
                            "P_tail": 0.31,
                            "log_p_tail": -1.17,
                            "Gamma": 0.5,
                        }
                    ],
                    "batch_summary": [],
                }
            },
        }
    )
    assert ev_ns["primary_direction"]["state"] == "not_significant"
    assert ev_ns["primary_direction"]["replicated_across_batches"] is None
