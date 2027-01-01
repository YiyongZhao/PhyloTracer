"""Unit and end-to-end tests for P0-2B HyDe public outputs and diagnostics directory."""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import pytest

from phylotracer import Phylo_Tracer as pt
from phylotracer import hybrid_parents as hpar
from phylotracer import hybrid_prescreen as hp
from phylotracer import read_phylo_tree
from phylotracer.Hybrid_Visualizer import parse_hyde_out, resolve_hyde_out_path
from phylotracer.input_checks import EXIT_INPUT_ERROR, InputError


def _read_tsv(path: Path):
    with path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        return list(reader.fieldnames or []), list(reader)


def _make_hyde_row(**overrides) -> dict:
    base = {
        "arm": "eligible_2copy",
        "scope": "pooled",
        "n_families": 6,
        "unique_original_positions": 240,
        "shared_original_positions": 240,
        "Outgroup": "O",
        "P1": "A",
        "Hybrid": "B",
        "P2": "C",
        "direction_role": "target_H",
        "sites": 480,
        "variable_sites": 120,
        "informative_22_sites": 120,
        "status": hp.STATUS_VALID,
        "valid": True,
        "Zscore": 4.2,
        "Pvalue": 1.33e-5,
        "Gamma": 0.45,
        "P_tail": 1.33e-5,
        "log_p_tail": math.log(1.33e-5),
    }
    base.update(overrides)
    return base


def _write_synthetic_hyde_dataset(
    base: Path,
    *,
    sp_newick: str = "(O2,(O,(A,(B,C))));",
    multi_clade: bool = False,
) -> dict[str, Path]:
    base.mkdir(parents=True, exist_ok=True)
    sp_path = base / "sptree.nwk"
    sp_path.write_text(sp_newick + "\n", encoding="utf-8")

    trees_dir = base / "trees"
    aln_dir = base / "alignments"
    trees_dir.mkdir(exist_ok=True)
    aln_dir.mkdir(exist_ok=True)

    imap_rows = []
    gf_lines = []
    seq_lines = []

    for i in range(1, 7):
        og = f"OG{i:02d}"
        tp = trees_dir / f"{og}.nwk"
        fp = aln_dir / f"{og}.fa"
        if not multi_clade:
            tp.write_text(f"(O2_{i},(O_{i},((A_{i},B1_{i})95,(C_{i},B2_{i})92)96)98)99;\n", encoding="utf-8")
            imap_rows.extend([
                (f"O2_{i}", "O2"),
                (f"O_{i}", "O"),
                (f"A_{i}", "A"),
                (f"B1_{i}", "B"),
                (f"C_{i}", "C"),
                (f"B2_{i}", "B"),
            ])
            seqs = {
                f"O2_{i}": "A" * 60 + "C" * 60,
                f"O_{i}": "A" * 60 + "C" * 60,
                f"A_{i}": "A" * 60 + "G" * 60,
                f"B1_{i}": "T" * 60 + "G" * 60,
                f"B2_{i}": "T" * 60 + "C" * 60,
                f"C_{i}": "T" * 60 + "C" * 60,
            }
        else:
            tp.write_text(
                f"(O_{i},(((A1_{i},A2_{i})95,(B1a_{i},B2a_{i})95)96,((C1_{i},C2_{i})95,(B1b_{i},B2b_{i})95)96)98)99;\n",
                encoding="utf-8",
            )
            imap_rows.extend([
                (f"O_{i}", "O"),
                (f"A1_{i}", "A1"), (f"A2_{i}", "A2"),
                (f"B1a_{i}", "B1"), (f"B2a_{i}", "B2"),
                (f"B1b_{i}", "B1"), (f"B2b_{i}", "B2"),
                (f"C1_{i}", "C1"), (f"C2_{i}", "C2"),
            ])
            seqs = {
                f"O_{i}": "A" * 60 + "C" * 60,
                f"A1_{i}": "A" * 60 + "G" * 60,
                f"A2_{i}": "A" * 60 + "G" * 60,
                f"B1a_{i}": "T" * 60 + "G" * 60,
                f"B2a_{i}": "T" * 60 + "G" * 60,
                f"B1b_{i}": "T" * 60 + "C" * 60,
                f"B2b_{i}": "T" * 60 + "C" * 60,
                f"C1_{i}": "T" * 60 + "C" * 60,
                f"C2_{i}": "T" * 60 + "C" * 60,
            }
        fp.write_text("".join(f">{gid}\n{seq}\n" for gid, seq in seqs.items()), encoding="utf-8")
        gf_lines.append(f"{og}\t{tp}\n")
        seq_lines.append(f"{og}\t{fp}\n")

    imap_path = base / "gene2sps.imap"
    imap_path.write_text("".join(f"{g}\t{sp}\n" for g, sp in imap_rows), encoding="utf-8")
    gf_path = base / "gf.txt"
    gf_path.write_text("".join(gf_lines), encoding="utf-8")
    seq_path = base / "seq.txt"
    seq_path.write_text("".join(seq_lines), encoding="utf-8")
    paths = {"sptree": sp_path, "imap": imap_path, "gf": gf_path, "seq": seq_path}
    if multi_clade:
        lm_path = base / "lineage_map.tsv"
        lm_path.write_text(
            "A1\tCladeA\nA2\tCladeA\nC1\tCladeC\nC2\tCladeC\n",
            encoding="utf-8",
        )
        paths["lineage_map"] = lm_path
    return paths


def _run_cli(argv: list[str]) -> int:
    args = pt._parser.parse_args(argv)
    return pt.run_command(args, pt.COMMAND_HANDLERS[args.command])


def test_select_primary_hyde_rows_excludes_swaps_batches_and_diagnostic_arms():
    """Only primary pooled eligible_2copy target_H rows belong in hyde_out.txt."""
    rows = [
        _make_hyde_row(arm="eligible_2copy", scope="pooled", direction_role="target_H"),
        _make_hyde_row(arm="eligible_2copy", scope="pooled", direction_role="swap_P1_as_H", P1="B", Hybrid="A", P2="C"),
        _make_hyde_row(arm="eligible_2copy", scope="pooled", direction_role="swap_P2_as_H", P1="A", Hybrid="C", P2="B"),
        _make_hyde_row(arm="eligible_2copy", scope="batch_1", direction_role="target_H"),
        _make_hyde_row(arm="eligible_2copy", scope="batch_2", direction_role="target_H"),
        _make_hyde_row(arm="external_sisters", scope="pooled", direction_role="target_H"),
        _make_hyde_row(arm="T1_only_diagnostic", scope="pooled", direction_role="target_H"),
    ]
    primary = hp.select_primary_hyde_rows(rows)
    assert len(primary) == 1
    assert primary[0]["arm"] == "eligible_2copy"
    assert primary[0]["scope"] == "pooled"
    assert primary[0]["direction_role"] == "target_H"
    assert primary[0]["Hybrid"] == "B"


def test_filter_primary_hyde_rows_strict_criteria_and_no_swaps():
    """Filtered HyDe rows require primary pooled eligible_2copy target_H + strict statistical bounds."""
    good = _make_hyde_row()
    sig_swap = _make_hyde_row(direction_role="swap_P1_as_H", P1="B", Hybrid="A", P2="C")
    sig_batch = _make_hyde_row(scope="batch_1")
    sig_diag = _make_hyde_row(arm="T1_only_diagnostic")
    bad_invalid = _make_hyde_row(valid=False)
    bad_z_zero = _make_hyde_row(Zscore=0.0)
    bad_z_neg = _make_hyde_row(Zscore=-2.5)
    bad_z_sentinel = _make_hyde_row(Zscore=99999.9)
    bad_gamma_zero = _make_hyde_row(Gamma=0.0)
    bad_gamma_one = _make_hyde_row(Gamma=1.0)
    bad_gamma_neg = _make_hyde_row(Gamma=-0.1)
    bad_ptail_high = _make_hyde_row(P_tail=0.05)
    bad_ptail_none = _make_hyde_row(P_tail=None)
    bad_nan = _make_hyde_row(Zscore=float("nan"))

    all_rows = [
        good,
        sig_swap,
        sig_batch,
        sig_diag,
        bad_invalid,
        bad_z_zero,
        bad_z_neg,
        bad_z_sentinel,
        bad_gamma_zero,
        bad_gamma_one,
        bad_gamma_neg,
        bad_ptail_high,
        bad_ptail_none,
        bad_nan,
    ]
    filtered = hp.filter_primary_hyde_rows(all_rows)
    assert filtered == [good]


def test_validate_hyde_species_ids_requires_real_leaf_ids_and_raises_input_error():
    """Outgroup, P1, Hybrid, P2 must all be real leaf IDs; internal/fake/missing IDs raise InputError."""
    leaf_ids = {"O", "A", "B", "C"}
    hp.validate_hyde_species_ids([_make_hyde_row()], leaf_ids, "hyde_out.txt")

    for col in ("Outgroup", "P1", "Hybrid", "P2"):
        for bad_val in ("N1", "NOT_IN_TREE", "A+B", "mixed", "NA", "", None):
            row = _make_hyde_row(**{col: bad_val})
            with pytest.raises(InputError, match=col):
                hp.validate_hyde_species_ids([row], leaf_ids, "hyde_out.txt")


def test_write_hyde_public_tables_writes_primary_filtered_empty_header_and_zero_partial_on_error(tmp_path):
    """write_hyde_public_tables writes primary-only hyde_out.txt, filtered table (or header-only), and zero files on error."""
    leaf_ids = {"O", "A", "B", "C"}

    rows_hit = [
        _make_hyde_row(arm="eligible_2copy", scope="pooled", direction_role="target_H"),
        _make_hyde_row(arm="eligible_2copy", scope="pooled", direction_role="swap_P1_as_H", P1="B", Hybrid="A", P2="C"),
        _make_hyde_row(arm="eligible_2copy", scope="batch_1", direction_role="target_H"),
        _make_hyde_row(arm="T1_only_diagnostic", scope="pooled", direction_role="target_H"),
    ]
    out_p = tmp_path / "hit" / "hyde_out.txt"
    flt_p = tmp_path / "hit" / "hyde_out.filtered.txt"
    out_p.parent.mkdir()
    primary, filtered = hp.write_hyde_public_tables(out_p, flt_p, rows_hit, leaf_ids)
    assert len(primary) == 1 and len(filtered) == 1

    out_cols, out_rows = _read_tsv(out_p)
    flt_cols, flt_rows = _read_tsv(flt_p)
    assert out_cols == list(hp.HYDE_NATIVE_FIELDS)
    assert flt_cols == list(hp.HYDE_NATIVE_FIELDS)
    assert len(out_rows) == 1
    assert len(flt_rows) == 1
    for required_col in ("Outgroup", "P1", "Hybrid", "P2", "Zscore", "Pvalue", "Gamma"):
        assert required_col in out_cols
        assert out_rows[0][required_col] != ""
    # Uncomputed site-pattern counts stay NA rather than fabricated zero
    for pat_col in hp.HYDE_SITE_PATTERN_FIELDS:
        assert out_rows[0][pat_col] == "NA"
        assert flt_rows[0][pat_col] == "NA"

    rows_no_hit = [
        _make_hyde_row(Zscore=0.3, Pvalue=0.38, P_tail=0.38, log_p_tail=math.log(0.38)),
        _make_hyde_row(arm="eligible_2copy", scope="pooled", direction_role="swap_P1_as_H", P1="B", Hybrid="A", P2="C"),
    ]
    out_e = tmp_path / "empty" / "hyde_out.txt"
    flt_e = tmp_path / "empty" / "hyde_out.filtered.txt"
    out_e.parent.mkdir()
    primary_e, filtered_e = hp.write_hyde_public_tables(out_e, flt_e, rows_no_hit, leaf_ids)
    assert len(primary_e) == 1 and filtered_e == []
    out_e_cols, out_e_rows = _read_tsv(out_e)
    flt_e_cols, flt_e_rows = _read_tsv(flt_e)
    assert out_e_cols == list(hp.HYDE_NATIVE_FIELDS) and len(out_e_rows) == 1
    assert flt_e_cols == list(hp.HYDE_NATIVE_FIELDS) and flt_e_rows == []

    out_bad = tmp_path / "bad" / "hyde_out.txt"
    flt_bad = tmp_path / "bad" / "hyde_out.filtered.txt"
    out_bad.parent.mkdir()
    with pytest.raises(InputError):
        hp.write_hyde_public_tables(out_bad, flt_bad, [_make_hyde_row(Hybrid="N1")], leaf_ids)
    assert not out_bad.exists()
    assert not flt_bad.exists()


def test_e2e_hyde_outputs_default_diagnostics_keep_diagnostics_and_compat(tmp_path, monkeypatch):
    """End-to-end CLI verification for hyde_out.txt, hyde_out.filtered.txt, diagnostics/, --keep_diagnostics, and default figures/."""
    ds = _write_synthetic_hyde_dataset(tmp_path / "in_hyde")

    def fake_phyde_hit(o, p1, h, p2, o_name, p1_name, h_name, p2_name, min_sites=100):
        ns = int(o.size)
        return [
            {
                "Outgroup": o_name, "P1": p1_name, "Hybrid": h_name, "P2": p2_name,
                "direction_role": "target_H", "sites": ns, "variable_sites": 120,
                "informative_22_sites": 120, "status": hp.STATUS_VALID, "valid": True,
                "Zscore": 4.2, "Pvalue": 1.33e-5, "Gamma": 0.45,
                "P_tail": 1.33e-5, "log_p_tail": math.log(1.33e-5),
            },
            {
                # Swapped direction also significant to prove it is excluded from BOTH hyde_out.txt and hyde_out.filtered.txt
                "Outgroup": o_name, "P1": h_name, "Hybrid": p1_name, "P2": p2_name,
                "direction_role": "swap_P1_as_H", "sites": ns, "variable_sites": 120,
                "informative_22_sites": 120, "status": hp.STATUS_VALID, "valid": True,
                "Zscore": 3.5, "Pvalue": 2.3e-4, "Gamma": 0.42,
                "P_tail": 2.3e-4, "log_p_tail": math.log(2.3e-4),
            },
            {
                "Outgroup": o_name, "P1": p1_name, "Hybrid": p2_name, "P2": h_name,
                "direction_role": "swap_P2_as_H", "sites": ns, "variable_sites": 120,
                "informative_22_sites": 120, "status": hp.STATUS_INVALID_ESTIMATE, "valid": False,
                "Zscore": -1.5, "Pvalue": 0.93, "Gamma": -0.2,
                "P_tail": None, "log_p_tail": None,
            },
        ]

    monkeypatch.setattr(hp, "_run_phyde_arrays", fake_phyde_hit)

    # 1. Default run (no --keep_diagnostics; figures/ written automatically)
    out_default = tmp_path / "out_default"
    rc = _run_cli([
        "Hybrid_Tracer",
        "--input_GF_list", str(ds["gf"]),
        "--input_imap", str(ds["imap"]),
        "--input_sps_tree", str(ds["sptree"]),
        "--mrca_node", "A,C",
        "--target_species", "B",
        "--hyde",
        "--input_Seq_GF_list", str(ds["seq"]),
        "--outgroup_species", "O",
        "--compare_outgroups", "O2",
        "--split_groups", "2",
        "--min_classified", "5",
        "--min_pair", "5",
        "--output_dir", str(out_default),
    ])
    assert rc == 0

    sp_leaves = set(read_phylo_tree(str(ds["sptree"])).get_leaf_names())

    # Public HyDe outputs: primary pooled target_H only, no legacy default output name
    assert (out_default / "hyde_out.txt").exists()
    assert (out_default / "hyde_out.filtered.txt").exists()
    assert not (out_default / "hyde_filtered_out.txt").exists()

    out_cols, out_rows = _read_tsv(out_default / "hyde_out.txt")
    flt_cols, flt_rows = _read_tsv(out_default / "hyde_out.filtered.txt")
    assert out_cols == list(hp.HYDE_NATIVE_FIELDS)
    assert flt_cols == list(hp.HYDE_NATIVE_FIELDS)
    assert len(out_rows) == 1
    assert len(flt_rows) == 1
    assert out_rows[0]["P1"] == "A" and out_rows[0]["Hybrid"] == "B" and out_rows[0]["P2"] == "C"
    assert float(out_rows[0]["Zscore"]) == pytest.approx(4.2)
    assert float(out_rows[0]["Gamma"]) == pytest.approx(0.45)
    assert float(out_rows[0]["Pvalue"]) == pytest.approx(1.33e-5)
    for col in ("Outgroup", "P1", "Hybrid", "P2"):
        assert out_rows[0][col] in sp_leaves
        assert flt_rows[0][col] in sp_leaves

    # Full diagnostics (including swaps, batches, external_sisters, T1_only_diagnostic) live in diagnostics/
    diag = out_default / "diagnostics"
    assert diag.is_dir()
    diag_cols, diag_hyde_rows = _read_tsv(diag / "hyde_stage2_results.tsv")
    assert diag_cols == list(hp.HYDE_RESULT_FIELDS)
    assert len(diag_hyde_rows) > len(out_rows)
    assert any(r["direction_role"] == "swap_P1_as_H" for r in diag_hyde_rows)
    assert any(r["arm"] == "eligible_2copy" and r["scope"] == "pooled" and r["direction_role"] == "target_H" for r in diag_hyde_rows)
    for diag_name in (
        "alignment_qc.tsv",
        "hyde_stage2_results.tsv",
        "hyde_stage2_site_patterns.tsv",
        "stage2_family_assignments.tsv",
        "stage2_batch_summary.tsv",
        "outgroup_sensitivity.tsv",
        "paired_outgroup_genes.tsv",
        "threshold_sensitivity.tsv",
    ):
        assert (diag / diag_name).exists()
        assert not (out_default / diag_name).exists()
    assert not (out_default / "hyde").exists()
    assert (out_default / "figures" / "prescreen_topologies.png").exists()
    assert (out_default / "figures" / "stage2_site_patterns.svg").exists()

    # Infrastructure & decision/results metadata fields
    assert (out_default / "run_info.json").exists()
    assert (out_default / "skipped_trees.tsv").exists()
    decision = json.loads((out_default / "hybrid_decision.json").read_text(encoding="utf-8"))
    assert decision["hyde_out"] == "hyde_out.txt"
    assert decision["hyde_filtered_out"] == "hyde_out.filtered.txt"
    assert decision["diagnostics_dir"] == "diagnostics"
    assert decision["keep_diagnostics"] is False

    res_cols, res_rows = _read_tsv(out_default / "hybrid_results.tsv")
    assert "hyde_out" in res_cols and "hyde_filtered_out" in res_cols and "diagnostics_dir" in res_cols
    assert res_rows[0]["hyde_out"] == "hyde_out.txt"
    assert res_rows[0]["hyde_filtered_out"] == "hyde_out.filtered.txt"
    assert res_rows[0]["diagnostics_dir"] == "diagnostics"

    # Legacy hyde_filtered_out.txt remains readable as explicit compatible input name
    assert resolve_hyde_out_path(str(out_default / "hyde_filtered_out.txt")) == str(out_default / "hyde_out.filtered.txt")
    assert len(parse_hyde_out(str(out_default / "hyde_filtered_out.txt"))) == 1

    # 2. --keep_diagnostics preserves legacy paths AND writes PNG+SVG in figures/ by default
    out_keep = tmp_path / "out_keep_viz"
    rc_keep = _run_cli([
        "Hybrid_Tracer",
        "--input_GF_list", str(ds["gf"]),
        "--input_imap", str(ds["imap"]),
        "--input_sps_tree", str(ds["sptree"]),
        "--mrca_node", "A,C",
        "--target_species", "B",
        "--hyde",
        "--input_Seq_GF_list", str(ds["seq"]),
        "--outgroup_species", "O",
        "--compare_outgroups", "O2",
        "--split_groups", "2",
        "--min_classified", "5",
        "--min_pair", "5",
        "--keep_diagnostics",
        "--output_dir", str(out_keep),
    ])
    assert rc_keep == 0
    assert (out_keep / "diagnostics" / "alignment_qc.tsv").exists()
    assert (out_keep / "threshold_sensitivity.tsv").exists()
    assert (out_keep / "hyde" / "alignment_qc.tsv").exists()
    assert (out_keep / "hyde" / "hyde_stage2_results.tsv").exists()
    assert (out_keep / "hyde" / "outgroup_sensitivity.tsv").exists()
    assert (out_keep / "hyde" / "paired_outgroup_genes.tsv").exists()
    assert (out_keep / "figures" / "prescreen_topologies.png").exists()
    assert (out_keep / "figures" / "prescreen_topologies.svg").exists()
    assert (out_keep / "figures" / "stage2_site_patterns.png").exists()
    assert (out_keep / "figures" / "stage2_site_patterns.svg").exists()
    assert not list((out_keep / "figures").glob("*.pdf"))

    # 3. Empty hit -> hyde_out.txt retains raw primary pooled row; hyde_out.filtered.txt retains header only
    def fake_phyde_no_hit(o, p1, h, p2, o_name, p1_name, h_name, p2_name, min_sites=100):
        ns = int(o.size)
        return [
            {
                "Outgroup": o_name, "P1": a, "Hybrid": hyb, "P2": b,
                "direction_role": role, "sites": ns, "variable_sites": 120,
                "informative_22_sites": 120, "status": hp.STATUS_VALID, "valid": True,
                "Zscore": 0.2, "Pvalue": 0.42, "Gamma": 0.5,
                "P_tail": 0.42, "log_p_tail": math.log(0.42),
            }
            for a, hyb, b, role in (
                (p1_name, h_name, p2_name, "target_H"),
                (h_name, p1_name, p2_name, "swap_P1_as_H"),
                (p1_name, p2_name, h_name, "swap_P2_as_H"),
            )
        ]

    monkeypatch.setattr(hp, "_run_phyde_arrays", fake_phyde_no_hit)
    out_empty = tmp_path / "out_empty"
    assert _run_cli([
        "Hybrid_Tracer",
        "--input_GF_list", str(ds["gf"]),
        "--input_imap", str(ds["imap"]),
        "--input_sps_tree", str(ds["sptree"]),
        "--mrca_node", "A,C",
        "--target_species", "B",
        "--hyde",
        "--input_Seq_GF_list", str(ds["seq"]),
        "--outgroup_species", "O",
        "--min_classified", "5",
        "--min_pair", "5",
        "--output_dir", str(out_empty),
    ]) == 0
    raw_cols, raw_rows = _read_tsv(out_empty / "hyde_out.txt")
    empty_cols, empty_rows = _read_tsv(out_empty / "hyde_out.filtered.txt")
    assert raw_cols == list(hp.HYDE_NATIVE_FIELDS) and len(raw_rows) == 1
    assert empty_cols == list(hp.HYDE_NATIVE_FIELDS) and empty_rows == []


def test_e2e_hyde_rejects_non_leaf_clade_ids_with_input_error_and_no_partial_hyde_files(tmp_path):
    """Multi-species clade (internal node ID) with --hyde must fail with InputError and write no HyDe files."""
    ds = _write_synthetic_hyde_dataset(
        tmp_path / "in_clade",
        sp_newick="(O,((A1,A2),((B1,B2),(C1,C2))));",
        multi_clade=True,
    )
    out_bad = tmp_path / "out_bad_clade"
    rc = _run_cli([
        "Hybrid_Tracer",
        "--input_GF_list", str(ds["gf"]),
        "--input_imap", str(ds["imap"]),
        "--input_sps_tree", str(ds["sptree"]),
        "--mrca_node", "A1,C2",
        "--target_species", "B1,B2",
        "--copy_mode", "two_clades",
        "--lineage_map", str(ds["lineage_map"]),
        "--hyde",
        "--input_Seq_GF_list", str(ds["seq"]),
        "--outgroup_species", "O",
        "--min_classified", "5",
        "--min_pair", "5",
        "--output_dir", str(out_bad),
    ])
    assert rc == EXIT_INPUT_ERROR
    assert not (out_bad / "hyde_out.txt").exists()
    assert not (out_bad / "hyde_out.filtered.txt").exists()
    assert not (out_bad / "diagnostics").exists()


def test_mirror_legacy_diagnostics_preserves_existing_directory_contents(tmp_path, monkeypatch):
    """mirror_legacy_diagnostics copies diagnostic files without deleting user files in existing directories."""
    monkeypatch.chdir(tmp_path)
    diag = tmp_path / "diagnostics"
    diag.mkdir()
    (diag / "threshold_sensitivity.tsv").write_text("a\n1\n", encoding="utf-8")
    (diag / "alignment_qc.tsv").write_text("b\n2\n", encoding="utf-8")

    hyde_dir = tmp_path / "hyde"
    hyde_dir.mkdir()
    user_marker = hyde_dir / "user_existing_file.txt"
    user_marker.write_text("keep me\n", encoding="utf-8")

    hpar.mirror_legacy_diagnostics(diag, hyde_attempted=True)
    assert user_marker.read_text(encoding="utf-8") == "keep me\n"
    assert (tmp_path / "threshold_sensitivity.tsv").exists()
    assert (hyde_dir / "alignment_qc.tsv").exists()


def test_real_phyde_site_patterns_passthrough_and_no_fabrication_when_skipped(tmp_path):
    """Real phyde runs preserve all 15 site-pattern counts; skipped runs write NA and never fabricate zeros."""
    import numpy as np

    # 1. Real phyde run through _run_phyde_arrays -> verify 15 site-pattern columns match real counts
    o = np.frombuffer(b"A" * 100 + b"C" * 100 + b"G" * 50 + b"T" * 50, dtype=np.uint8)
    p1 = np.frombuffer(b"A" * 100 + b"G" * 100 + b"G" * 50 + b"T" * 50, dtype=np.uint8)
    h = np.frombuffer(b"T" * 100 + b"G" * 50 + b"C" * 50 + b"G" * 50 + b"T" * 50, dtype=np.uint8)
    p2 = np.frombuffer(b"T" * 100 + b"C" * 100 + b"G" * 50 + b"T" * 50, dtype=np.uint8)
    res_rows = hp._run_phyde_arrays(o, p1, h, p2, "O", "A", "B", "C")
    target = next(r for r in res_rows if r["direction_role"] == "target_H")
    assert target["valid"] is True
    for col in hp.HYDE_SITE_PATTERN_FIELDS:
        assert isinstance(target[col], float) and math.isfinite(target[col])
    assert target["AAAA"] == pytest.approx(100.0)
    assert sum(target[col] for col in hp.HYDE_SITE_PATTERN_FIELDS) == pytest.approx(float(o.size))

    # Write native public tables and verify exact 22-column format matches example_data/16_Hybrid_Visualizer/hyde_out.txt
    example_header = (
        Path(__file__).resolve().parents[1]
        / "example_data"
        / "16_Hybrid_Visualizer"
        / "hyde_out.txt"
    ).read_text(encoding="utf-8").splitlines()[0].split("\t")
    assert list(hp.HYDE_NATIVE_FIELDS) == example_header

    stage_row = {
        "arm": "eligible_2copy",
        "scope": "pooled",
        "n_families": 1,
        "unique_original_positions": int(o.size),
        "shared_original_positions": 0,
        **target,
    }
    out_p = tmp_path / "hyde_out.txt"
    flt_p = tmp_path / "hyde_out.filtered.txt"
    hp.write_hyde_public_tables(out_p, flt_p, [stage_row], {"O", "A", "B", "C"})
    cols, rows = _read_tsv(out_p)
    assert cols == example_header
    assert len(rows) == 1
    assert float(rows[0]["AAAA"]) == pytest.approx(100.0)
    parsed = parse_hyde_out(str(flt_p))
    assert len(parsed) == 1 and parsed[0][:3] == ["A", "B", "C"]

    # 2. Skipped phyde (insufficient sites or no informative 2:2 sites) -> site-pattern fields stay None -> NA
    short = np.frombuffer(b"ACGT" * 5, dtype=np.uint8)
    skipped_short = hp._run_phyde_arrays(short, short, short, short, "O", "A", "B", "C")
    for r in skipped_short:
        assert r["status"] == hp.STATUS_INSUFFICIENT_SITES
        for col in hp.HYDE_SITE_PATTERN_FIELDS:
            assert r[col] is None

    const = np.frombuffer(b"A" * 120, dtype=np.uint8)
    skipped_const = hp._run_phyde_arrays(const, const, const, const, "O", "A", "B", "C")
    for r in skipped_const:
        assert r["status"] == hp.STATUS_NO_INFORMATIVE_SITES
        for col in hp.HYDE_SITE_PATTERN_FIELDS:
            assert r[col] is None

    # 3. Underflowed Pvalue==0.0 recovers high-precision P_tail in native hyde_out.txt / hyde_out.filtered.txt
    underflow_row = _make_hyde_row(
        Zscore=8.5,
        Pvalue=0.0,
        P_tail=9.479534822e-18,
        log_p_tail=math.log(9.479534822e-18),
        AAAA=150.0,
    )
    out_u = tmp_path / "underflow_out.txt"
    flt_u = tmp_path / "underflow_flt.txt"
    hp.write_hyde_public_tables(out_u, flt_u, [underflow_row], {"O", "A", "B", "C"})
    _, u_rows = _read_tsv(flt_u)
    assert len(u_rows) == 1
    assert float(u_rows[0]["Pvalue"]) == pytest.approx(9.479534822e-18)
    assert float(u_rows[0]["AAAA"]) == pytest.approx(150.0)
    assert u_rows[0]["AAAB"] == "NA"
