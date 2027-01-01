"""Synthetic contract tests for Hybrid_Tracer P0-2 public outputs and diagnostics."""
from __future__ import annotations

import csv
import json
import math
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path

import pytest

from phylotracer import Phylo_Tracer as pt
from phylotracer import Hybrid_Visualizer as hv
from phylotracer import read_phylo_tree
from phylotracer import hybrid_parents as hpar
from phylotracer import hybrid_prescreen as hp
from phylotracer.figure_io import validate_png_file, validate_svg_file
from phylotracer.hybrid_prescreen_viz import plot_prescreen_summary
from phylotracer.Hybrid_Visualizer import parse_hyde_out, resolve_hyde_out_path
from phylotracer.input_checks import InputError, RunError

from _cov_helpers import needs_qt


def _read_tsv(path: Path):
    with path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        return list(reader.fieldnames or []), list(reader)


def _read_kv(path: Path) -> dict[str, str]:
    out = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        key, value = line.split("\t", 1)
        out[key] = value
    return out


def _write_synthetic_dataset(
    base: Path,
    *,
    sp_newick: str,
    tree_specs: list[tuple[str, str]],
    imap_rows: list[tuple[str, str]],
    fasta_by_og: dict[str, dict[str, str]] | None = None,
    lineage_map_rows: list[tuple[str, str]] | None = None,
) -> dict[str, Path]:
    base.mkdir(parents=True, exist_ok=True)
    sp_path = base / "sptree.nwk"
    sp_path.write_text(sp_newick + "\n", encoding="utf-8")

    imap_path = base / "gene2sps.imap"
    imap_path.write_text(
        "".join(f"{g}\t{sp}\n" for g, sp in imap_rows),
        encoding="utf-8",
    )

    trees_dir = base / "trees"
    trees_dir.mkdir(exist_ok=True)
    gf_lines = []
    for og, nwk in tree_specs:
        tp = trees_dir / f"{og}.nwk"
        tp.write_text(nwk + "\n", encoding="utf-8")
        gf_lines.append(f"{og}\t{tp}\n")
    gf_path = base / "gf.txt"
    gf_path.write_text("".join(gf_lines), encoding="utf-8")

    paths = {"sptree": sp_path, "imap": imap_path, "gf": gf_path}

    if fasta_by_og is not None:
        aln_dir = base / "alignments"
        aln_dir.mkdir(exist_ok=True)
        seq_lines = []
        for og, seqs in fasta_by_og.items():
            fp = aln_dir / f"{og}.fa"
            fp.write_text(
                "".join(f">{gid}\n{seq}\n" for gid, seq in seqs.items()),
                encoding="utf-8",
            )
            seq_lines.append(f"{og}\t{fp}\n")
        seq_path = base / "seq.txt"
        seq_path.write_text("".join(seq_lines), encoding="utf-8")
        paths["seq"] = seq_path

    if lineage_map_rows is not None:
        lm_path = base / "lineage_map.tsv"
        lm_path.write_text(
            "".join(f"{sp}\t{lbl}\n" for sp, lbl in lineage_map_rows),
            encoding="utf-8",
        )
        paths["lineage_map"] = lm_path

    return paths


def _run_cli(argv: list[str]) -> int:
    args = pt._parser.parse_args(argv)
    return pt.run_command(args, pt.COMMAND_HANDLERS[args.command])


def test_public_outputs_schema_real_ids_count_backcalc_and_default_diagnostics(tmp_path):
    """Verify default public tables, exact count back-calculation, real IDs, and diagnostics/ isolation."""
    # Species tree: (O, (A, (B, C)))
    sp_nwk = "(O,(A,(B,C)));"
    tree_specs = []
    imap_rows = []

    # 5 clean T1 families (OG01..OG05)
    for i in range(1, 6):
        og = f"OG{i:02d}"
        tree_specs.append((og, f"(O_{i},((A_{i},B1_{i})95,(C_{i},B2_{i})92)96)99;"))
        imap_rows.extend([(f"O_{i}", "O"), (f"A_{i}", "A"), (f"B1_{i}", "B"), (f"C_{i}", "C"), (f"B2_{i}", "B")])

    # OG06: multi-unit OG containing TWO T1 units (separated by outgroup O so maximal_pure_clades finds 2 units)
    tree_specs.append(
        (
            "OG06",
            "((O_6a,((A_6a,B1_6a)94,(C_6a,B2_6a)93)96)98,(O_6b,((A_6b,B1_6b)91,(C_6b,B2_6b)90)95)97)99;",
        )
    )
    imap_rows.extend(
        [
            ("O_6a", "O"), ("O_6b", "O"),
            ("A_6a", "A"), ("B1_6a", "B"), ("C_6a", "C"), ("B2_6a", "B"),
            ("A_6b", "A"), ("B1_6b", "B"), ("C_6b", "C"), ("B2_6b", "B"),
        ]
    )

    # OG07: T2 family (inner sister A, outer sister -> status=outer, species=NA)
    tree_specs.append(("OG07", "(O_7,((A_7,B1_7)95,B2_7)96)99;"))
    imap_rows.extend([("O_7", "O"), ("A_7", "A"), ("B1_7", "B"), ("B2_7", "B")])

    # OG08: T6 family (inner sister mixed {A,C} -> status=mixed, species=NA; outer -> status=outer, species=NA)
    tree_specs.append(("OG08", "(O_8,(((A_8,C_8)95,B1_8)95,B2_8)96)99;"))
    imap_rows.extend([("O_8", "O"), ("A_8", "A"), ("C_8", "C"), ("B1_8", "B"), ("B2_8", "B")])

    # OG09: T4 direct sister (direct_target -> sister1=B, sister2=B)
    tree_specs.append(("OG09", "(O_9,(A_9,(B1_9,B2_9)95)96)99;"))
    imap_rows.extend([("O_9", "O"), ("A_9", "A"), ("B1_9", "B"), ("B2_9", "B")])

    # OG10: Multi_gene_H_clade (excluded from voting, retained in per_unit_topologies.tsv for full traceability)
    tree_specs.append(("OG10", "(O_10,(A_10,((B1_10,B2_10)95,B3_10)95)96)99;"))
    imap_rows.extend([("O_10", "O"), ("A_10", "A"), ("B1_10", "B"), ("B2_10", "B"), ("B3_10", "B")])

    ds = _write_synthetic_dataset(tmp_path / "in", sp_newick=sp_nwk, tree_specs=tree_specs, imap_rows=imap_rows)
    out_dir = tmp_path / "out_default"
    rc = _run_cli(
        [
            "Hybrid_Tracer",
            "--input_GF_list", str(ds["gf"]),
            "--input_imap", str(ds["imap"]),
            "--input_sps_tree", str(ds["sptree"]),
            "--mrca_node", "A,C",
            "--target_species", "B",
            "--min_classified", "5",
            "--min_pair", "5",
            "--output_dir", str(out_dir),
        ]
    )
    assert rc == 0

    # Retained core infrastructure files
    assert (out_dir / "numed_sptree.nwk").exists()
    assert (out_dir / "run_info.json").exists()
    assert (out_dir / "skipped_trees.tsv").exists()
    run_info_data = json.loads((out_dir / "run_info.json").read_text(encoding="utf-8"))
    assert run_info_data["exit_code"] == 0

    # Load real species-tree IDs from numed_sptree.nwk
    numed_tree = read_phylo_tree(str(out_dir / "numed_sptree.nwk"))
    valid_ids = hpar.valid_species_tree_ids(numed_tree)
    forbidden_tokens = {"mixed", "outer", "unresolved", "none", "polytomy", "H"}

    # 1. per_unit_topologies.tsv: unique headers, full unit traceability, real species IDs only
    pu_cols, pu_rows = _read_tsv(out_dir / "per_unit_topologies.tsv")
    assert len(pu_cols) == len(set(pu_cols)), f"Duplicate headers found: {pu_cols}"
    assert "sister1_status" in pu_cols and "sister2_status" in pu_cols
    assert len(pu_rows) == 11  # 5 + 2 (OG06) + 1 + 1 + 1 + 1
    assert any(r["og_id"] == "OG10" and r["topo_class"] == "Multi_gene_H_clade" for r in pu_rows)
    for r in pu_rows:
        for col in ("sister1", "sister2"):
            val = r[col]
            assert val not in forbidden_tokens
            if val != "NA":
                assert val in valid_ids
    og07 = next(r for r in pu_rows if r["og_id"] == "OG07")
    assert og07["sister1"] == "A" and og07["sister1_status"] == "resolved"
    assert og07["sister2"] == "NA" and og07["sister2_status"] == "outer"
    og08 = next(r for r in pu_rows if r["og_id"] == "OG08")
    assert og08["sister1"] == "NA" and og08["sister1_status"] == "mixed"
    assert og08["sister2"] == "NA" and og08["sister2_status"] == "outer"
    og09 = next(r for r in pu_rows if r["og_id"] == "OG09")
    assert og09["sister1"] == "B" and og09["sister2"] == "B"
    assert og09["sister1_status"] == "direct_target" and og09["sister2_status"] == "direct_target"

    # 2. topo_summary.tsv: exact columns and exact count back-calculation from per_unit_topologies.tsv
    ts_cols, ts_rows = _read_tsv(out_dir / "topo_summary.tsv")
    assert ts_cols == list(hpar.TOPO_SUMMARY_FIELDS)
    assert ts_cols[1] == "topology_structure"
    expected_units = Counter(r["topo_class"] for r in pu_rows)
    expected_ogs = defaultdict(set)
    expected_rep = Counter()
    for r in pu_rows:
        expected_ogs[r["topo_class"]].add(r["og_id"])
        if r["family_vote"] == "True":
            expected_rep[r["topo_class"]] += 1
    for r in ts_rows:
        topo = r["topology"]
        assert r["topology_structure"].strip(), f"Empty topology_structure for {topo}"
        assert int(r["gd_count"]) == expected_units[topo]
        assert int(r["total_gds"]) == len(pu_rows)
        assert int(r["og_count"]) == len(expected_ogs[topo])
        assert int(r["representative_ogs"]) == expected_rep[topo]
        assert r["status"]
    assert sum(int(r["gd_count"]) for r in ts_rows) == len(pu_rows)
    t1_row = next(r for r in ts_rows if r["topology"] == "T1")
    assert t1_row["topology_structure"]
    assert int(t1_row["gd_count"]) == 7
    assert int(t1_row["og_count"]) == 6
    assert int(t1_row["representative_ogs"]) == 6

    # 3. sister_pair_matrix.tsv: unified 20-column table (original 9 columns preserved first) with exact counts
    expected_spm_fields = [
        "row_kind",
        "sister_a",
        "sister_b",
        "count",
        "lineage",
        "observable_ogs",
        "supporting_ogs",
        "support_fraction",
        "selected",
        "members",
        "single_ogs",
        "t1_count",
        "t4_count",
        "other_both_p1_count",
        "other_both_p2_count",
        "other_complex_count",
        "other_topo_count",
        "paired_representative_ogs",
        "unpaired_representative_ogs",
        "total_representative_ogs",
    ]
    spm_cols, spm_rows = _read_tsv(out_dir / "sister_pair_matrix.tsv")
    assert spm_cols == expected_spm_fields
    assert spm_cols[:9] == expected_spm_fields[:9]
    assert spm_cols == list(hpar.SISTER_PAIR_MATRIX_FIELDS)
    pair_rows = [r for r in spm_rows if r["row_kind"] == "pair"]
    cand_rows = [r for r in spm_rows if r["row_kind"] == "candidate"]
    assert pair_rows and cand_rows
    for r in pair_rows:
        assert r["sister_a"] in valid_ids and r["sister_a"] not in forbidden_tokens
        assert r["sister_b"] in valid_ids and r["sister_b"] not in forbidden_tokens
        assert int(r["count"]) > 0
        assert r["lineage"] == "NA"
        assert r["members"] == "NA" and r["single_ogs"] == "NA"
        assert (
            int(r["t1_count"])
            + int(r["t4_count"])
            + int(r["other_both_p1_count"])
            + int(r["other_both_p2_count"])
            + int(r["other_complex_count"])
            + int(r["other_topo_count"])
            == int(r["count"])
        )
    for r in cand_rows:
        assert r["lineage"] in valid_ids and r["lineage"] not in forbidden_tokens
        assert r["sister_a"] == "NA"
        assert r["sister_b"] == "NA"
        assert r["count"] == "NA"
        assert r["members"] == r["lineage"]
        assert int(r["single_ogs"]) >= 0
    ac_pair = next(r for r in pair_rows if {r["sister_a"], r["sister_b"]} == {"A", "C"})
    assert int(ac_pair["count"]) == 6 and int(ac_pair["t1_count"]) == 6
    bb_pair = next(r for r in pair_rows if (r["sister_a"], r["sister_b"]) == ("B", "B"))
    assert int(bb_pair["count"]) == 1 and int(bb_pair["t4_count"]) == 1
    assert int(ac_pair["paired_representative_ogs"]) == 7
    assert int(ac_pair["unpaired_representative_ogs"]) == 2
    assert int(ac_pair["total_representative_ogs"]) == 9
    cand_a = next(r for r in cand_rows if r["lineage"] == "A")
    assert int(cand_a["supporting_ogs"]) == 7  # 6 T1 + 1 T2
    assert int(cand_a["single_ogs"]) == 1
    assert cand_a["selected"] == "True"

    # 4. Polyploid_type.txt: sufficient evidence -> ALLOPOLYPLOIDY_TWO_EXTANT_PARENTS
    pt_kv = _read_kv(out_dir / "Polyploid_type.txt")
    assert pt_kv["polyploid_type"] == hpar.POLYPLOID_TWO_PARENTS
    assert pt_kv["target"] == "B"
    assert pt_kv["mrca_node"] in valid_ids
    assert {pt_kv["P1"], pt_kv["P2"]} == {"A", "C"}

    # 5. gd.gene_pairs.txt: strict 9-column header, real sister IDs, exact row count = usable two-copy units
    gp_cols, gp_rows = _read_tsv(out_dir / "gd.gene_pairs.txt")
    assert gp_cols == [
        "tree_ID",
        "gd_id",
        "TopologyID",
        "targetGene1",
        "Gene1_sister",
        "sister1_support",
        "targetGene2",
        "Gene2_sister",
        "sister2_support",
    ]
    usable_pu = [r for r in pu_rows if r["status"] == "usable"]
    assert len(gp_rows) == len(usable_pu)
    for r in gp_rows:
        for col in ("Gene1_sister", "Gene2_sister"):
            assert r[col] != "NA"
            assert r[col] not in forbidden_tokens
            assert r[col] in valid_ids
    # Ensure no Chinese characters in public output files
    for pub_name in ("topo_summary.tsv", "sister_pair_matrix.tsv", "Polyploid_type.txt", "per_unit_topologies.tsv", "gd.gene_pairs.txt"):
        text = (out_dir / pub_name).read_text(encoding="utf-8")
        assert not any("\u4e00" <= ch <= "\u9fff" for ch in text), f"Chinese character found in {pub_name}"

    # 6. Default diagnostics/ directory holds diagnostic tables and main dir is clean
    diag_dir = out_dir / "diagnostics"
    assert diag_dir.is_dir()
    for diag_name in (
        "threshold_sensitivity.tsv",
        "family_qc.tsv",
        "copy_classification.tsv",
        "parent_candidates.tsv",
        "parent_pairs.tsv",
    ):
        assert (diag_dir / diag_name).exists()
        assert not (out_dir / diag_name).exists()
    assert not (out_dir / "hyde").exists()
    assert not (out_dir / "hyde_out.txt").exists()
    assert not (out_dir / "hyde_out.filtered.txt").exists()
    assert (out_dir / "figures" / "prescreen_topologies.png").exists()
    assert (out_dir / "figures" / "sister_pair_counts.svg").exists()

    # 7. --keep_diagnostics mirrors legacy diagnostic files without altering public main tables
    out_keep = tmp_path / "out_keep"
    rc_keep = _run_cli(
        [
            "Hybrid_Tracer",
            "--input_GF_list", str(ds["gf"]),
            "--input_imap", str(ds["imap"]),
            "--input_sps_tree", str(ds["sptree"]),
            "--mrca_node", "A,C",
            "--target_species", "B",
            "--min_classified", "5",
            "--min_pair", "5",
            "--keep_diagnostics",
            "--output_dir", str(out_keep),
        ]
    )
    assert rc_keep == 0
    assert (out_keep / "diagnostics" / "threshold_sensitivity.tsv").exists()
    assert (out_keep / "threshold_sensitivity.tsv").exists()
    assert (out_keep / "family_qc.tsv").exists()
    for public_name in (
        "topo_summary.tsv",
        "sister_pair_matrix.tsv",
        "Polyploid_type.txt",
        "per_unit_topologies.tsv",
        "gd.gene_pairs.txt",
        "hybrid_results.tsv",
    ):
        assert (out_keep / public_name).read_text(encoding="utf-8") == (out_dir / public_name).read_text(
            encoding="utf-8"
        )


def test_polyploid_type_one_zero_and_none_determined(tmp_path):
    """Verify all three labels and NONE_DETERMINED with reasons under controlled rule thresholds."""
    sp_nwk = "(O,(A,(B,C)));"

    # Case 1: ONE extant parent (all T2 with A, C also observable in every unit)
    specs_one = []
    imap_one = []
    for i in range(1, 7):
        og = f"OG{i:02d}"
        specs_one.append((og, f"(O_{i},(C_{i},((A_{i},B1_{i})95,B2_{i})95)96)99;"))
        imap_one.extend([(f"O_{i}", "O"), (f"C_{i}", "C"), (f"A_{i}", "A"), (f"B1_{i}", "B"), (f"B2_{i}", "B")])
    ds_one = _write_synthetic_dataset(tmp_path / "in_one", sp_newick=sp_nwk, tree_specs=specs_one, imap_rows=imap_one)
    out_one = tmp_path / "out_one"
    assert _run_cli(
        [
            "Hybrid_Tracer",
            "--input_GF_list", str(ds_one["gf"]),
            "--input_imap", str(ds_one["imap"]),
            "--input_sps_tree", str(ds_one["sptree"]),
            "--mrca_node", "A,C",
            "--target_species", "B",
            "--min_classified", "5",
            "--min_pair", "5",
            "--min_single_parent", "5",
            "--output_dir", str(out_one),
        ]
    ) == 0
    kv_one = _read_kv(out_one / "Polyploid_type.txt")
    assert kv_one["polyploid_type"] == hpar.POLYPLOID_ONE_PARENT
    assert kv_one["P1"] == "A" and kv_one["P2"] == "NA"

    # Case 2: ZERO extant parents (all T4 direct sisters)
    specs_zero = []
    imap_zero = []
    for i in range(1, 7):
        og = f"OG{i:02d}"
        specs_zero.append((og, f"(O_{i},(A_{i},(C_{i},(B1_{i},B2_{i})95)95)96)99;"))
        imap_zero.extend([(f"O_{i}", "O"), (f"A_{i}", "A"), (f"C_{i}", "C"), (f"B1_{i}", "B"), (f"B2_{i}", "B")])
    ds_zero = _write_synthetic_dataset(tmp_path / "in_zero", sp_newick=sp_nwk, tree_specs=specs_zero, imap_rows=imap_zero)
    out_zero = tmp_path / "out_zero"
    assert _run_cli(
        [
            "Hybrid_Tracer",
            "--input_GF_list", str(ds_zero["gf"]),
            "--input_imap", str(ds_zero["imap"]),
            "--input_sps_tree", str(ds_zero["sptree"]),
            "--mrca_node", "A,C",
            "--target_species", "B",
            "--min_classified", "5",
            "--min_pair", "5",
            "--min_single_parent", "5",
            "--output_dir", str(out_zero),
        ]
    ) == 0
    kv_zero = _read_kv(out_zero / "Polyploid_type.txt")
    assert kv_zero["polyploid_type"] == "NO_EXTANT_PARENT_ALLO_OR_AUTOPOLYPLOIDY"
    assert kv_zero["polyploid_type"] == hpar.POLYPLOID_ZERO_PARENTS
    assert kv_zero["P1"] == "NA" and kv_zero["P2"] == "NA"
    assert kv_zero["sampling_scope"] == "within_sampled_taxa_only"
    assert kv_zero["formal_origin_model"] == "pending_confirmation"
    assert "No extant parent detected != autopolyploidy" in kv_zero["zero_parent_note"]
    assert "status=selected_candidate" in kv_zero["hypothesis_zero_extant_parents"]
    assert "direct_sisters=6/6" in kv_zero["hypothesis_zero_extant_parents"]
    assert kv_zero["hyde_primary_direction"].startswith("state=not_run;")
    dec_zero = json.loads((out_zero / "hybrid_decision.json").read_text(encoding="utf-8"))
    assert dec_zero["polyploid_type"] == "NO_EXTANT_PARENT_ALLO_OR_AUTOPOLYPLOIDY"
    assert dec_zero["sampling_scope"] == "within_sampled_taxa_only"
    assert dec_zero["formal_origin_model"] == "pending_confirmation"
    assert dec_zero["hypothesis_comparison"]["hypotheses"]["zero_extant_parents"]["status"] == "selected_candidate"
    assert dec_zero["hyde_evidence"]["primary_direction"]["state"] == "not_run"
    assert dec_zero["hyde_evidence"]["sensitivity_diagnostics"]["diagnostics_dir"] == "diagnostics"

    # Case 3: Insufficient evidence -> NONE_DETERMINED with explicit reasons
    out_insuff = tmp_path / "out_insuff"
    assert _run_cli(
        [
            "Hybrid_Tracer",
            "--input_GF_list", str(ds_one["gf"]),
            "--input_imap", str(ds_one["imap"]),
            "--input_sps_tree", str(ds_one["sptree"]),
            "--mrca_node", "A,C",
            "--target_species", "B",
            "--min_classified", "20",
            "--min_pair", "20",
            "--output_dir", str(out_insuff),
        ]
    ) == 0
    kv_insuff = _read_kv(out_insuff / "Polyploid_type.txt")
    assert kv_insuff["polyploid_type"] == hpar.POLYPLOID_NONE_DETERMINED
    assert "too_few_families" in kv_insuff["reason"]
    assert "min_classified=20" in kv_insuff["reason"]
    assert kv_insuff["sampling_scope"] == "within_sampled_taxa_only"
    assert kv_insuff["formal_origin_model"] == "pending_confirmation"
    assert "status=inconclusive" in kv_insuff["hypothesis_two_extant_parents"]
    assert "status=inconclusive" in kv_insuff["hypothesis_one_extant_parent"]
    assert "status=inconclusive" in kv_insuff["hypothesis_zero_extant_parents"]


def test_multiclade_target_and_lineage_map_use_real_internal_node_ids_and_stable_gene_joins(tmp_path):
    """Multi-species targets and --lineage_map clades must emit real species-tree internal node IDs."""
    sp_nwk = "(O,((A1,A2),((B1,B2),(C1,C2))));"
    tree_specs = []
    imap_rows = []
    for i in range(1, 7):
        og = f"OG{i:02d}"
        # Deliberately list B2 before B1 inside each clade to verify stable sorted joining in gd.gene_pairs.txt
        tree_specs.append(
            (
                og,
                f"(O_{i},(((A1_{i},A2_{i})95,(B2a_{i},B1a_{i})95)96,((C1_{i},C2_{i})95,(B2b_{i},B1b_{i})95)96)98)99;",
            )
        )
        imap_rows.extend(
            [
                (f"O_{i}", "O"),
                (f"A1_{i}", "A1"), (f"A2_{i}", "A2"),
                (f"B1a_{i}", "B1"), (f"B2a_{i}", "B2"),
                (f"B1b_{i}", "B1"), (f"B2b_{i}", "B2"),
                (f"C1_{i}", "C1"), (f"C2_{i}", "C2"),
            ]
        )
    ds = _write_synthetic_dataset(
        tmp_path / "in_clade",
        sp_newick=sp_nwk,
        tree_specs=tree_specs,
        imap_rows=imap_rows,
        lineage_map_rows=[
            ("A1", "CustomCladeA"),
            ("A2", "CustomCladeA"),
            ("C1", "CustomCladeC"),
            ("C2", "CustomCladeC"),
        ],
    )
    out_dir = tmp_path / "out_clade"
    assert _run_cli(
        [
            "Hybrid_Tracer",
            "--input_GF_list", str(ds["gf"]),
            "--input_imap", str(ds["imap"]),
            "--input_sps_tree", str(ds["sptree"]),
            "--mrca_node", "A1,C2",
            "--target_species", "B1,B2",
            "--copy_mode", "two_clades",
            "--lineage_map", str(ds["lineage_map"]),
            "--min_classified", "5",
            "--min_pair", "5",
            "--output_dir", str(out_dir),
        ]
    ) == 0

    numed_tree = read_phylo_tree(str(out_dir / "numed_sptree.nwk"))
    valid_ids = hpar.valid_species_tree_ids(numed_tree)
    node_a = numed_tree.get_common_ancestor("A1", "A2").name
    node_b = numed_tree.get_common_ancestor("B1", "B2").name
    node_c = numed_tree.get_common_ancestor("C1", "C2").name

    kv = _read_kv(out_dir / "Polyploid_type.txt")
    assert kv["target"] == node_b
    assert "+" not in kv["target"]
    assert {kv["P1"], kv["P2"]} == {node_a, node_c}
    assert "CustomCladeA" not in (kv["P1"], kv["P2"])

    _, gp_rows = _read_tsv(out_dir / "gd.gene_pairs.txt")
    assert len(gp_rows) == 6
    first = gp_rows[0]
    # Sorted join guarantees B1 before B2 regardless of input Newick order
    assert {first["targetGene1"], first["targetGene2"]} == {"B1a_1,B2a_1", "B1b_1,B2b_1"}
    assert first["targetGene1"] == ",".join(sorted(first["targetGene1"].split(",")))
    assert first["targetGene2"] == ",".join(sorted(first["targetGene2"].split(",")))
    assert {first["Gene1_sister"], first["Gene2_sister"]} == {node_a, node_c}
    assert first["Gene1_sister"] in valid_ids and first["Gene2_sister"] in valid_ids


def test_species_clade_validator_rejects_status_tokens_and_fake_ids():
    """Unified validator must reject status-only tokens and non-species-tree IDs."""
    tree = read_phylo_tree("(O,(A,(B,C)));")
    hpar.ensure_numbered_species_tree(tree)
    valid_ids = hpar.valid_species_tree_ids(tree)

    assert hpar.validate_species_clade_id("A", valid_ids, "sister1") == "A"
    assert hpar.validate_species_clade_id(None, valid_ids, "sister1", allow_na=True) is None
    for bad in ("mixed", "outer", "unresolved", "none", "polytomy", "A+B", "NOT_IN_TREE"):
        with pytest.raises((InputError, RunError)):
            hpar.validate_species_clade_id(bad, valid_ids, "sister1")
    with pytest.raises((InputError, RunError)):
        hpar.validate_species_clade_id(None, valid_ids, "target", allow_na=False)


def test_hyde_outputs_filtering_empty_table_diagnostics_and_visualizer_compat(tmp_path, monkeypatch):
    """Verify hyde_out.txt, hyde_out.filtered.txt (populated & empty), diagnostics/, and legacy compat read."""
    sp_nwk = "(O2,(O,(A,(B,C))));"
    tree_specs = []
    imap_rows = []
    fasta_by_og = {}
    for i in range(1, 7):
        og = f"OG{i:02d}"
        tree_specs.append((og, f"(O2_{i},(O_{i},((A_{i},B1_{i})95,(C_{i},B2_{i})92)96)98)99;"))
        imap_rows.extend(
            [
                (f"O2_{i}", "O2"),
                (f"O_{i}", "O"),
                (f"A_{i}", "A"),
                (f"B1_{i}", "B"),
                (f"C_{i}", "C"),
                (f"B2_{i}", "B"),
            ]
        )
        fasta_by_og[og] = {
            f"O2_{i}": "A" * 60 + "C" * 60,
            f"O_{i}": "A" * 60 + "C" * 60,
            f"A_{i}": "A" * 60 + "G" * 60,
            f"B1_{i}": "T" * 60 + "G" * 60,
            f"B2_{i}": "T" * 60 + "C" * 60,
            f"C_{i}": "T" * 60 + "C" * 60,
        }

    ds = _write_synthetic_dataset(
        tmp_path / "in_hyde",
        sp_newick=sp_nwk,
        tree_specs=tree_specs,
        imap_rows=imap_rows,
        fasta_by_og=fasta_by_og,
    )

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
                "Outgroup": o_name, "P1": h_name, "Hybrid": p1_name, "P2": p2_name,
                "direction_role": "swap_P1_as_H", "sites": ns, "variable_sites": 120,
                "informative_22_sites": 120, "status": hp.STATUS_VALID, "valid": True,
                "Zscore": 0.5, "Pvalue": 0.31, "Gamma": 0.4,
                "P_tail": 0.31, "log_p_tail": math.log(0.31),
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
    out_hit = tmp_path / "out_hyde_hit"
    assert _run_cli(
        [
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
            "--output_dir", str(out_hit),
        ]
    ) == 0

    numed_tree = read_phylo_tree(str(out_hit / "numed_sptree.nwk"))
    valid_ids = hpar.valid_species_tree_ids(numed_tree)

    out_cols, out_rows = _read_tsv(out_hit / "hyde_out.txt")
    flt_cols, flt_rows = _read_tsv(out_hit / "hyde_out.filtered.txt")
    assert out_cols == list(hp.HYDE_NATIVE_FIELDS)
    assert flt_cols == list(hp.HYDE_NATIVE_FIELDS)
    assert len(out_rows) >= len(flt_rows)
    # hyde_out.txt holds only primary pooled arm primary direction rows; full stage-2 table stays in diagnostics/
    assert len(out_rows) == 1
    diag_cols, diag_stage2_rows = _read_tsv(out_hit / "diagnostics" / "hyde_stage2_results.tsv")
    assert diag_cols == list(hp.HYDE_RESULT_FIELDS)
    assert len(diag_stage2_rows) > len(out_rows)
    # Filtered table keeps ONLY pooled eligible_2copy rows passing valid=True, Z>0, 0<Gamma<1, P_tail<0.05
    assert len(flt_rows) == 1
    hit = flt_rows[0]
    assert hit["Hybrid"] == "B"
    assert float(hit["Zscore"]) > 0 and 0 < float(hit["Gamma"]) < 1 and float(hit["Pvalue"]) < 0.05
    for col in ("Outgroup", "P1", "Hybrid", "P2"):
        assert hit[col] in valid_ids
    assert (out_hit / "figures" / "stage2_site_patterns.png").exists()

    # All HyDe diagnostics live in diagnostics/, NOT scattered in main dir or hyde/
    diag = out_hit / "diagnostics"
    for name in (
        "alignment_qc.tsv",
        "stage2_family_assignments.tsv",
        "stage2_batch_summary.tsv",
        "hyde_candidate_families.tsv",
        "unit_selection.tsv",
        "paired_outgroup_genes.tsv",
        "outgroup_sensitivity.tsv",
        "threshold_sensitivity.tsv",
    ):
        assert (diag / name).exists()
        assert not (out_hit / name).exists()
    assert not (out_hit / "hyde").exists()

    # Hybrid_Visualizer compatible reading: direct hyde_out.filtered.txt AND fallback from legacy hyde_filtered_out.txt
    parsed_new = parse_hyde_out(str(out_hit / "hyde_out.filtered.txt"))
    assert len(parsed_new) == 1 and parsed_new[0][1] == "B"
    legacy_alias_path = str(out_hit / "hyde_filtered_out.txt")
    assert resolve_hyde_out_path(legacy_alias_path) == str(out_hit / "hyde_out.filtered.txt")
    parsed_compat = parse_hyde_out(legacy_alias_path)
    assert parsed_compat == parsed_new

    # Legacy on-disk hyde_filtered_out.txt (classic 6-column format) still parses directly
    legacy_file = tmp_path / "hyde_filtered_out.txt"
    legacy_file.write_text("P1\tHybrid\tP2\tZscore\tPvalue\tGamma\nA\tB\tC\t3.5\t0.001\t0.42\n", encoding="utf-8")
    parsed_legacy = parse_hyde_out(str(legacy_file))
    assert len(parsed_legacy) == 1 and parsed_legacy[0][:3] == ["A", "B", "C"]

    # Case B: No row passes HyDe filter -> hyde_out.filtered.txt writes header only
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
    out_empty = tmp_path / "out_hyde_empty"
    assert _run_cli(
        [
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
        ]
    ) == 0
    empty_cols, empty_rows = _read_tsv(out_empty / "hyde_out.filtered.txt")
    assert empty_cols == list(hp.HYDE_NATIVE_FIELDS)
    assert empty_rows == []
    assert parse_hyde_out(str(out_empty / "hyde_out.filtered.txt")) == []


def test_cli_help_flags_and_png_svg_only():
    """CLI help exposes --keep_diagnostics (default False) and references PNG/SVG without PDF."""
    ht_help = pt.Hybrid_Tracer_parser.format_help()
    hv_help = pt.Hybrid_Visualizer_parser.format_help()
    assert "--keep_diagnostics" in ht_help
    assert "PNG" in ht_help and "SVG" in ht_help
    assert "PDF" not in ht_help.upper()
    assert "PNG" in hv_help and "SVG" in hv_help
    assert "PDF" not in hv_help.upper()
    assert "hyde_out.filtered.txt" in hv_help
    parsed = pt._parser.parse_args(
        [
            "Hybrid_Tracer",
            "--input_GF_list", "gf.txt",
            "--input_imap", "imap.txt",
            "--input_sps_tree", "sp.nwk",
            "--mrca_node", "A,C",
            "--target_species", "B",
        ]
    )
    assert parsed.keep_diagnostics is False


def _assert_editable_svg(svg_path: Path, *, required_groups: tuple[str, ...] = ()) -> str:
    """Validate that an SVG is vector-editable, contains text/geometry, and embeds no raster image."""
    validate_svg_file(svg_path)
    raw = svg_path.read_text(encoding="utf-8")
    assert "<image" not in raw and "base64" not in raw
    root = ET.fromstring(raw)
    texts = ["".join(el.itertext()).strip() for el in root.iter() if el.tag.endswith("text")]
    assert any(texts), f"Expected editable <text> elements in {svg_path}"
    vector_tags = {"path", "rect", "line", "polygon", "polyline", "circle"}
    assert any(el.tag.rsplit("}", 1)[-1] in vector_tags for el in root.iter()), (
        f"Expected vector geometry elements in {svg_path}"
    )
    if required_groups:
        ids = {el.get("id") for el in root.iter() if el.get("id")}
        for group_id in required_groups:
            assert group_id in ids, f"Missing SVG group {group_id!r} in {svg_path}"
    return raw


def test_prescreen_viz_handles_candidate_status_and_empty_sister_pair_matrix(tmp_path):
    """Prescreen plots must write PNG+editable SVG, plot only real pair IDs, and never crash on candidate/status/empty tables."""
    summary = {
        "target_id": "N3",
        "target_species": ["B1", "B2"],
        "P1": "A",
        "P2": "C",
        "copy_mode": "two_clades",
        "topology_counts": {"T1": 6, "T2": 2, "T4": 1, "Multi_gene_H_clade": 1},
        "og_topology_counts": {"T1": 5, "T2": 2, "T4": 1, "Multi_gene_H_clade": 1},
        "stage2_hyde": {
            "eligible_2copy": {
                "n_families": 5,
                "site_patterns": {
                    "O_eq_P1_and_H_eq_P2": 80,
                    "O_eq_H_and_P1_eq_P2": 20,
                    "O_eq_P2_and_P1_eq_H": 75,
                    "delta": -0.34,
                },
                "bootstrap_delta": {"delta_ci_low": -0.45, "delta_ci_high": -0.20},
            }
        },
    }

    # Case 1: Unified 9-column table mixing pair, candidate, status, and malformed count rows
    case1 = tmp_path / "case1"
    case1.mkdir()
    (case1 / "sister_pair_matrix.tsv").write_text(
        "\n".join(
            [
                "row_kind\tsister_a\tsister_b\tcount\tlineage\tobservable_ogs\tsupporting_ogs\tsupport_fraction\tselected",
                "pair\tA\tC\t6\tNA\tNA\tNA\tNA\tNA",
                "pair\tN1\tN2\t3\tNA\tNA\tNA\tNA\tNA",
                "pair\tmixed\touter\t5\tNA\tNA\tNA\tNA\tNA",
                "pair\tA\tNA\t4\tNA\tNA\tNA\tNA\tNA",
                "pair\tA\tC\tnot_an_int\tNA\tNA\tNA\tNA\tNA",
                "candidate\tNA\tNA\tNA\tA\t10\t7\t0.7\tTrue",
                "status\tunresolved\tpolytomy\t2\tNA\tNA\tNA\tNA\tNA",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    generated = plot_prescreen_summary(case1, summary)
    fig_dir = case1 / "figures"
    assert sorted(p.name for p in generated) == [
        "prescreen_topologies.png",
        "prescreen_topologies.svg",
        "sister_pair_counts.png",
        "sister_pair_counts.svg",
        "stage2_site_patterns.png",
        "stage2_site_patterns.svg",
    ]
    for stem in ("prescreen_topologies", "sister_pair_counts", "stage2_site_patterns"):
        validate_png_file(fig_dir / f"{stem}.png")
        _assert_editable_svg(fig_dir / f"{stem}.svg")
        assert not (fig_dir / f"{stem}.pdf").exists()

    topo_svg = (fig_dir / "prescreen_topologies.svg").read_text(encoding="utf-8")
    assert "N3" in topo_svg
    pair_svg = (fig_dir / "sister_pair_counts.svg").read_text(encoding="utf-8")
    assert "A / C" in pair_svg
    assert "N1 / N2" in pair_svg
    for forbidden in ("mixed", "outer", "unresolved", "polytomy", "A / NA"):
        assert forbidden not in pair_svg

    # Case 2: Header-only empty table, candidate-only table, and 0-byte file must never crash
    summary_no_stage2 = {**summary, "stage2_hyde": None}
    for name, content in (
        (
            "header_only",
            "row_kind\tsister_a\tsister_b\tcount\tlineage\tobservable_ogs\tsupporting_ogs\tsupport_fraction\tselected\n",
        ),
        (
            "candidate_only",
            "row_kind\tsister_a\tsister_b\tcount\tlineage\tobservable_ogs\tsupporting_ogs\tsupport_fraction\tselected\n"
            "candidate\tNA\tNA\tNA\tA\t5\t5\t1.0\tTrue\n",
        ),
        ("empty_file", ""),
    ):
        case_dir = tmp_path / name
        case_dir.mkdir()
        (case_dir / "sister_pair_matrix.tsv").write_text(content, encoding="utf-8")
        gen = plot_prescreen_summary(case_dir, summary_no_stage2)
        assert sorted(p.name for p in gen) == ["prescreen_topologies.png", "prescreen_topologies.svg"]
        validate_png_file(case_dir / "figures" / "prescreen_topologies.png")
        _assert_editable_svg(case_dir / "figures" / "prescreen_topologies.svg")
        assert not (case_dir / "figures" / "sister_pair_counts.png").exists()
        assert not (case_dir / "figures" / "stage2_site_patterns.png").exists()


def test_prescreen_figures_written_by_default_as_editable_svg(tmp_path, monkeypatch):
    """prescreen_topologies, sister_pair_counts, and stage2_site_patterns are written automatically."""
    sp_nwk = "(O,(A,(B,C)));"
    tree_specs = []
    imap_rows = []
    fasta_by_og = {}
    for i in range(1, 7):
        og = f"OG{i:02d}"
        tree_specs.append((og, f"(O_{i},((A_{i},B1_{i})95,(C_{i},B2_{i})92)96)99;"))
        imap_rows.extend([(f"O_{i}", "O"), (f"A_{i}", "A"), (f"B1_{i}", "B"), (f"C_{i}", "C"), (f"B2_{i}", "B")])
        fasta_by_og[og] = {
            f"O_{i}": "A" * 60 + "C" * 60,
            f"A_{i}": "A" * 60 + "G" * 60,
            f"B1_{i}": "T" * 60 + "G" * 60,
            f"B2_{i}": "T" * 60 + "C" * 60,
            f"C_{i}": "T" * 60 + "C" * 60,
        }
    ds = _write_synthetic_dataset(
        tmp_path / "in_viz",
        sp_newick=sp_nwk,
        tree_specs=tree_specs,
        imap_rows=imap_rows,
        fasta_by_og=fasta_by_og,
    )

    # Topology only: prescreen_topologies + sister_pair_counts PNG/SVG written automatically, no stage2_site_patterns
    out_viz = tmp_path / "out_viz"
    assert _run_cli(
        [
            "Hybrid_Tracer",
            "--input_GF_list", str(ds["gf"]),
            "--input_imap", str(ds["imap"]),
            "--input_sps_tree", str(ds["sptree"]),
            "--mrca_node", "A,C",
            "--target_species", "B",
            "--min_classified", "5",
            "--min_pair", "5",
            "--output_dir", str(out_viz),
        ]
    ) == 0
    fig_viz = out_viz / "figures"
    assert sorted(p.name for p in fig_viz.iterdir()) == [
        "prescreen_topologies.png",
        "prescreen_topologies.svg",
        "sister_pair_counts.png",
        "sister_pair_counts.svg",
    ]
    for stem in ("prescreen_topologies", "sister_pair_counts"):
        validate_png_file(fig_viz / f"{stem}.png")
        _assert_editable_svg(fig_viz / f"{stem}.svg")

    # With --hyde: all three prescreen figures written automatically as PNG+SVG
    def fake_phyde(o, p1, h, p2, o_name, p1_name, h_name, p2_name, min_sites=100):
        ns = int(o.size)
        return [
            {
                "Outgroup": o_name, "P1": p1_name, "Hybrid": h_name, "P2": p2_name,
                "direction_role": "target_H", "sites": ns, "variable_sites": 120,
                "informative_22_sites": 120, "status": hp.STATUS_VALID, "valid": True,
                "Zscore": 4.2, "Pvalue": 1.33e-5, "Gamma": 0.45,
                "P_tail": 1.33e-5, "log_p_tail": math.log(1.33e-5),
            }
        ]

    monkeypatch.setattr(hp, "_run_phyde_arrays", fake_phyde)
    out_viz_hyde = tmp_path / "out_viz_hyde"
    assert _run_cli(
        [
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
            "--output_dir", str(out_viz_hyde),
        ]
    ) == 0
    fig_hyde = out_viz_hyde / "figures"
    assert sorted(p.name for p in fig_hyde.iterdir()) == [
        "prescreen_topologies.png",
        "prescreen_topologies.svg",
        "sister_pair_counts.png",
        "sister_pair_counts.svg",
        "stage2_site_patterns.png",
        "stage2_site_patterns.svg",
    ]
    for stem in ("prescreen_topologies", "sister_pair_counts", "stage2_site_patterns"):
        validate_png_file(fig_hyde / f"{stem}.png")
        _assert_editable_svg(fig_hyde / f"{stem}.svg")


@needs_qt
def test_hybrid_visualizer_public_contract_leaf_node_placeholder_empty_and_legacy_svg(tmp_path, monkeypatch):
    """Verify Hybrid_Visualizer leaf/node/placeholder/empty-filtered/legacy-compat reading and editable SVG output."""
    import ete3

    orig_save = hv.plt.savefig
    orig_render = ete3.TreeNode.render

    def fast_save(*args, **kwargs):
        kwargs["dpi"] = 20
        return orig_save(*args, **kwargs)

    def fast_render(self, file_name, *args, **kwargs):
        if "h" in kwargs:
            kwargs["h"] = min(kwargs["h"], 300)
        return orig_render(self, file_name, *args, **kwargs)

    monkeypatch.setattr(hv.plt, "savefig", fast_save)
    monkeypatch.setattr(ete3.TreeNode, "render", fast_render)

    sp_path = tmp_path / "sptree.nwk"
    sp_path.write_text("(((A:1,B:1):1,C:1):1,(D:1,E:1):1);\n", encoding="utf-8")

    stage2_header = "\t".join(hp.HYDE_RESULT_FIELDS) + "\n"
    hit_values = {
        "arm": "eligible_2copy",
        "scope": "pooled",
        "direction_role": "target_H",
        "Outgroup": "E",
        "P1": "A",
        "Hybrid": "D",
        "P2": "B",
        "sites": "120",
        "variable_sites": "120",
        "informative_22_sites": "120",
        "status": "valid",
        "valid": "True",
        "Zscore": "4.2",
        "Pvalue": "1.33e-05",
        "Gamma": "0.35",
        "P_tail": "1.33e-05",
        "log_p_tail": "-11.2",
    }
    stage2_hit_row = "\t".join(str(hit_values.get(col, "NA")) for col in hp.HYDE_RESULT_FIELDS) + "\n"

    # 1. New native 22-column hyde_out.filtered.txt: leaf mode + node mode (includes placeholder panels)
    native_header = "\t".join(hp.HYDE_NATIVE_FIELDS) + "\n"
    native_values = {
        "Outgroup": "E",
        "P1": "A",
        "Hybrid": "D",
        "P2": "B",
        "Zscore": "4.2",
        "Pvalue": "1.33e-05",
        "Gamma": "0.35",
        "AAAA": "100",
    }
    native_hit_row = "\t".join(str(native_values.get(col, "NA")) for col in hp.HYDE_NATIVE_FIELDS) + "\n"
    new_filtered = tmp_path / "hyde_out.filtered.txt"
    new_filtered.write_text(native_header + native_hit_row, encoding="utf-8")

    # Legacy Stage-2 diagnostic format (leading arm column) also remains directly readable
    legacy_stage2_file = tmp_path / "legacy_stage2_hyde.txt"
    legacy_stage2_file.write_text(stage2_header + stage2_hit_row, encoding="utf-8")
    parsed_stage2 = parse_hyde_out(str(legacy_stage2_file))
    assert len(parsed_stage2) == 1 and parsed_stage2[0][:3] == ["A", "D", "B"]

    out_leaf = tmp_path / "vis_leaf"
    assert _run_cli(
        [
            "Hybrid_Visualizer",
            "--hyde_out", str(new_filtered),
            "--input_sps_tree", str(sp_path),
            "--output_dir", str(out_leaf),
        ]
    ) == 0
    assert sorted(p.name for p in out_leaf.glob("*.png")) == ["D.png"]
    assert sorted(p.name for p in out_leaf.glob("*.svg")) == ["D.svg"]
    validate_png_file(out_leaf / "D.png")
    leaf_svg = _assert_editable_svg(
        out_leaf / "D.svg",
        required_groups=("tree_left", "tree_bottom", "heatmap", "annotations", "legend"),
    )
    assert "0.350" in leaf_svg

    out_node = tmp_path / "vis_node"
    assert _run_cli(
        [
            "Hybrid_Visualizer",
            "--hyde_out", str(new_filtered),
            "--input_sps_tree", str(sp_path),
            "--node",
            "--output_dir", str(out_node),
        ]
    ) == 0
    assert sorted(p.name for p in out_node.glob("*.png")) == ["N0.png", "N1.png", "N2.png"]
    assert sorted(p.name for p in out_node.glob("*.svg")) == ["N0.svg", "N1.svg", "N2.svg"]
    for node_id in ("N0", "N1", "N2"):
        validate_png_file(out_node / f"{node_id}.png")
        _assert_editable_svg(
            out_node / f"{node_id}.svg",
            required_groups=("tree_left", "tree_bottom", "heatmap", "annotations", "legend"),
        )
    # N0 has no hybrid inside its clade -> placeholder message inside editable SVG
    assert "No valid HyDe summaries for node N0" in (out_node / "N0.svg").read_text(encoding="utf-8")

    # 2. Empty (header-only) native hyde_out.filtered.txt in leaf mode and node mode
    empty_filtered = tmp_path / "empty_dir" / "hyde_out.filtered.txt"
    empty_filtered.parent.mkdir()
    empty_filtered.write_text(native_header, encoding="utf-8")

    out_empty_leaf = tmp_path / "vis_empty_leaf"
    assert _run_cli(
        [
            "Hybrid_Visualizer",
            "--hyde_out", str(empty_filtered),
            "--input_sps_tree", str(sp_path),
            "--output_dir", str(out_empty_leaf),
        ]
    ) == 0
    assert list(out_empty_leaf.glob("*.png")) == []
    assert list(out_empty_leaf.glob("*.svg")) == []

    out_empty_node = tmp_path / "vis_empty_node"
    assert _run_cli(
        [
            "Hybrid_Visualizer",
            "--hyde_out", str(empty_filtered),
            "--input_sps_tree", str(sp_path),
            "--node",
            "--output_dir", str(out_empty_node),
        ]
    ) == 0
    assert sorted(p.name for p in out_empty_node.glob("*.png")) == ["N0.png", "N1.png", "N2.png"]
    assert sorted(p.name for p in out_empty_node.glob("*.svg")) == ["N0.svg", "N1.svg", "N2.svg"]
    for node_id in ("N0", "N1", "N2"):
        validate_png_file(out_empty_node / f"{node_id}.png")
        svg_txt = _assert_editable_svg(
            out_empty_node / f"{node_id}.svg",
            required_groups=("tree_left", "tree_bottom", "heatmap", "annotations", "legend"),
        )
        assert f"No valid HyDe summaries for node {node_id}" in svg_txt

    # 3. Priority vs explicit legacy hyde_filtered_out.txt compatibility
    legacy_dir = tmp_path / "legacy_compat"
    legacy_dir.mkdir()
    (legacy_dir / "hyde_out.filtered.txt").write_text(stage2_header + stage2_hit_row, encoding="utf-8")
    (legacy_dir / "hyde_filtered_out.txt").write_text(
        "Outgroup\tP1\tHybrid\tP2\tZscore\tPvalue\tGamma\nE\tA\tC\tB\t3.5\t0.001\t0.42\n",
        encoding="utf-8",
    )
    # Explicit legacy path continues to read legacy file directly
    out_legacy = tmp_path / "vis_legacy"
    assert _run_cli(
        [
            "Hybrid_Visualizer",
            "--hyde_out", str(legacy_dir / "hyde_filtered_out.txt"),
            "--input_sps_tree", str(sp_path),
            "--output_dir", str(out_legacy),
        ]
    ) == 0
    assert sorted(p.name for p in out_legacy.glob("*.png")) == ["C.png"]
    assert sorted(p.name for p in out_legacy.glob("*.svg")) == ["C.svg"]
    validate_png_file(out_legacy / "C.png")
    _assert_editable_svg(out_legacy / "C.svg", required_groups=("tree_left", "heatmap", "legend"))

    # Passing missing legacy filename in a directory with hyde_out.filtered.txt falls back to hyde_out.filtered.txt
    out_fallback = tmp_path / "vis_fallback"
    assert _run_cli(
        [
            "Hybrid_Visualizer",
            "--hyde_out", str(tmp_path / "hyde_filtered_out.txt"),
            "--input_sps_tree", str(sp_path),
            "--output_dir", str(out_fallback),
        ]
    ) == 0
    assert sorted(p.name for p in out_fallback.glob("*.png")) == ["D.png"]
    assert sorted(p.name for p in out_fallback.glob("*.svg")) == ["D.svg"]


def test_shared_wgd_advisory_detects_dominant_same_sister_and_suggests_mrca(tmp_path):
    """When both target copies predominantly sister the same species (shared WGD), emit advisory with MRCA."""
    sp_nwk = "(O,(A,(C,(TTUR,TAES))));"
    tree_specs = []
    imap_rows = []
    # 12 families where both TTUR copies are direct sisters to TAES (shared WGD pattern)
    for i in range(1, 13):
        og = f"OG{i:02d}"
        tree_specs.append(
            (og, f"(O_{i},((A_{i},(TTUR1_{i},TAES1_{i})95)92,(C_{i},(TTUR2_{i},TAES2_{i})94)91)96)99;")
        )
        imap_rows.extend([
            (f"O_{i}", "O"), (f"A_{i}", "A"), (f"C_{i}", "C"),
            (f"TTUR1_{i}", "TTUR"), (f"TTUR2_{i}", "TTUR"),
            (f"TAES1_{i}", "TAES"), (f"TAES2_{i}", "TAES"),
        ])
    ds = _write_synthetic_dataset(
        tmp_path / "in_shared_wgd",
        sp_newick=sp_nwk,
        tree_specs=tree_specs,
        imap_rows=imap_rows,
    )
    out_dir = tmp_path / "out_shared_wgd"
    assert _run_cli([
        "Hybrid_Tracer",
        "--input_GF_list", str(ds["gf"]),
        "--input_imap", str(ds["imap"]),
        "--input_sps_tree", str(ds["sptree"]),
        "--mrca_node", "A,TTUR",
        "--target_species", "TTUR",
        "--min_classified", "5",
        "--min_pair", "5",
        "--output_dir", str(out_dir),
    ]) == 0

    decision = json.loads((out_dir / "hybrid_decision.json").read_text(encoding="utf-8"))
    adv = decision["shared_wgd_advisory"]
    assert adv is not None
    assert adv["detected"] is True
    assert adv["target_species"] == "TTUR"
    assert adv["partner_lineage"] == "TAES"
    assert adv["same_lineage_families"] == 12
    assert adv["usable_families"] == 12
    assert adv["monophyletic_in_species_tree"] is True
    assert adv["suggested_target_species"] == "TAES,TTUR"
    assert adv["suggested_copy_mode"] == "two_clades"
    assert adv["mrca_node"] is not None
    summary_txt = (out_dir / "hybrid_summary.txt").read_text(encoding="utf-8")
    assert "SHARED_WGD_CANDIDATE" in summary_txt
    assert "--target_species TAES,TTUR --copy_mode two_clades" in summary_txt

    # Re-running at the suggested joint clade (TTUR + TAES) must NOT emit the single-species shared-WGD advisory
    out_joint = tmp_path / "out_joint_clade"
    assert _run_cli([
        "Hybrid_Tracer",
        "--input_GF_list", str(ds["gf"]),
        "--input_imap", str(ds["imap"]),
        "--input_sps_tree", str(ds["sptree"]),
        "--mrca_node", "A,TTUR",
        "--target_species", "TAES,TTUR",
        "--copy_mode", "two_clades",
        "--min_classified", "5",
        "--min_pair", "5",
        "--output_dir", str(out_joint),
    ]) == 0
    joint_decision = json.loads((out_joint / "hybrid_decision.json").read_text(encoding="utf-8"))
    assert joint_decision["shared_wgd_advisory"] is None
    assert joint_decision["call"] == "two"
    assert sorted(joint_decision["parents"]) == ["A", "C"]
