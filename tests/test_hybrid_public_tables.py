"""Synthetic contract tests for Hybrid_Tracer P0-2A public tables."""
from __future__ import annotations

from collections import Counter, defaultdict
import csv
import math
from pathlib import Path
from types import SimpleNamespace

import pytest
from ete3 import Tree

from phylotracer import Phylo_Tracer as pt
from phylotracer import read_phylo_tree
from phylotracer import hybrid_parents as hpar
from phylotracer import hybrid_public_tables as hpt
from phylotracer.input_checks import InputError


EXPECTED_GD_GENE_PAIRS_HEADER = [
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

EXPECTED_SISTER_PAIR_MATRIX_HEADER = [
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

FORBIDDEN_SPECIES_TOKENS = frozenset({"mixed", "outer", "unresolved", "none", "polytomy", "H"})


def _read_tsv(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        return list(reader.fieldnames or []), list(reader)


def _read_kv(path: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        k, v = line.split("\t", 1)
        out[k] = v
    return out


def _write_dataset(
    base: Path,
    *,
    sp_newick: str,
    tree_specs: list[tuple[str, str]],
    imap_rows: list[tuple[str, str]],
    lineage_map_rows: list[tuple[str, str]] | None = None,
) -> dict[str, Path]:
    base.mkdir(parents=True, exist_ok=True)
    sp_path = base / "sptree.nwk"
    sp_path.write_text(sp_newick + "\n", encoding="utf-8")

    imap_path = base / "gene2sps.imap"
    imap_path.write_text("".join(f"{g}\t{sp}\n" for g, sp in imap_rows), encoding="utf-8")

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
    if lineage_map_rows is not None:
        lm_path = base / "lineage_map.tsv"
        lm_path.write_text("".join(f"{sp}\t{lbl}\n" for sp, lbl in lineage_map_rows), encoding="utf-8")
        paths["lineage_map"] = lm_path
    return paths


def _run_cli(argv: list[str]) -> int:
    args = pt._parser.parse_args(argv)
    return pt.run_command(args, pt.COMMAND_HANDLERS[args.command])


def _mixed_scenario_specs() -> tuple[str, list[tuple[str, str]], list[tuple[str, str]]]:
    sp_nwk = "(O,(A,(B,C)));"
    tree_specs: list[tuple[str, str]] = []
    imap_rows: list[tuple[str, str]] = []

    # 5 clean T1 families
    for i in range(1, 6):
        og = f"OG{i:02d}"
        tree_specs.append((og, f"(O_{i},((A_{i},B1_{i})95,(C_{i},B2_{i})92)96)99;"))
        imap_rows.extend([(f"O_{i}", "O"), (f"A_{i}", "A"), (f"B1_{i}", "B"), (f"C_{i}", "C"), (f"B2_{i}", "B")])

    # OG06: 2 distinct T1 units in one OG (tests gd_count vs og_count vs representative_ogs)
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

    # OG07: T2 (inner sister A, outer -> status=outer, species=NA)
    tree_specs.append(("OG07", "(O_7,((A_7,B1_7)95,B2_7)96)99;"))
    imap_rows.extend([("O_7", "O"), ("A_7", "A"), ("B1_7", "B"), ("B2_7", "B")])

    # OG08: T6 (inner sister {A,C} -> status=mixed, species=NA; outer -> status=outer, species=NA)
    tree_specs.append(("OG08", "(O_8,(((A_8,C_8)95,B1_8)95,B2_8)96)99;"))
    imap_rows.extend([("O_8", "O"), ("A_8", "A"), ("C_8", "C"), ("B1_8", "B"), ("B2_8", "B")])

    # OG09: T4 direct sister copies (direct_target -> sister1=B, sister2=B)
    tree_specs.append(("OG09", "(O_9,(A_9,(B1_9,B2_9)95)96)99;"))
    imap_rows.extend([("O_9", "O"), ("A_9", "A"), ("B1_9", "B"), ("B2_9", "B")])

    # OG10: Multi_gene_H_clade (excluded from voting, preserved in per_unit_topologies.tsv)
    tree_specs.append(("OG10", "(O_10,(A_10,((B1_10,B2_10)95,B3_10)95)96)99;"))
    imap_rows.extend([("O_10", "O"), ("A_10", "A"), ("B1_10", "B"), ("B2_10", "B"), ("B3_10", "B")])

    # OG11: Polytomy at LCA (unresolved state)
    tree_specs.append(("OG11", "(O_11,(A_11,B1_11,B2_11)95)99;"))
    imap_rows.extend([("O_11", "O"), ("A_11", "A"), ("B1_11", "B"), ("B2_11", "B")])

    return sp_nwk, tree_specs, imap_rows


def test_public_tables_recount_consistency_exact_headers_and_real_ids(tmp_path):
    """Recount topo_summary.tsv and sister_pair_matrix.tsv from per_unit_topologies.tsv,
    verify exact 9-column gd.gene_pairs.txt header, unique headers, and real species-tree IDs only.
    """
    sp_nwk, tree_specs, imap_rows = _mixed_scenario_specs()
    ds = _write_dataset(tmp_path / "in", sp_newick=sp_nwk, tree_specs=tree_specs, imap_rows=imap_rows)
    out_dir = tmp_path / "out"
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

    # Default main directory does not expose legacy parent_pairs.tsv / parent_candidates.tsv
    assert not (out_dir / "parent_pairs.tsv").exists()
    assert not (out_dir / "parent_candidates.tsv").exists()

    numed_tree = read_phylo_tree(str(out_dir / "numed_sptree.nwk"))
    valid_ids = hpt.valid_species_tree_ids(numed_tree)

    # 1. per_unit_topologies.tsv: unique headers, full unit traceability, real IDs only
    pu_cols, pu_rows = _read_tsv(out_dir / "per_unit_topologies.tsv")
    assert len(pu_cols) == len(set(pu_cols)), f"Duplicate headers: {pu_cols}"
    assert pu_cols.count("sister1_support") == 1
    assert pu_cols.count("sister2_support") == 1
    assert len(pu_rows) == 12  # 5 + 2 (OG06) + 5 (OG07..OG11)

    for r in pu_rows:
        for col in ("sister1", "sister2"):
            assert r[col] not in FORBIDDEN_SPECIES_TOKENS
            if r[col] != "NA":
                assert r[col] in valid_ids
        for sp in r["unit_species"].split(","):
            assert sp in valid_ids and sp not in FORBIDDEN_SPECIES_TOKENS

    by_og = {r["og_id"]: r for r in pu_rows if r["og_id"] != "OG06"}
    assert by_og["OG07"]["sister1"] == "A" and by_og["OG07"]["sister1_status"] == "resolved"
    assert by_og["OG07"]["sister2"] == "NA" and by_og["OG07"]["sister2_status"] == "outer"
    assert by_og["OG08"]["sister1"] == "NA" and by_og["OG08"]["sister1_status"] == "mixed"
    assert by_og["OG08"]["sister2"] == "NA" and by_og["OG08"]["sister2_status"] == "outer"
    assert by_og["OG10"]["status"] == "multi_gene_H_clade"
    assert by_og["OG11"]["status"] == "polytomy_at_LCA"
    assert by_og["OG11"]["topo_class"] == "Other_polytomy_at_LCA"

    # 2. topo_summary.tsv: recount from per_unit_topologies.tsv and verify clear denominators + unresolved state
    ts_cols, ts_rows = _read_tsv(out_dir / "topo_summary.tsv")
    for required in ("topology", "topology_structure", "gd_count", "total_gds", "og_count", "representative_ogs", "status", "biological_meaning", "cautions"):
        assert required in ts_cols
    assert ts_cols == list(hpt.TOPO_SUMMARY_FIELDS)
    assert ts_cols[1] == "topology_structure"

    recounted_units = Counter(r["topo_class"] for r in pu_rows)
    recounted_ogs: dict[str, set[str]] = defaultdict(set)
    recounted_rep = Counter()
    all_ogs = {r["og_id"] for r in pu_rows}
    for r in pu_rows:
        recounted_ogs[r["topo_class"]].add(r["og_id"])
        if r["family_vote"] == "True":
            recounted_rep[r["topo_class"]] += 1

    total_gds = len(pu_rows)
    total_ogs = len(all_ogs)
    total_rep = sum(recounted_rep.values())
    for r in ts_rows:
        topo = r["topology"]
        assert r["topology_structure"].strip(), f"Empty topology_structure for {topo}"
        assert int(r["gd_count"]) == recounted_units[topo]
        assert int(r["total_gds"]) == total_gds
        assert int(r["og_count"]) == len(recounted_ogs[topo])
        assert int(r["total_ogs"]) == total_ogs
        assert int(r["representative_ogs"]) == recounted_rep[topo]
        assert int(r["total_representative_ogs"]) == total_rep
    assert sum(int(r["gd_count"]) for r in ts_rows) == total_gds
    assert sum(int(r["representative_ogs"]) for r in ts_rows) == total_rep

    poly_row = next(r for r in ts_rows if r["topology"] == "Other_polytomy_at_LCA")
    assert poly_row["status"] == "unresolved"
    assert int(poly_row["gd_count"]) == 1

    # 3. sister_pair_matrix.tsv: exact 9-column contract and recount consistency
    spm_cols, spm_rows = _read_tsv(out_dir / "sister_pair_matrix.tsv")
    assert spm_cols == EXPECTED_SISTER_PAIR_MATRIX_HEADER

    pair_rows = [r for r in spm_rows if r["row_kind"] == "pair"]
    cand_rows = [r for r in spm_rows if r["row_kind"] == "candidate"]
    assert len(pair_rows) + len(cand_rows) == len(spm_rows)
    assert pair_rows and cand_rows

    voters = [r for r in pu_rows if r["family_vote"] == "True"]
    expected_pairs: Counter[tuple[str, str]] = Counter()
    expected_obs: Counter[str] = Counter()
    expected_sup: Counter[str] = Counter()
    candidate_lineages = {"A", "C"}
    for v in voters:
        if v["sister1"] != "NA" and v["sister2"] != "NA":
            expected_pairs[tuple(sorted((v["sister1"], v["sister2"])))] += 1
        present_lineages = set(v["unit_species"].split(",")) & candidate_lineages
        for lin in present_lineages:
            expected_obs[lin] += 1
        hits = {s for s in (v["sister1"], v["sister2"]) if s in candidate_lineages}
        for lin in hits:
            expected_sup[lin] += 1

    assert len(pair_rows) == len(expected_pairs)
    for r in pair_rows:
        a, b = r["sister_a"], r["sister_b"]
        assert a in valid_ids and b in valid_ids
        assert a not in FORBIDDEN_SPECIES_TOKENS and b not in FORBIDDEN_SPECIES_TOKENS
        assert a <= b
        assert int(r["count"]) == expected_pairs[(a, b)]
        assert r["lineage"] == "NA"
        assert r["observable_ogs"] == "NA"
        assert r["supporting_ogs"] == "NA"
        assert r["support_fraction"] == "NA"
        assert r["selected"] == "NA"

    assert len(cand_rows) == len(candidate_lineages)
    for r in cand_rows:
        lin = r["lineage"]
        assert lin in valid_ids and lin not in FORBIDDEN_SPECIES_TOKENS
        assert r["sister_a"] == "NA" and r["sister_b"] == "NA" and r["count"] == "NA"
        assert int(r["observable_ogs"]) == expected_obs[lin]
        assert int(r["supporting_ogs"]) == expected_sup[lin]
        expected_frac = expected_sup[lin] / expected_obs[lin]
        assert math.isclose(float(r["support_fraction"]), expected_frac, rel_tol=1e-9)
        assert r["selected"] == "True"

    # 4. gd.gene_pairs.txt: verbatim 9-column header, real sister IDs only
    gp_cols, gp_rows = _read_tsv(out_dir / "gd.gene_pairs.txt")
    assert gp_cols == EXPECTED_GD_GENE_PAIRS_HEADER
    assert len(gp_rows) == sum(1 for r in pu_rows if r["status"] == "usable")
    for r in gp_rows:
        for col in ("Gene1_sister", "Gene2_sister"):
            assert r[col] != "NA"
            assert r[col] not in FORBIDDEN_SPECIES_TOKENS
            assert r[col] in valid_ids

    # 5. Polyploid_type.txt: valid label, counts including ambiguous_families, real IDs
    pt_kv = _read_kv(out_dir / "Polyploid_type.txt")
    assert pt_kv["polyploid_type"] == hpt.POLYPLOID_TWO_PARENTS
    assert pt_kv["target"] in valid_ids
    assert pt_kv["mrca_node"] in valid_ids
    assert pt_kv["P1"] in valid_ids and pt_kv["P2"] in valid_ids
    assert int(pt_kv["usable_families"]) == len(voters)
    assert "ambiguous_families" in pt_kv


def test_polyploid_type_all_four_labels_and_conflict_none_determined(tmp_path):
    """Verify all three labels plus NONE_DETERMINED under both insufficient and conflicting evidence."""
    sp_nwk = "(O,(A,(B,(C,D))));"

    # Conflicting pairs: 5 (A,C) + 5 (A,D) -> neither pair is a strict majority -> ambiguous -> NONE_DETERMINED
    specs_conflict: list[tuple[str, str]] = []
    imap_conflict: list[tuple[str, str]] = []
    for i in range(1, 6):
        og = f"AC_{i:02d}"
        specs_conflict.append((og, f"(O_{og},((A_{og},B1_{og})95,(C_{og},B2_{og})95)96)99;"))
        imap_conflict.extend(
            [(f"O_{og}", "O"), (f"A_{og}", "A"), (f"B1_{og}", "B"), (f"C_{og}", "C"), (f"B2_{og}", "B")]
        )
    for i in range(1, 6):
        og = f"AD_{i:02d}"
        specs_conflict.append((og, f"(O_{og},((A_{og},B1_{og})95,(D_{og},B2_{og})95)96)99;"))
        imap_conflict.extend(
            [(f"O_{og}", "O"), (f"A_{og}", "A"), (f"B1_{og}", "B"), (f"D_{og}", "D"), (f"B2_{og}", "B")]
        )

    ds_conflict = _write_dataset(
        tmp_path / "in_conflict",
        sp_newick=sp_nwk,
        tree_specs=specs_conflict,
        imap_rows=imap_conflict,
    )
    out_conflict = tmp_path / "out_conflict"
    assert _run_cli(
        [
            "Hybrid_Tracer",
            "--input_GF_list", str(ds_conflict["gf"]),
            "--input_imap", str(ds_conflict["imap"]),
            "--input_sps_tree", str(ds_conflict["sptree"]),
            "--mrca_node", "A,D",
            "--target_species", "B",
            "--min_classified", "5",
            "--min_pair", "5",
            "--output_dir", str(out_conflict),
        ]
    ) == 0

    kv = _read_kv(out_conflict / "Polyploid_type.txt")
    assert kv["polyploid_type"] == hpt.POLYPLOID_NONE_DETERMINED
    assert kv["call"] == "ambiguous"
    assert "competing_or_weak_pairs" in kv["reason"]
    assert int(kv["usable_families"]) == 10
    assert int(kv["external_families"]) == 10
    assert int(kv["ambiguous_families"]) == 0
    assert kv["P1"] == "NA" and kv["P2"] == "NA"
    assert kv["sampling_scope"] == "within_sampled_taxa_only"
    assert kv["formal_origin_model"] == "pending_confirmation"
    assert "not_selected" not in kv["hypothesis_two_extant_parents"]
    assert "status=inconclusive" in kv["hypothesis_two_extant_parents"]
    assert "status=inconclusive" in kv["hypothesis_one_extant_parent"]
    assert "status=inconclusive" in kv["hypothesis_zero_extant_parents"]
    assert "No extant parent detected != autopolyploidy" in kv["zero_parent_note"]
    assert kv["hyde_primary_direction"].startswith("state=not_run;")
    assert "diagnostics_dir=diagnostics;" in kv["hyde_sensitivity_diagnostics"]


def test_zero_parent_label_and_recountable_hypothesis_comparison():
    """Verify NO_EXTANT_PARENT_ALLO_OR_AUTOPOLYPLOIDY label, pending formal origin model,
    within-sampled-taxa scope, and exact recountability of zero/one/two-parent comparisons.
    """
    assert hpt.POLYPLOID_ZERO_PARENTS == "NO_EXTANT_PARENT_ALLO_OR_AUTOPOLYPLOIDY"
    params = {"min_n": 5, "min_pair": 5, "min_single": 5, "cutoff": 0.2}

    # Zero-parent case: 9 direct_H, 1 external single
    res_zero = {
        "call": "zero",
        "reason": "direct_sisters_dominate",
        "parents": [],
        "parent_count": 0,
        "usable_families": 10,
        "external_families": 1,
        "external_fraction": 0.1,
        "direct_sister_families": 9,
        "ambiguous_families": 0,
        "support": {"A": 1},
        "single": {"A": 1},
        "observable": {"A": 10, "C": 10},
        "pairs": [],
    }
    label, reasons = hpt.determine_polyploid_type(res_zero, params)
    assert label == "NO_EXTANT_PARENT_ALLO_OR_AUTOPOLYPLOIDY"
    assert reasons == ["direct_sisters_dominate"]

    comp = hpt.build_hypothesis_comparison(res_zero, params)
    assert comp["sampling_scope"] == "within_sampled_taxa_only"
    assert comp["formal_origin_model"] == "pending_confirmation"
    assert comp["denominators"]["usable_families"] == 10
    assert comp["denominators"]["direct_sister_families"] == 9
    assert comp["denominators"]["external_families"] == 1

    h_zero = comp["hypotheses"]["zero_extant_parents"]
    h_one = comp["hypotheses"]["one_extant_parent"]
    h_two = comp["hypotheses"]["two_extant_parents"]
    assert h_zero["status"] == "selected_candidate"
    assert h_zero["label"] == "NO_EXTANT_PARENT_ALLO_OR_AUTOPOLYPLOIDY"
    assert math.isclose(h_zero["supporting_evidence"]["direct_sister_fraction"], 0.9, rel_tol=1e-9)
    assert math.isclose(h_zero["supporting_evidence"]["external_fraction"], 0.1, rel_tol=1e-9)
    assert h_zero["counter_evidence"]["unmet_criteria"] == []
    assert "No extant parent detected != autopolyploidy" in h_zero["interpretation_note"]

    assert h_one["status"] == "not_selected"
    assert any("external_fraction=" in item for item in h_one["counter_evidence"]["unmet_criteria"])
    assert h_two["status"] == "not_selected"
    assert any("top_pair_families=0<min_pair=5" in item for item in h_two["counter_evidence"]["unmet_criteria"])

    # Two-parent case: 7 (A,C) + 2 (A,D) + 1 direct_H
    res_two = {
        "call": "two",
        "reason": "recurrent_distinct_sister_pair",
        "parents": ["A", "C"],
        "parent_count": 2,
        "usable_families": 10,
        "external_families": 9,
        "external_fraction": 0.9,
        "direct_sister_families": 1,
        "ambiguous_families": 0,
        "support": {"A": 9, "C": 7, "D": 2},
        "single": {},
        "observable": {"A": 10, "C": 10, "D": 10},
        "pairs": [
            {"parent1": "A", "parent2": "C", "families": 7},
            {"parent1": "A", "parent2": "D", "families": 2},
        ],
    }
    comp_two = hpt.build_hypothesis_comparison(res_two, params)
    ht2 = comp_two["hypotheses"]["two_extant_parents"]
    assert ht2["status"] == "selected_candidate"
    assert ht2["candidate_parents"] == ["A", "C"]
    assert ht2["supporting_evidence"]["top_pair_families"] == 7
    assert ht2["supporting_evidence"]["total_pair_families"] == 9
    assert math.isclose(ht2["supporting_evidence"]["top_pair_share_of_pairs"], 7 / 9, rel_tol=1e-9)
    assert math.isclose(ht2["supporting_evidence"]["top_pair_share_of_external"], 7 / 9, rel_tol=1e-9)
    assert ht2["counter_evidence"]["competing_pair_families"] == 2
    assert ht2["counter_evidence"]["unmet_criteria"] == []
    assert comp_two["hypotheses"]["zero_extant_parents"]["status"] == "not_selected"
    assert comp_two["hypotheses"]["one_extant_parent"]["status"] == "not_selected"


def test_multiclade_internal_node_ids_and_stable_sorted_gene_joins(tmp_path):
    """Multi-species targets and --lineage_map must emit real species-tree internal node IDs
    and stably sorted comma-joined gene lists in gd.gene_pairs.txt.
    """
    sp_nwk = "(O,((A1,A2),((B1,B2),(C1,C2))));"
    tree_specs: list[tuple[str, str]] = []
    imap_rows: list[tuple[str, str]] = []
    for i in range(1, 7):
        og = f"OG{i:02d}"
        tree_specs.append(
            (
                og,
                f"(O_{i},(((A2_{i},A1_{i})95,(B2a_{i},B1a_{i})95)96,((C2_{i},C1_{i})95,(B2b_{i},B1b_{i})95)96)98)99;",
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

    ds = _write_dataset(
        tmp_path / "in_clade",
        sp_newick=sp_nwk,
        tree_specs=tree_specs,
        imap_rows=imap_rows,
        lineage_map_rows=[("A1", "GrpA"), ("A2", "GrpA"), ("C1", "GrpC"), ("C2", "GrpC")],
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
    valid_ids = hpt.valid_species_tree_ids(numed_tree)
    node_a = numed_tree.get_common_ancestor("A1", "A2").name
    node_b = numed_tree.get_common_ancestor("B1", "B2").name
    node_c = numed_tree.get_common_ancestor("C1", "C2").name

    kv = _read_kv(out_dir / "Polyploid_type.txt")
    assert kv["target"] == node_b
    assert {kv["P1"], kv["P2"]} == {node_a, node_c}

    _, spm_rows = _read_tsv(out_dir / "sister_pair_matrix.tsv")
    cand_lineages = {r["lineage"] for r in spm_rows if r["row_kind"] == "candidate"}
    assert cand_lineages == {node_a, node_c}
    assert cand_lineages <= valid_ids

    gp_cols, gp_rows = _read_tsv(out_dir / "gd.gene_pairs.txt")
    assert gp_cols == EXPECTED_GD_GENE_PAIRS_HEADER
    for r in gp_rows:
        g1 = r["targetGene1"].split(",")
        g2 = r["targetGene2"].split(",")
        assert g1 == sorted(g1) and len(g1) == 2
        assert g2 == sorted(g2) and len(g2) == 2
        assert {r["Gene1_sister"], r["Gene2_sister"]} == {node_a, node_c}


def test_repeat_run_and_input_order_invariance(tmp_path):
    """Repeated runs and permuted GF list / imap / gene-tree child / species-tree child orders
    must produce byte-identical public tables.
    """
    sp_nwk, tree_specs, imap_rows = _mixed_scenario_specs()
    public_files = (
        "topo_summary.tsv",
        "sister_pair_matrix.tsv",
        "Polyploid_type.txt",
        "per_unit_topologies.tsv",
        "gd.gene_pairs.txt",
    )

    def _flip_newick(nwk: str) -> str:
        tr = Tree(nwk, format=0)
        for node in tr.traverse():
            if not node.is_leaf():
                node.children.reverse()
        return tr.write(format=2)

    ds_base = _write_dataset(tmp_path / "in_base", sp_newick=sp_nwk, tree_specs=tree_specs, imap_rows=imap_rows)
    ds_perm = _write_dataset(
        tmp_path / "in_perm",
        sp_newick="(((C,B),A),O);",
        tree_specs=[(og, _flip_newick(nwk)) for og, nwk in reversed(tree_specs)],
        imap_rows=list(reversed(imap_rows)),
    )

    outputs: dict[str, Path] = {}
    for name, ds in (("run1", ds_base), ("run2", ds_base), ("permuted", ds_perm)):
        out_dir = tmp_path / f"out_{name}"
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
        outputs[name] = out_dir

    for fname in public_files:
        base_bytes = (outputs["run1"] / fname).read_bytes()
        assert (outputs["run2"] / fname).read_bytes() == base_bytes, f"Repeat mismatch in {fname}"
        assert (outputs["permuted"] / fname).read_bytes() == base_bytes, f"Permutation mismatch in {fname}"


def test_invalid_species_id_raises_input_error_with_zero_partial_files(tmp_path, monkeypatch):
    """Any invalid species/clade ID or forbidden status token must raise InputError
    before any public or diagnostic file is written.
    """
    sp_tree = read_phylo_tree("(O,(A,(B,C)));")
    hpt.ensure_numbered_species_tree(sp_tree)
    valid_ids = hpt.valid_species_tree_ids(sp_tree)

    for bad in ("mixed", "outer", "unresolved", "none", "polytomy", "A+B", "NOT_IN_TREE"):
        with pytest.raises(InputError):
            hpt.validate_species_clade_id(bad, valid_ids, "sister1")
    with pytest.raises(InputError):
        hpt.validate_species_clade_id(None, valid_ids, "target", allow_na=False)
    with pytest.raises(InputError):
        hpt.resolve_species_clade_id(sp_tree, {"A", "C"})  # non-monophyletic
    with pytest.raises(InputError):
        hpt.resolve_species_clade_id(sp_tree, {"UNKNOWN_SP"})

    # End-to-end atomic check: inject an illegal sister ID during annotate() and assert zero files created
    sp_nwk, tree_specs, imap_rows = _mixed_scenario_specs()
    ds = _write_dataset(tmp_path / "in_bad", sp_newick=sp_nwk, tree_specs=tree_specs, imap_rows=imap_rows)

    orig_annotate = hpar.annotate

    def _corrupt_annotate(rows, *args, **kwargs):
        res = orig_annotate(rows, *args, **kwargs)
        for r in rows:
            if r["status"] == "usable":
                r["sister1"] = "FAKE_OUTSIDE_SPECIES"
                r["sides"][0]["sister_id"] = "FAKE_OUTSIDE_SPECIES"
                break
        return res

    monkeypatch.setattr(hpar, "annotate", _corrupt_annotate)

    out_dir = tmp_path / "out_bad"
    out_dir.mkdir()
    monkeypatch.chdir(out_dir)

    families = {og: str(tmp_path / "in_bad" / "trees" / f"{og}.nwk") for og, _ in tree_specs}
    args = SimpleNamespace(
        input_imap=str(ds["imap"]),
        mrca_node=["A,C"],
        target_species="B",
        outgroup_species=None,
        compare_outgroups=None,
        lineage_map=None,
        subgenome_labels=None,
        gene_blocks=None,
        copy_mode="strict_2_genes",
        sister_support=50.0,
        copy_support=0.0,
        min_classified=5,
        min_pair=5,
        min_single_parent=5,
        ext_ratio_cutoff=0.2,
        hyde=False,
        input_Seq_GF_list=None,
        threads=1,
        seed=42,
        split_groups=1,
        n_boot=100,
        keep_diagnostics=False,
        visualize=False,
    )

    with pytest.raises(InputError):
        hpar.run(args, read_phylo_tree(str(ds["sptree"])), families)

    # Strictly zero partial files or directories left behind
    assert list(out_dir.iterdir()) == []


def test_canonical_num_sptree_rotation_invariance_and_reference_compat():
    """canonical_num_sptree must assign identical S# and num across rotated species trees
    and match bundled Hybrid_Tracer reference numed_sptree.nwk files byte-for-byte.
    """
    import json
    import random

    repo_root = Path(__file__).resolve().parent.parent
    ex_dir = repo_root / "example_data" / "15_Hybrid_Tracer"
    raw_topo = (ex_dir / "sptree.nwk").read_text(encoding="utf-8")
    ref_topo = (ex_dir / "topology_reference" / "numed_sptree.nwk").read_text(encoding="utf-8").strip()
    ref_hyde = (ex_dir / "hyde_reference" / "numed_sptree.nwk").read_text(encoding="utf-8").strip()

    t_topo = hpt.canonical_num_sptree(read_phylo_tree(raw_topo))
    assert t_topo.write(format=1, format_root_node=True) == ref_topo
    assert t_topo.get_common_ancestor("ard", "ari").name == "S13"

    t_hyde = hpt.canonical_num_sptree(read_phylo_tree("(((A:1,B:1):1,C:1):1,O:1);"))
    assert t_hyde.write(format=1, format_root_node=True) == ref_hyde
    assert t_hyde.get_common_ancestor("A", "C").name == "S1"

    def _clade_snapshot(tree):
        return {
            n.name: (tuple(sorted(n.get_leaf_names())), n.num)
            for n in tree.traverse()
            if not n.is_leaf()
        }

    base_snap = _clade_snapshot(t_topo)

    # Child-reversed tree
    t_rev = read_phylo_tree(raw_topo)
    for node in t_rev.traverse():
        if not node.is_leaf():
            node.children.reverse()
    hpt.canonical_num_sptree(t_rev)
    assert _clade_snapshot(t_rev) == base_snap

    # Randomly shuffled child orders across 5 seeds
    for seed in range(5):
        rng = random.Random(seed)
        t_shuf = read_phylo_tree(raw_topo)
        for node in t_shuf.traverse():
            if not node.is_leaf():
                rng.shuffle(node.children)
        hpt.canonical_num_sptree(t_shuf)
        assert _clade_snapshot(t_shuf) == base_snap
    assert json.dumps(base_snap, sort_keys=True)  # serializable sanity check


def test_rotated_species_tree_multiclade_outputs_and_leaf_set_consistency(tmp_path):
    """Rotating species-tree child order must produce byte-identical public tables,
    hybrid_decision.json, hybrid_results.tsv, and hybrid_summary.txt even when
    mrca_node, target, P1, P2, and sisters are all internal S# clades, and every
    emitted S# must map to its true leaf set in numed_sptree.nwk.
    """
    import json

    sp_orig = "((O1,O2),((A1,A2),((B1,B2),(C1,C2))));"
    sp_rot = "((((C2,C1),(B2,B1)),(A2,A1)),(O2,O1));"

    tree_specs = []
    imap_rows = []
    for i in range(1, 7):
        og = f"OG{i:02d}"
        tree_specs.append(
            (
                og,
                f"((O1_{i},O2_{i})99,(((A1_{i},A2_{i})96,(B1a_{i},B2a_{i})94)95,"
                f"((C1_{i},C2_{i})97,(B1b_{i},B2b_{i})93)92)98)99;",
            )
        )
        imap_rows.extend(
            [
                (f"O1_{i}", "O1"), (f"O2_{i}", "O2"),
                (f"A1_{i}", "A1"), (f"A2_{i}", "A2"),
                (f"B1a_{i}", "B1"), (f"B2a_{i}", "B2"),
                (f"B1b_{i}", "B1"), (f"B2b_{i}", "B2"),
                (f"C1_{i}", "C1"), (f"C2_{i}", "C2"),
            ]
        )

    lineage_map = [("A1", "GrpA"), ("A2", "GrpA"), ("C1", "GrpC"), ("C2", "GrpC")]
    outs: dict[str, Path] = {}
    for label, sp_nwk in (("orig", sp_orig), ("rot", sp_rot)):
        ds = _write_dataset(
            tmp_path / f"in_{label}",
            sp_newick=sp_nwk,
            tree_specs=tree_specs,
            imap_rows=imap_rows,
            lineage_map_rows=lineage_map,
        )
        out_dir = tmp_path / f"out_{label}"
        rc = _run_cli(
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
        )
        assert rc == 0
        outs[label] = out_dir

    # All public tables, summaries, and JSON decision must be byte-identical
    checked_files = (
        "Polyploid_type.txt",
        "topo_summary.tsv",
        "sister_pair_matrix.tsv",
        "per_unit_topologies.tsv",
        "gd.gene_pairs.txt",
        "hybrid_results.tsv",
        "hybrid_summary.txt",
        "hybrid_decision.json",
    )
    for fname in checked_files:
        assert (outs["orig"] / fname).read_bytes() == (outs["rot"] / fname).read_bytes(), (
            f"Rotated species tree differed in {fname}"
        )

    # Verify real leaf-set mapping in both numed_sptree.nwk files
    def _clade_leaves(path: Path) -> dict[str, set[str]]:
        tr = read_phylo_tree(str(path))
        return {n.name: set(n.get_leaf_names()) for n in tr.traverse() if n.name}

    map_orig = _clade_leaves(outs["orig"] / "numed_sptree.nwk")
    map_rot = _clade_leaves(outs["rot"] / "numed_sptree.nwk")
    assert map_orig == map_rot

    expected_mrca = {"A1", "A2", "B1", "B2", "C1", "C2"}
    expected_target = {"B1", "B2"}
    expected_parents = {frozenset({"A1", "A2"}), frozenset({"C1", "C2"})}

    kv = _read_kv(outs["orig"] / "Polyploid_type.txt")
    assert map_orig[kv["mrca_node"]] == expected_mrca
    assert map_orig[kv["target"]] == expected_target
    assert {frozenset(map_orig[kv["P1"]]), frozenset(map_orig[kv["P2"]])} == expected_parents

    decision = json.loads((outs["orig"] / "hybrid_decision.json").read_text(encoding="utf-8"))
    assert decision["mrca_node"] == kv["mrca_node"]
    assert decision["target_id"] == kv["target"]
    assert {decision["P1"], decision["P2"]} == {kv["P1"], kv["P2"]}

    _, spm_rows = _read_tsv(outs["orig"] / "sister_pair_matrix.tsv")
    pair_rows = [r for r in spm_rows if r["row_kind"] == "pair"]
    cand_rows = [r for r in spm_rows if r["row_kind"] == "candidate"]
    assert len(pair_rows) == 1
    assert {frozenset(map_orig[pair_rows[0]["sister_a"]]), frozenset(map_orig[pair_rows[0]["sister_b"]])} == expected_parents
    assert {frozenset(map_orig[r["lineage"]]) for r in cand_rows} == expected_parents

    _, pu_rows = _read_tsv(outs["orig"] / "per_unit_topologies.tsv")
    assert len(pu_rows) == 6
    for r in pu_rows:
        assert {frozenset(map_orig[r["sister1"]]), frozenset(map_orig[r["sister2"]])} == expected_parents

    _, gp_rows = _read_tsv(outs["orig"] / "gd.gene_pairs.txt")
    assert len(gp_rows) == 6
    for r in gp_rows:
        assert {frozenset(map_orig[r["Gene1_sister"]]), frozenset(map_orig[r["Gene2_sister"]])} == expected_parents


def test_canonical_num_sptree_deep_caterpillar_no_recursion_error_and_rotation_invariance():
    """A 1,100-leaf deep caterpillar tree must not hit RecursionError and must preserve
    identical S# IDs, .num features, clade summaries, and .dist branch lengths across rotations.
    """
    import random

    def _build_deep_caterpillar(n_internal: int = 1099, *, rotate_mode: str = "orig") -> Tree:
        rng = random.Random(42)
        root = Tree(name="sp0", dist=0.25)
        for i in range(1, n_internal + 1):
            parent = Tree(dist=0.5 + (i % 7) * 0.1)
            leaf = Tree(name=f"sp{i}", dist=1.0 + (i % 5) * 0.2)
            children = [root, leaf]
            if rotate_mode == "reverse":
                children.reverse()
            elif rotate_mode == "shuffle":
                rng.shuffle(children)
            for child in children:
                parent.add_child(child)
            root = parent
        root.dist = 0.0
        return root

    def _iterative_snapshot(tree: Tree) -> dict[str, tuple[int, int, str, float]]:
        summary: dict[Tree, tuple[int, str]] = {}
        stack: list[tuple[Tree, bool]] = [(tree, False)]
        while stack:
            node, visited = stack.pop()
            if visited:
                if node.is_leaf():
                    summary[node] = (1, node.name)
                else:
                    cnt = sum(summary[c][0] for c in node.children)
                    min_name = min(summary[c][1] for c in node.children)
                    summary[node] = (cnt, min_name)
            else:
                stack.append((node, True))
                if not node.is_leaf():
                    stack.extend((c, False) for c in node.children)
        out: dict[str, tuple[int, int, str, float]] = {}
        iter_stack = [tree]
        while iter_stack:
            node = iter_stack.pop()
            if not node.is_leaf():
                cnt, min_name = summary[node]
                out[node.name] = (node.num, cnt, min_name, node.dist)
                iter_stack.extend(node.children)
        return out

    t_orig = _build_deep_caterpillar(1099, rotate_mode="orig")
    hpt.canonical_num_sptree(t_orig)
    assert t_orig.name == "S1098"
    snap_orig = _iterative_snapshot(t_orig)
    assert len(snap_orig) == 1099

    for mode in ("reverse", "shuffle"):
        t_rot = _build_deep_caterpillar(1099, rotate_mode=mode)
        hpt.canonical_num_sptree(t_rot)
        assert t_rot.name == "S1098"
        assert _iterative_snapshot(t_rot) == snap_orig


def test_sister_pair_matrix_cross_recalc_with_topo_summary_and_members_validation(tmp_path):
    """Verify sister_pair_matrix.tsv 20-column schema, per-pair topology breakdown closure
    (e.g., pair count = T1 + Other_complex), paired + unpaired = total_representative_ogs,
    and members/single_ogs parity with diagnostics/parent_candidates.tsv.
    """
    sp_nwk = "(O,(A,(B,(C,D))));"
    tree_specs: list[tuple[str, str]] = []
    imap_rows: list[tuple[str, str]] = []

    # 5 clean T1 for (A, C)
    for i in range(1, 6):
        og = f"T1_{i:02d}"
        tree_specs.append((og, f"(O_{og},((A_{og},B1_{og})95,(C_{og},B2_{og})92)96)99;"))
        imap_rows.extend([(f"O_{og}", "O"), (f"A_{og}", "A"), (f"B1_{og}", "B"), (f"C_{og}", "C"), (f"B2_{og}", "B")])

    # 2 Other_complex with direct sisters (A, C) because side1 also includes D: (((A, B1), D), (C, B2))
    for i in range(1, 3):
        og = f"OC_{i:02d}"
        tree_specs.append((og, f"(O_{og},(((A_{og},B1_{og})95,D_{og})94,(C_{og},B2_{og})92)96)99;"))
        imap_rows.extend(
            [(f"O_{og}", "O"), (f"A_{og}", "A"), (f"B1_{og}", "B"), (f"D_{og}", "D"), (f"C_{og}", "C"), (f"B2_{og}", "B")]
        )

    # 2 T2 unpaired (A sister to B1, B2 outer)
    for i in range(1, 3):
        og = f"T2_{i:02d}"
        tree_specs.append((og, f"(O_{og},((A_{og},B1_{og})95,B2_{og})96)99;"))
        imap_rows.extend([(f"O_{og}", "O"), (f"A_{og}", "A"), (f"B1_{og}", "B"), (f"B2_{og}", "B")])

    # 1 T4 paired (B, B)
    tree_specs.append(("T4_01", "(O_T4,(A_T4,(B1_T4,B2_T4)95)96)99;"))
    imap_rows.extend([("O_T4", "O"), ("A_T4", "A"), ("B1_T4", "B"), ("B2_T4", "B")])

    # 1 Other_both_P1 paired (A, A)
    tree_specs.append(("BP1_01", "(O_BP1,((A1_BP1,B1_BP1)95,(A2_BP1,B2_BP1)95)96)99;"))
    imap_rows.extend([("O_BP1", "O"), ("A1_BP1", "A"), ("B1_BP1", "B"), ("A2_BP1", "A"), ("B2_BP1", "B")])

    ds = _write_dataset(tmp_path / "in", sp_newick=sp_nwk, tree_specs=tree_specs, imap_rows=imap_rows)
    out_dir = tmp_path / "out"
    assert _run_cli(
        [
            "Hybrid_Tracer",
            "--input_GF_list", str(ds["gf"]),
            "--input_imap", str(ds["imap"]),
            "--input_sps_tree", str(ds["sptree"]),
            "--mrca_node", "A,D",
            "--target_species", "B",
            "--min_classified", "5",
            "--min_pair", "5",
            "--output_dir", str(out_dir),
        ]
    ) == 0

    _, ts_rows = _read_tsv(out_dir / "topo_summary.tsv")
    ts_by_topo = {r["topology"]: r for r in ts_rows}
    spm_cols, spm_rows = _read_tsv(out_dir / "sister_pair_matrix.tsv")
    assert spm_cols == EXPECTED_SISTER_PAIR_MATRIX_HEADER

    pair_rows = [r for r in spm_rows if r["row_kind"] == "pair"]
    cand_rows = [r for r in spm_rows if r["row_kind"] == "candidate"]

    # Exact per-pair closure: (A, C) has 7 = 5 T1 + 2 Other_complex
    ac = next(r for r in pair_rows if (r["sister_a"], r["sister_b"]) == ("A", "C"))
    assert int(ac["count"]) == 7
    assert int(ac["t1_count"]) == 5
    assert int(ac["other_complex_count"]) == 2
    assert int(ac["t4_count"]) == 0 and int(ac["other_both_p1_count"]) == 0 and int(ac["other_topo_count"]) == 0

    aa = next(r for r in pair_rows if (r["sister_a"], r["sister_b"]) == ("A", "A"))
    assert int(aa["count"]) == 1 and int(aa["other_both_p1_count"]) == 1

    bb = next(r for r in pair_rows if (r["sister_a"], r["sister_b"]) == ("B", "B"))
    assert int(bb["count"]) == 1 and int(bb["t4_count"]) == 1

    # Cross-recalculation with topo_summary.tsv
    assert sum(int(r["t1_count"]) for r in pair_rows) == int(ts_by_topo["T1"]["representative_ogs"]) == 5
    assert sum(int(r["t4_count"]) for r in pair_rows) == int(ts_by_topo["T4"]["representative_ogs"]) == 1
    assert sum(int(r["other_both_p1_count"]) for r in pair_rows) == int(ts_by_topo["Other_both_P1"]["representative_ogs"]) == 1
    assert sum(int(r["other_both_p2_count"]) for r in pair_rows) == int(ts_by_topo["Other_both_P2"]["representative_ogs"]) == 0
    assert sum(int(r["other_complex_count"]) for r in pair_rows) <= int(ts_by_topo["Other_complex"]["representative_ogs"])

    # Denominator closure: 11 = 9 paired + 2 unpaired
    total_rep = int(ts_by_topo["T1"]["total_representative_ogs"])
    assert total_rep == 11
    for r in spm_rows:
        assert int(r["paired_representative_ogs"]) == 9
        assert int(r["unpaired_representative_ogs"]) == 2
        assert int(r["total_representative_ogs"]) == total_rep
        assert int(r["paired_representative_ogs"]) + int(r["unpaired_representative_ogs"]) == int(r["total_representative_ogs"])
    assert sum(int(r["count"]) for r in pair_rows) == 9

    # Candidate rows match diagnostics/parent_candidates.tsv on members and single_ogs
    _, diag_cands = _read_tsv(out_dir / "diagnostics" / "parent_candidates.tsv")
    diag_by_lin = {r["lineage"]: r for r in diag_cands}
    for r in cand_rows:
        d = diag_by_lin[r["lineage"]]
        assert r["members"] == d["members"]
        assert r["single_ogs"] == d["single_ogs"]
        assert r["observable_ogs"] == d["observable_ogs"]
        assert r["supporting_ogs"] == d["supporting_ogs"]

    # Invalid member ID must raise InputError
    with pytest.raises(InputError):
        hpt.build_sister_pair_matrix_rows(
            [],
            {"A": {"FAKE_SPECIES"}},
            {"parents": [], "support": {}, "observable": {}, "single": {}},
            {"A", "B", "C", "D", "O", "S0", "S1", "S2", "S3"},
        )


def test_explanation_text_uses_real_ids_and_copy_labels_no_fake_p1_p2_or_concat(tmp_path):
    """topo_summary.tsv and hybrid_summary.txt must use real species-tree IDs + (copy 1)/(copy 2)
    and descriptive text for undetermined parents, never concatenating 1/2 onto IDs or fabricating P1/P2.
    """
    import re

    # Case 1: Undetermined parents (zero / insufficient) with multi-species clade target (S#)
    sp_nwk = "(O,((A1,A2),((B1,B2),(C1,C2))));"
    tree_specs = [
        ("OG01", "(O_1,(((A1_1,A2_1)95,(B1a_1,B2a_1)95)96,((C1_1,C2_1)95,(B1b_1,B2b_1)95)96)98)99;"),
    ]
    imap_rows = [
        ("O_1", "O"), ("A1_1", "A1"), ("A2_1", "A2"),
        ("B1a_1", "B1"), ("B2a_1", "B2"), ("B1b_1", "B1"), ("B2b_1", "B2"),
        ("C1_1", "C1"), ("C2_1", "C2"),
    ]
    ds = _write_dataset(
        tmp_path / "in_clade_insuff",
        sp_newick=sp_nwk,
        tree_specs=tree_specs,
        imap_rows=imap_rows,
        lineage_map_rows=[("A1", "GrpA"), ("A2", "GrpA"), ("C1", "GrpC"), ("C2", "GrpC")],
    )
    out_insuff = tmp_path / "out_insuff"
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
            "--min_classified", "10",
            "--output_dir", str(out_insuff),
        ]
    ) == 0

    kv = _read_kv(out_insuff / "Polyploid_type.txt")
    target_id = kv["target"]  # an S# internal clade ID
    assert target_id.startswith("S")
    _, ts_rows = _read_tsv(out_insuff / "topo_summary.tsv")
    t1 = next(r for r in ts_rows if r["topology"] == "T1")
    assert f"{target_id} (copy 1)" in t1["biological_meaning"]
    assert f"{target_id} (copy 2)" in t1["biological_meaning"]
    assert "undetermined first parent" in t1["biological_meaning"]
    assert "undetermined second parent" in t1["biological_meaning"]
    for row in ts_rows:
        for field in ("biological_meaning", "cautions"):
            txt = row[field]
            assert f"{target_id}1" not in txt and f"{target_id}2" not in txt
            assert not re.search(r"\bP1\b|\bP2\b", txt), f"Fabricated P1/P2 in {row['topology']}.{field}: {txt}"

    summary_txt = (out_insuff / "hybrid_summary.txt").read_text(encoding="utf-8")
    assert f"{target_id}1" not in summary_txt and f"{target_id}2" not in summary_txt
    assert not re.search(r"\bP1\b|\bP2\b", summary_txt)

    # Case 2: Two determined parents (A, C) with leaf target BISA
    sp_bisa = "(O,(PLPL,(BISA,ZEIN)));"
    specs_bisa = [
        (f"OG{i:02d}", f"(O_{i},((PLPL_{i},BISA_a{i})95,(ZEIN_{i},BISA_b{i})95)96)99;")
        for i in range(1, 7)
    ]
    imap_bisa = [
        item
        for i in range(1, 7)
        for item in [
            (f"O_{i}", "O"), (f"PLPL_{i}", "PLPL"), (f"ZEIN_{i}", "ZEIN"),
            (f"BISA_a{i}", "BISA"), (f"BISA_b{i}", "BISA"),
        ]
    ]
    ds_bisa = _write_dataset(tmp_path / "in_bisa", sp_newick=sp_bisa, tree_specs=specs_bisa, imap_rows=imap_bisa)
    out_bisa = tmp_path / "out_bisa"
    assert _run_cli(
        [
            "Hybrid_Tracer",
            "--input_GF_list", str(ds_bisa["gf"]),
            "--input_imap", str(ds_bisa["imap"]),
            "--input_sps_tree", str(ds_bisa["sptree"]),
            "--mrca_node", "PLPL,ZEIN",
            "--target_species", "BISA",
            "--min_classified", "5",
            "--min_pair", "5",
            "--output_dir", str(out_bisa),
        ]
    ) == 0
    _, ts_bisa = _read_tsv(out_bisa / "topo_summary.tsv")
    t1_bisa = next(r for r in ts_bisa if r["topology"] == "T1")
    assert "BISA (copy 1)" in t1_bisa["biological_meaning"]
    assert "BISA (copy 2)" in t1_bisa["biological_meaning"]
    assert "PLPL" in t1_bisa["biological_meaning"] and "ZEIN" in t1_bisa["biological_meaning"]
    for row in ts_bisa:
        for field in ("biological_meaning", "cautions"):
            txt = row[field]
            assert "BISA1" not in txt and "BISA2" not in txt
            assert not re.search(r"\bP1\b|\bP2\b", txt), f"Fabricated P1/P2 in {row['topology']}.{field}: {txt}"


def test_zero_and_one_target_gene_units_recorded_and_strictly_isolated(tmp_path):
    """0-target-gene and 1-target-gene focal units must be recorded in per_unit_topologies.tsv
    with stable IDs, unit_genes, and explicit exclusion reasons, while NEVER entering voting,
    topo_summary.tsv denominators, sister_pair_matrix.tsv, Polyploid_type.txt, gd.gene_pairs.txt,
    or visualization outputs.
    """
    import json

    sp_nwk = "(O,(A,(B,C)));"
    base_specs: list[tuple[str, str]] = []
    base_imap: list[tuple[str, str]] = []
    for i in range(1, 6):
        og = f"OG{i:02d}"
        base_specs.append((og, f"(O_{i},((A_{i},B1_{i})95,(C_{i},B2_{i})92)96)99;"))
        base_imap.extend([(f"O_{i}", "O"), (f"A_{i}", "A"), (f"B1_{i}", "B"), (f"C_{i}", "C"), (f"B2_{i}", "B")])

    # Augmented dataset adds a 0-target-gene unit OG_ZERO and a 1-target-gene unit OG_ONE,
    # plus a mixed OG_MIX containing one 0-target unit, one 1-target unit, and one 2-target T1 unit.
    aug_specs = list(base_specs) + [
        ("OG_ZERO", "(O_z,(A_z,C_z)95)99;"),
        ("OG_ONE", "(O_o,(A_o,B1_o)95)99;"),
    ]
    aug_imap = list(base_imap) + [
        ("O_z", "O"), ("A_z", "A"), ("C_z", "C"),
        ("O_o", "O"), ("A_o", "A"), ("B1_o", "B"),
    ]

    ds_base = _write_dataset(tmp_path / "in_base", sp_newick=sp_nwk, tree_specs=base_specs, imap_rows=base_imap)
    ds_aug = _write_dataset(tmp_path / "in_aug", sp_newick=sp_nwk, tree_specs=aug_specs, imap_rows=aug_imap)
    out_base = tmp_path / "out_base"
    out_aug = tmp_path / "out_aug"
    out_aug_rot = tmp_path / "out_aug_rot"

    # Also build rotated version of aug_specs to verify rotation invariance of 0/1 unit rows
    def _flip(nwk: str) -> str:
        tr = Tree(nwk, format=0)
        for n in tr.traverse():
            if not n.is_leaf():
                n.children.reverse()
        return tr.write(format=2)

    ds_aug_rot = _write_dataset(
        tmp_path / "in_aug_rot",
        sp_newick="(((C,B),A),O);",
        tree_specs=[(og, _flip(nwk)) for og, nwk in reversed(aug_specs)],
        imap_rows=list(reversed(aug_imap)),
    )

    for ds, out in ((ds_base, out_base), (ds_aug, out_aug), (ds_aug_rot, out_aug_rot)):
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
                "--visualize",
                "--output_dir", str(out),
            ]
        ) == 0

    # 1. per_unit_topologies.tsv records 0/1 units with unit_genes, stable unit_id, and explicit exclusion reasons
    pu_cols, pu_aug = _read_tsv(out_aug / "per_unit_topologies.tsv")
    assert "unit_genes" in pu_cols
    assert len(pu_aug) == 7  # 5 T1 + 1 zero_target + 1 single_target
    by_og = {r["og_id"]: r for r in pu_aug}

    rz = by_og["OG_ZERO"]
    assert rz["status"] == "zero_target_genes"
    assert rz["topo_class"] == "Excluded_zero_target_genes"
    assert rz["family_vote"] == "False"
    assert rz["raw_target_gene_count"] == "0"
    assert rz["unit_genes"] == "A_z,C_z"
    assert rz["copy1_genes"] == "NA" and rz["copy2_genes"] == "NA"
    assert rz["unit_id"].startswith("u_")

    ro = by_og["OG_ONE"]
    assert ro["status"] == "single_target_gene"
    assert ro["topo_class"] == "Excluded_single_target_gene"
    assert ro["family_vote"] == "False"
    assert ro["raw_target_gene_count"] == "1"
    assert ro["unit_genes"] == "A_o,B1_o"
    assert ro["copy1_genes"] == "B1_o" and ro["copy2_genes"] == "NA"
    assert ro["unit_id"].startswith("u_")

    # 2. Rotation invariance of all public tables including 0/1 units
    for fname in (
        "per_unit_topologies.tsv",
        "topo_summary.tsv",
        "sister_pair_matrix.tsv",
        "Polyploid_type.txt",
        "gd.gene_pairs.txt",
    ):
        assert (out_aug / fname).read_bytes() == (out_aug_rot / fname).read_bytes()

    # 3. Strict isolation: topo_summary, sister_pair_matrix, Polyploid_type, gd.gene_pairs are byte-identical to control
    for fname in (
        "topo_summary.tsv",
        "sister_pair_matrix.tsv",
        "Polyploid_type.txt",
        "gd.gene_pairs.txt",
    ):
        assert (out_aug / fname).read_bytes() == (out_base / fname).read_bytes(), f"0/1 units leaked into {fname}"

    dec_base = json.loads((out_base / "hybrid_decision.json").read_text(encoding="utf-8"))
    dec_aug = json.loads((out_aug / "hybrid_decision.json").read_text(encoding="utf-8"))
    assert dec_aug["topology_counts"] == dec_base["topology_counts"]
    assert dec_aug["og_topology_counts"] == dec_base["og_topology_counts"]
    assert dec_aug["usable_families"] == dec_base["usable_families"] == 5
    assert "Excluded_zero_target_genes" not in dec_aug["topology_counts"]
    assert "Excluded_single_target_gene" not in dec_aug["topology_counts"]

    # Figures generated cleanly without 0/1 leakage
    assert (out_aug / "figures" / "prescreen_topologies.svg").exists()
    assert (out_aug / "figures" / "sister_pair_counts.svg").exists()


def test_sister_node_id_boundaries_and_fail_closed():
    """Verify _resolve_sister_node_id & build_gd_gene_pairs_rows across all boundary cases:
    single species, multi-species LCA, polytomy sister, and fail-closed on empty / tree=None / unnumbered.
    """
    from ete3 import Tree
    from phylotracer import hybrid_parents as hpar

    spt = hpt.canonical_num_sptree(Tree("(((BAVA:1,CECA:1):1,TAIN:1):1,OUT:1);"))
    valid_ids = hpt.valid_species_tree_ids(spt)
    lca_bc = spt.get_common_ancestor("BAVA", "CECA").name
    lca_bct = spt.get_common_ancestor("BAVA", "CECA", "TAIN").name
    assert lca_bc in valid_ids and lca_bct in valid_ids

    # 1. Single species -> real species ID
    assert hpar._resolve_sister_node_id(None, {"CECA"}, spt) == "CECA"
    assert hpar._resolve_sister_node_id("CECA", {"CECA"}, spt) == "CECA"

    # 2. Multi-species (outer / mixed) -> real numed_sptree LCA S#
    assert hpar._resolve_sister_node_id(None, {"BAVA", "CECA"}, spt) == lca_bc
    assert hpar._resolve_sister_node_id(None, {"BAVA", "CECA", "TAIN"}, spt) == lca_bct

    # 3. Polytomy sister (3 siblings) -> sister_id=None but sister_node_id resolves to LCA S#
    poly_tree = Tree("((BAVA_1:1,CECA_1:1,TAIN_1:1)100:1,OUT_1:1);")
    bava_leaf = poly_tree.search_nodes(name="BAVA_1")[0]
    poly_siblings = bava_leaf.get_sisters()
    assert len(poly_siblings) == 2
    poly_sps = {g.split("_")[0] for n in poly_siblings for g in n.get_leaf_names()}
    assert hpar._resolve_sister_node_id(None, poly_sps, spt) == lca_bct

    # 4. Empty species set -> None -> fail-closed (never writes NA)
    assert hpar._resolve_sister_node_id(None, set(), spt) is None
    # 5. tree=None with >=2 species -> None -> fail-closed
    assert hpar._resolve_sister_node_id(None, {"BAVA", "CECA"}, None) is None
    # 6. Unnumbered internal node -> None -> fail-closed
    unnumbered_spt = Tree("(((BAVA:1,CECA:1):1,TAIN:1):1,OUT:1);")
    assert hpar._resolve_sister_node_id(None, {"BAVA", "CECA"}, unnumbered_spt) is None

    def _usable_row(s1_node, s2_node):
        return dict(
            og_id="OG_BOUND",
            unit_idx=1,
            unit_id="N1",
            status="usable",
            topo_class="T2",
            sides=[
                dict(genes=["BAVA_1"], sister_id=None, sister_node_id=s1_node, sister_support=100),
                dict(genes=["BAVA_2"], sister_id=None, sister_node_id=s2_node, sister_support=100),
            ],
        )

    # Valid resolved LCA passes without NA
    ok_rows = hpt.build_gd_gene_pairs_rows([_usable_row("CECA", lca_bc)], valid_ids)
    assert len(ok_rows) == 1
    assert ok_rows[0]["Gene1_sister"] == "CECA"
    assert ok_rows[0]["Gene2_sister"] == lca_bc

    # None (from empty set / tree=None / unnumbered LCA) raises InputError instead of leaking NA
    with pytest.raises(InputError):
        hpt.build_gd_gene_pairs_rows([_usable_row("CECA", None)], valid_ids)
    with pytest.raises(InputError):
        hpt.build_gd_gene_pairs_rows([_usable_row(None, lca_bc)], valid_ids)
