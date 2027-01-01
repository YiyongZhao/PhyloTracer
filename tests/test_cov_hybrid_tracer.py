"""Hybrid_Tracer: helper functions on hand-checked trees and matrices, and the command on the example.

The example (5 gene families, example_data/15_Hybrid_Tracer) is run with a gene
map reduced to the genes of these families (the bundled map has 0.94 M lines).
Reference outputs of the full run: 348 GD events at S13 (272, outgroup MED),
S14 (47, CEC), S15 (19, CUC), S25 (10, CER); HyDe triples only at S13 (3, one
passing the filter).
"""

import csv
import math
import os

import pandas as pd
import pytest
from ete3 import PhyloTree, Tree

import phylotracer.Hybrid_Tracer as ht
from phylotracer.Hybrid_Tracer import (
    clean_matrix_by_dash_count,
    count_elements_in_lists,
    create_fasta_dict,
    get_dynamic_basal_set_for_gd,
    get_outgroup_gene,
    get_outgroup_species_candidates_for_gd_node,
    get_outsps_min_distance_gene,
    get_process_gd_clade,
    get_sister_nodes,
    filter_hyde_results,
    hyde_result_shape_ok,
    matrix_to_phy,
    normalize_requested_outgroup_species,
    process_one_gd,
    run_hyde_from_matrix_integrated,
    write_event_assignment_report,
    write_out,
    write_summary_report,
    write_unified_gene_matrix_csv,
)

from _cov_helpers import example, run

EX = "15_Hybrid_Tracer"
HYDE_KEYS = ["Zscore", "Pvalue", "Gamma", "AAAA", "AAAB", "AABA", "AABB", "AABC", "ABAA", "ABAB",
             "ABAC", "ABBA", "BAAA", "ABBC", "CABC", "BACA", "BCAA", "ABCD"]


# ---------------------------------------------------------------- tree helpers

def test_fasta_records_are_keyed_by_renamed_ids_and_unknown_records_skipped(tmp_path):
    fasta = tmp_path / "a.fas"
    fasta.write_text(">g1\nAC-T\n>g2\nGG\n>unknown\nTTTT\n")
    assert create_fasta_dict(str(fasta), {"g1": "V1_1", "g2": "V2_1"}) == {"V1_1": "AC-T", "V2_1": "GG"}


SPTREE = "((A,B),(C,(D,E)));"


@pytest.mark.parametrize("species, expected", [
    ({"A", "C"}, {"A", "B"}),        # both root children present: the smaller one
    ({"C", "D"}, {"C"}),             # only the right child: recurse into (C,(D,E))
    ({"D", "E"}, {"D"}),             # down to (D,E): equal sizes, the first child
    ({"Z"}, set()),                  # species not in the tree
])
def test_dynamic_basal_set(species, expected):
    assert get_dynamic_basal_set_for_gd(species, Tree(SPTREE)) == expected


def test_dynamic_basal_set_of_a_single_leaf_tree():
    assert get_dynamic_basal_set_for_gd({"A"}, Tree("A;")) == {"A"}


GENE_TREE = "((((A_1:1,B_1:1):1,(A_2:1,B_2:1):1)d:1,(C_1:1,C_2:3):1):1,(D_1:5,C_3:0.5):1);"


def test_sister_nodes_up_to_the_root():
    t = Tree(GENE_TREE, format=1)
    d = t & "d"
    sisters = get_sister_nodes(d)
    assert [sorted(s.get_leaf_names()) for s in sisters] == [["C_1", "C_2"], ["C_3", "D_1"]]
    assert get_sister_nodes(t) == []


@pytest.mark.parametrize("species, expected", [
    # C_1 at distance 3 beats C_3 (3.5) and C_2 (5)
    ("C", "C_1"),
    ("D", "D_1"),
    ("E", None),
    # genes inside the GD clade are never outgroups
    ("A", None),
])
def test_outgroup_gene_is_the_nearest_gene_of_the_species_in_sister_lineages(species, expected):
    t = Tree(GENE_TREE, format=1)
    assert get_outgroup_gene(t & "d", species) == expected


def test_nearest_gene_of_a_species_below_a_node():
    t = Tree(GENE_TREE, format=1)
    # from the root: C_3 1.5, C_1 3, C_2 5
    assert get_outsps_min_distance_gene(t, "C") == "C_3"
    assert get_outsps_min_distance_gene(t, "Z") is None


def test_outgroup_species_candidates_are_ordered_by_distance_then_name():
    sp = Tree("(((A,B)S2,C)S1,(D,(F,E)S4)S3)S0;", format=1)
    assert get_outgroup_species_candidates_for_gd_node("S2", sp) == ["C"]
    # D is one node closer than E and F; E and F tie and are sorted by name
    assert get_outgroup_species_candidates_for_gd_node("S1", sp) == ["D", "E", "F"]
    assert get_outgroup_species_candidates_for_gd_node("S0", sp) == []


@pytest.mark.parametrize("requested, expected", [
    (None, None), ("", None), ("   ", None),
    ("V1", "V1"),           # already a voucher
    (" Alpha ", "V1"),      # a species name, stripped
    ("Gamma", "Gamma"),     # unknown names are passed on
])
def test_requested_outgroup_species_is_resolved_to_its_voucher(requested, expected):
    assert normalize_requested_outgroup_species(requested, {"V1": "Alpha", "V2": "Beta"}) == expected


# ---------------------------------------------------------------- GD node selection

def test_gd_nodes_need_ten_typed_events_and_ten_percent_asymmetric_types():
    types = count_elements_in_lists({
        "X": ["AABB"] * 9 + ["AXBB"],          # 10 events, ratio 0.1: kept
        "Y": ["AABB"] * 8 + ["AABX"],          # 9 events: too few
        "Z": ["AABB"] * 10,                    # no asymmetric type
        "W": ["Complex"] * 20,                 # Complex is not counted
        "V": ["AABB"] * 5 + ["AABX"] * 3 + ["AXBB"] * 2 + ["Complex"] * 4,  # 10 counted, ratio 0.5
    })
    assert types["V"] == {"AABB": 5, "AABX": 3, "AXBB": 2, "Complex": 4}
    events = {k: [k] for k in "XYZWV"}
    kept = get_process_gd_clade(types, events)
    assert kept == [("X", ["X"]), ("V", ["V"])]


@pytest.mark.parametrize("res, expected", [
    ({"Pvalue": 0.001, "Zscore": 3.0, "Gamma": 0.4}, True),
    ({"Pvalue": 0.001, "Zscore": 99999.9, "Gamma": 0.4}, False),   # HyDe sentinel
    ({"Pvalue": 0.001, "Zscore": -99999.9, "Gamma": 0.4}, False),
    ({"Pvalue": 0.001, "Zscore": 3.0, "Gamma": 1.0}, False),       # gamma must lie in (0, 1)
    ({"Pvalue": 0.001, "Zscore": 3.0, "Gamma": 0.0}, False),
])
def test_result_shape_rule(res, expected):
    assert hyde_result_shape_ok(res) is expected


def test_filter_is_benjamini_hochberg_over_the_run():
    # m = 5 tests: BH thresholds 0.01, 0.02, 0.03, 0.04, 0.05 for ranks 1..5
    ok = {"Zscore": 3.0, "Gamma": 0.4}
    tests = [("O", f"t{k}", dict(ok, Pvalue=p), 1) for k, p in enumerate([0.009, 0.019, 0.5, 0.6, 0.7])]
    assert filter_hyde_results(tests) == [True, True, False, False, False]
    tests[1] = ("O", "t1", {"Pvalue": 0.019, "Zscore": 99999.9, "Gamma": 0.4}, 1)  # rejected by BH, invalid shape
    assert filter_hyde_results(tests) == [True, False, False, False, False]


# ---------------------------------------------------------------- matrices

def test_one_column_per_non_duplicated_subclade_with_the_outgroup_gene():
    m = process_one_gd(PhyloTree("((A_1,B_1),(A_2,B_2));"), "C_9")
    assert list(m.index) == ["A", "B", "C"]
    assert m.to_dict("list") == {"col_1": ["A_1", "B_1", "C_9"], "col_2": ["A_2", "B_2", "C_9"]}

    nested = process_one_gd(PhyloTree("(((A_1,B_1),(A_2,B_2)),(A_3,C_3));"), "D_1")
    assert list(nested.index) == ["A", "B", "C", "D"]
    assert nested.to_dict("list") == {
        "col_1": ["A_1", "B_1", "-", "D_1"],
        "col_2": ["A_2", "B_2", "-", "D_1"],
        "col_3": ["A_3", "-", "C_3", "D_1"],
    }


def _matrix():
    return pd.DataFrame(
        {
            "c1": ["A_1", "B_1", "C_1", "D_1", "E_1"],
            "c2": ["A_1", "B_1", "C_1", "D_1", "E_1"],   # duplicate of c1
            "c3": ["A_2", "-", "-", "D_2", "E_2"],       # 2 missing
            "c4": ["A_3", "-", "-", "-", "E_3"],         # 3 missing
        },
        index=list("ABCDE"),
    )


def test_duplicate_and_sparse_columns_are_removed():
    clean = clean_matrix_by_dash_count(_matrix(), min_species_per_column=3)
    assert list(clean.columns) == ["col1", "col2"]
    assert list(clean["col2"]) == ["A_2", "-", "-", "D_2", "E_2"]
    # more species required than rows: the columns with every species present are kept
    strict = clean_matrix_by_dash_count(_matrix(), min_species_per_column=10)
    assert list(strict.columns) == ["col1"]


def test_phylip_concatenation_pads_missing_genes_and_trims_gap_columns(tmp_path):
    matrix = pd.DataFrame({"c1": ["A_1", "B_1", "-"], "c2": ["A_2", "-", "C_1"]}, index=["A", "B", "C"])
    seqs = {"A_1": "AC", "B_1": "AG", "A_2": "TT-", "C_1": "TG-"}
    out = tmp_path / "m.phy"
    matrix_to_phy(matrix, seqs, {"A": "Alongspeciesname"}, str(out))
    # A: AC+TT-  B: AG+---  C: --+TG-; the last column is all gaps and is removed
    assert out.read_text() == "3 4\nAlongspeci ACTT\nB          AG--\nC          --TG\n"

    untrimmed = tmp_path / "u.phy"
    matrix_to_phy(matrix, seqs, {}, str(untrimmed), trim=False)
    assert untrimmed.read_text().splitlines()[0] == "3 5"


def test_phylip_pads_unequal_sequences_of_one_column(tmp_path, caplog):
    matrix = pd.DataFrame({"c1": ["A_1", "B_1"]}, index=["A", "B"])
    out = tmp_path / "m.phy"
    matrix_to_phy(matrix, {"A_1": "AC", "B_1": "AGT"}, {}, str(out))
    assert out.read_text() == "2 3\nA          AC-\nB          AGT\n"
    assert "unequal length" in caplog.text


def test_phylip_without_sequences_writes_nothing(tmp_path):
    matrix = pd.DataFrame({"c1": ["A_1"]}, index=["A"])
    out = tmp_path / "m.phy"
    assert matrix_to_phy(matrix, {}, {}, str(out), trim=False) is None
    assert not out.exists()


def test_hyde_is_not_run_without_columns_sequences_or_phyde(tmp_path, monkeypatch):
    clade = Tree("(A,B);")
    matrix = pd.DataFrame({"c1": ["A_1", "B_1", "C_1"]}, index=["A", "B", "C"])
    seqs = {"A_1": "ACGT", "B_1": "ACGA", "C_1": "TCGA"}
    assert run_hyde_from_matrix_integrated(pd.DataFrame(), seqs, {}, clade) == []
    assert run_hyde_from_matrix_integrated(matrix, {}, {}, clade) == []
    monkeypatch.setattr(ht, "hd", None)
    monkeypatch.setattr("tempfile.tempdir", str(tmp_path))
    assert run_hyde_from_matrix_integrated(matrix, seqs, {}, clade) == []
    assert list(tmp_path.iterdir()) == []  # temporary .phy/.imap removed


# ---------------------------------------------------------------- report writers

def test_hyde_record_is_written_with_and_without_outgroup(tmp_path):
    res = {k: i for i, k in enumerate(HYDE_KEYS)}
    out = tmp_path / "o.txt"
    with open(out, "w") as handle:
        write_out(res, ("P1", "H", "P2"), handle, outgroup_species="O")
        write_out(res, ("P1", "H", "P2"), handle)
    lines = out.read_text().splitlines()
    assert lines[0].split("\t") == ["O", "P1", "H", "P2"] + [str(i) for i in range(18)]
    assert lines[1].split("\t") == ["P1", "H", "P2"] + [str(i) for i in range(18)]


def test_summary_and_assignment_reports(tmp_path):
    summary = tmp_path / "s.txt"
    write_summary_report(str(summary), {"gd_nodes_detected": 2, "hyde_triples_tested": 7},
                         {"S3": {"gd_events": 12, "hyde_triples": 7, "filtered_triples": 1}})
    lines = summary.read_text().splitlines()
    assert lines[:7] == ["metric\tvalue", "gd_nodes_detected\t2", "gd_nodes_processed\t0",
                         "gd_events_total\t0", "gd_events_skipped_no_outgroup\t0",
                         "hyde_triples_tested\t7", "hyde_triples_filtered\t0"]
    assert lines[-1] == "S3\t12\t0\t7\t1\t-"   # note column: '-' = nothing to report

    assignments = tmp_path / "a.tsv"
    write_event_assignment_report(str(assignments), [("S3", "F1-0", "F1", "used", "O", "O,P")])
    assert assignments.read_text().splitlines()[1] == "S3\tF1-0\tF1\tused\tO\tO,P"


def test_unified_gene_matrix_uses_original_ids_and_species_names(tmp_path):
    matrix = pd.DataFrame({"c1": ["V1_1", "V2_1"], "c2": ["-", "V2_2"]}, index=["V1", "V2"])
    out = tmp_path / "u.csv"
    write_unified_gene_matrix_csv(
        [{"gd_node": "S3", "gd_event_id": "F1-0", "tree_id": "F1", "outgroup_species": "V2", "matrix": matrix}],
        {"V1": "Alpha", "V2": "Beta"}, {"V1_1": "geneA", "V2_1": "geneB", "V2_2": "geneB2"}, str(out))
    rows = list(csv.DictReader(open(out)))
    assert rows == [
        {"gd_node": "S3", "gd_event_id": "F1-0", "tree_id": "F1", "outgroup": "Beta", "species": "Alpha",
         "ortholog_group_1": "geneA", "ortholog_group_2": "-"},
        {"gd_node": "S3", "gd_event_id": "F1-0", "tree_id": "F1", "outgroup": "Beta", "species": "Beta",
         "ortholog_group_1": "geneB", "ortholog_group_2": "geneB2"},
    ]
    empty = tmp_path / "e.csv"
    write_unified_gene_matrix_csv([], {}, {}, str(empty))
    assert not empty.exists()


# ---------------------------------------------------------------- command on the example

@pytest.fixture(scope="module")
def example_inputs(tmp_path_factory):
    """Gene-tree and alignment lists with absolute paths, and the gene map reduced to their genes."""
    work = tmp_path_factory.mktemp("hybrid_example")
    gf_lines, aln_lines, genes = [], [], set()
    for line in open(example(EX, "gf.txt")):
        family, path = line.split()
        tree_path = example(EX, path)
        gf_lines.append(f"{family}\t{tree_path}")
        genes.update(Tree(tree_path, format=1).get_leaf_names())
    for line in open(example(EX, "gf_aln.txt")):
        family, path = line.split()
        aln_lines.append(f"{family}\t{example(EX, path)}")
    (work / "gf.txt").write_text("\n".join(gf_lines) + "\n")
    (work / "aln.txt").write_text("\n".join(aln_lines) + "\n")
    with open(example(EX, "gene2sps.imap")) as src, open(work / "imap", "w") as dst:
        for line in src:
            if line.split("\t", 1)[0] in genes:
                dst.write(line)
    return work


def _hybrid(monkeypatch, inputs, out, *extra):
    return run(monkeypatch, inputs, "Hybrid_Tracer", "--target_species", "arh", "--input_GF_list", inputs / "gf.txt",
               "--input_Seq_GF_list", inputs / "aln.txt", "--input_sps_tree", example(EX, "sptree.nwk"),
               "--input_imap", inputs / "imap", "--output_dir", out, *extra)


def _same_table(a, b):
    """Equal tables up to the last digits of floating-point numbers (as compare_example_outputs.py)."""
    rows_a = [line.split("\t") for line in a.splitlines()]
    rows_b = [line.split("\t") for line in b.splitlines()]
    if [len(r) for r in rows_a] != [len(r) for r in rows_b]:
        return False
    for row_a, row_b in zip(rows_a, rows_b):
        for x, y in zip(row_a, row_b):
            if x == y:
                continue
            try:
                if not math.isclose(float(x), float(y), rel_tol=1e-9, abs_tol=0.0):
                    return False
            except ValueError:
                return False
    return True


def _assignments(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def _same_compatible_table(actual_text, ref_text):
    """Compare all legacy reference columns against the updated P0-2 table schema."""
    act_rows = list(csv.DictReader(actual_text.splitlines(), delimiter="\t"))
    ref_rows = list(csv.DictReader(ref_text.splitlines(), delimiter="\t"))
    if len(act_rows) != len(ref_rows):
        return False
    status_tokens = {"mixed", "outer", "unresolved", "none", "polytomy"}
    for act, ref in zip(act_rows, ref_rows):
        for col, ref_val in ref.items():
            if col not in act:
                return False
            act_val = act[col]
            if act_val == ref_val:
                continue
            if col in ("sister1", "sister2") and ref_val in status_tokens:
                if act_val == "NA" and act.get(f"{col}_status") == ref_val:
                    continue
            if col in ("sister1", "sister2") and ref_val == "H":
                if act.get(f"{col}_status") == "direct_target" and act_val not in status_tokens and act_val != "NA":
                    continue
            if ref_val == "" and act_val == "NA":
                continue
            if col == "message" and ref_val and ref_val in act_val:
                continue
            try:
                if math.isclose(float(act_val), float(ref_val), rel_tol=1e-9, abs_tol=0.0):
                    continue
            except ValueError:
                pass
            return False
    return True


def test_target_reference_tables(example_inputs,tmp_path,monkeypatch):
    out=tmp_path/'out'
    assert _hybrid(monkeypatch,example_inputs,out,'--mrca_node','arh,ard')==0
    for name in ('parent_candidates.tsv','parent_pairs.tsv'):
        assert _same_table((out/'diagnostics'/name).read_text(),open(example(EX,'topology_reference/diagnostics/'+name)).read())
    assert _same_compatible_table((out/'hybrid_results.tsv').read_text(),open(example(EX,'topology_reference/hybrid_results.tsv')).read())
    # R2-B: per_unit_topologies.tsv records 0/1-target-gene units with family_vote=False (excluded from voting/topo_summary).
    pu_text = (out/'per_unit_topologies.tsv').read_text()
    pu_reader = list(csv.DictReader(pu_text.splitlines(), delimiter='\t'))
    lt2_rows = [r for r in pu_reader if int(r['raw_target_gene_count']) < 2]
    assert lt2_rows and all(r['family_vote'] == 'False' for r in lt2_rows)
    assert _same_compatible_table(pu_text, open(example(EX,'topology_reference/per_unit_topologies.tsv')).read())
    assert (out/'numed_sptree.nwk').exists() and not (out/'hyde').exists()


def test_requested_outgroup_species_is_recorded(example_inputs,tmp_path,monkeypatch):
    import json
    out=tmp_path/'out'
    assert _hybrid(monkeypatch,example_inputs,out,'--mrca_node','arh,ard','--outgroup_species','CEC','--hyde','--split_groups','2')==0
    d=json.loads((out/'hybrid_decision.json').read_text())
    assert d['outgroup']=='CEC' and d['counts']['trees_with_requested_outgroup']>0
    assert d['hyde_status']=='SKIPPED_INSUFFICIENT'


@pytest.mark.parametrize('extra, message', [
    (['--mrca_node','arh,ard','--outgroup_species','ari'],'--outgroup_species must be outside'),
    (['--mrca_node','arh'],'--mrca_node requires two distinct species'),
    (['--mrca_node','arh,nosuchspecies'],'--mrca_node requires two distinct species'),
])
def test_unusable_node_options_stop_before_any_output(example_inputs, tmp_path, monkeypatch, caplog, extra, message):
    out = tmp_path / "out"
    assert _hybrid(monkeypatch, example_inputs, out, *extra) == 2
    assert message in caplog.text
    assert not (out / "hyde_out.txt").exists()


def test_split_groups_must_be_positive(example_inputs, tmp_path, monkeypatch):
    assert _hybrid(monkeypatch, example_inputs, tmp_path / "out", "--mrca_node", "arh,ard", "--split_groups", "0") == 2


def test_events_without_an_outgroup_gene_are_skipped_and_reported(tmp_path, monkeypatch):
    """Ten asymmetric duplications at ((A,B),C), whose sister species D has no gene in the trees."""
    tree = "((((A_1:1,B_1:1)100:1,C_1:1)100:1,(A_2:1,B_2:1)100:1)100:1,E_1:2);"
    gf_lines, aln_lines = [], []
    genes = set()
    for i in range(10):
        nwk = tree.replace("_1:", f"_{i}a:").replace("_2:", f"_{i}b:")
        (tmp_path / f"F{i}.nwk").write_text(nwk + "\n")
        leaves = Tree(nwk).get_leaf_names()
        genes.update(leaves)
        (tmp_path / f"F{i}.fas").write_text("".join(f">{g}\nACGTACGT\n" for g in leaves))
        gf_lines.append(f"F{i}\t{tmp_path / f'F{i}.nwk'}")
        aln_lines.append(f"F{i}\t{tmp_path / f'F{i}.fas'}")
    (tmp_path / "gf.txt").write_text("\n".join(gf_lines) + "\n")
    (tmp_path / "aln.txt").write_text("\n".join(aln_lines) + "\n")
    (tmp_path / "imap").write_text("".join(f"{g}\t{g[0]}\n" for g in sorted(genes)))
    (tmp_path / "sp.nwk").write_text("((((A,B),C),D),E);\n")
    code = run(monkeypatch, tmp_path, "Hybrid_Tracer", "--input_GF_list", "gf.txt", "--outgroup_species", "D",
               "--target_species", "A", "--mrca_node", "A,C", "--input_sps_tree", "sp.nwk", "--input_imap", "imap", "--output_dir", "out")
    assert code==0
    rows=_assignments(tmp_path/'out/per_unit_topologies.tsv')
    assert len(rows)==10 and {r['n_outgroup_genes'] for r in rows}=={'0'}
    assert not (tmp_path/'out/hyde').exists()
