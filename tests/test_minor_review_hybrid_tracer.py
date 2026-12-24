"""Validate focal inputs, report untestable batches and preserve species and copy identities."""

import random

import pandas as pd
import pytest
from ete3 import Tree

from phylotracer.Hybrid_Tracer import clean_matrix_by_dash_count, run_hyde_from_matrix_integrated

from _cov_helpers import example, run

EX = "15_Hybrid_Tracer"


@pytest.fixture(scope="module")
def inputs(tmp_path_factory):
    """The example lists with absolute paths and the gene map reduced to their genes."""
    work = tmp_path_factory.mktemp("hybrid_minor")
    gf_lines, aln_lines, genes = [], [], set()
    for line in open(example(EX, "gf.txt")):
        family, path = line.split()
        gf_lines.append(f"{family}\t{example(EX, path)}")
        genes.update(Tree(example(EX, path), format=1).get_leaf_names())
    for line in open(example(EX, "gf_aln.txt")):
        family, path = line.split()
        aln_lines.append(f"{family}\t{example(EX, path)}")
    (work / "gf.txt").write_text("\n".join(gf_lines) + "\n")
    (work / "aln.txt").write_text("\n".join(aln_lines) + "\n")
    with open(example(EX, "gene2sps.imap")) as src, open(work / "imap", "w") as dst:
        dst.writelines(line for line in src if line.split("\t", 1)[0] in genes)
    return work


def _hybrid(monkeypatch, inputs, out, *extra):
    return run(monkeypatch, inputs, "Hybrid_Tracer", "--input_GF_list", inputs / "gf.txt",
               "--input_Seq_GF_list", inputs / "aln.txt", "--input_sps_tree", example(EX, "sptree.nwk"),
               "--input_imap", inputs / "imap", "--output_dir", out, *extra)


@pytest.mark.parametrize("extra, message", [
    (["--mrca_node", "arh,arh"], "--mrca_node: no usable SpeciesA,SpeciesB pair"),
    (["--mrca_node", "arh,ard", "--outgroup_species", "MEDX"],
     "--outgroup_species 'MEDX' is not a species of --input_imap and the species tree (closest: MED"),
    (["--mrca_node", "arh,ard", "--outgroup_species", "ari"],
     "--outgroup_species 'ari' lies inside the --mrca_node clade S13 (ard, arh, ari)"),
])
def test_node_options_that_select_nothing_are_input_errors(inputs, tmp_path, monkeypatch, caplog, extra, message):
    out = tmp_path / "out"
    assert _hybrid(monkeypatch, inputs, out, *extra) == 2
    assert message in caplog.text
    assert not (out / "hyde_out.txt").exists()


def test_nodes_without_matrix_columns_are_named_in_the_summary(inputs, tmp_path, monkeypatch, caplog):
    out = tmp_path / "out"
    assert _hybrid(monkeypatch, inputs, out) == 0
    lines = (out / "hyde_summary.txt").read_text().split("\n\n")[1].splitlines()
    assert lines[0].split("\t") == ["node", "gd_events", "skipped_no_outgroup", "hyde_triples",
                                    "filtered_triples", "note"]
    note = {row.split("\t")[0]: row.split("\t")[5] for row in lines[1:]}
    assert note["S13"] == "-"
    for node in ("S14", "S15", "S25"):
        assert note[node].endswith("HyDe not run") and "no column of the" in note[node], note[node]
    # Each batch with no usable column is logged. Nodes with no sister have no batch.
    assert caplog.text.count("HyDe not run") == sum(v.count("no column of the") for v in note.values())


def test_requiring_more_species_never_keeps_more_columns():
    matrix = pd.DataFrame(
        {"c1": ["A_1", "B_1", "C_1", "D_1", "E_1"],    # 5 species
         "c3": ["A_2", "-", "-", "D_2", "E_2"],        # 3
         "c4": ["A_3", "-", "-", "-", "E_3"]},         # 2
        index=list("ABCDE"),
    )
    kept = [clean_matrix_by_dash_count(matrix, min_species_per_column=k).shape[1] for k in range(1, 9)]
    assert kept == [3, 3, 2, 1, 1, 1, 1, 1]


def test_phylip_names_cut_to_10_characters_do_not_change_hyde():
    pytest.importorskip("phyde")
    rng = random.Random(1)
    base = "".join(rng.choice("ACGT") for _ in range(400))

    def mutate(seq, rate):
        return "".join(rng.choice("ACGT") if rng.random() < rate else c for c in seq)

    seqs = {"AAA_1": mutate(base, 0.05), "BBB_1": mutate(base, 0.05), "CCC_1": mutate(base, 0.05),
            "OUT_1": mutate(base, 0.3)}
    matrix = pd.DataFrame({"c1": list(seqs)}, index=["AAA", "BBB", "CCC", "OUT"])
    clade = Tree("((AAA,BBB),CCC);")
    short = run_hyde_from_matrix_integrated(matrix, seqs, {}, clade)
    long_names = {"AAA": "Longspecies_one", "BBB": "Longspecies_two", "CCC": "Longspecies_three",
                  "OUT": "Outgroup_species"}
    long = run_hyde_from_matrix_integrated(matrix, seqs, long_names, clade)
    assert len(short) == len(long) == 3
    for (_, t_s, r_s, _), (_, t_l, r_l, _) in zip(short, long):
        assert tuple(long_names[x] for x in t_s) == t_l
        assert repr(r_s) == repr(r_l)   # repr: NaN == NaN
