"""Duet round 3, R3-14: Hybrid_Tracer skips unrooted gene trees (root with more than two children)
and records them as ``unrooted_gene_tree``, like OrthoFilter_LB / OrthoFilter_Mono / GD_Detector.
Before, an unrooted tree was read with its root wherever the file put it."""

import csv
import os

from ete3 import PhyloTree

from phylotracer import num_sptree
from phylotracer.Hybrid_Tracer import get_gd_count_dic_and_gd_type_dic
from phylotracer.input_checks import reset_skipped_trees, skipped_trees

from _wd1_helpers import run_cli

SPECIES = "((((P1,H),P2),E),O);"
ROOTED = "((((P1_1,H_1),(H_2,P2_1)),E_1),O_1);"
UNROOTED = "(((P1_1,H_1),(H_2,P2_1)),E_1,O_1);"  # the same topology, root with three children


def test_unrooted_tree_is_skipped_and_rooted_tree_is_still_processed(tmp_path):
    (tmp_path / "rooted.nwk").write_text(ROOTED + "\n")
    (tmp_path / "unrooted.nwk").write_text(UNROOTED + "\n")
    tre_dic = {"famR": str(tmp_path / "rooted.nwk"), "famU": str(tmp_path / "unrooted.nwk")}
    genes = PhyloTree(ROOTED).get_leaf_names()
    reset_skipped_trees()
    try:
        gd_count_dic, _ = get_gd_count_dic_and_gd_type_dic(
            tre_dic, {g: g for g in genes}, num_sptree(PhyloTree(SPECIES, format=1)), dup_species_num=1, deepvar=5)
        skipped = skipped_trees()
    finally:
        reset_skipped_trees()
    events = [event_id for events in gd_count_dic.values() for event_id, _ in events]
    assert len(events) == 1 and events[0].startswith("famR-")
    assert [(row[0], row[2], row[3]) for row in skipped] == [("famU", "Hybrid_Tracer", "unrooted_gene_tree")]


def test_cli_lists_the_unrooted_tree_in_skipped_trees_tsv(tmp_path):
    (tmp_path / "sp.nwk").write_text(SPECIES + "\n")
    (tmp_path / "rooted.nwk").write_text(ROOTED + "\n")
    (tmp_path / "unrooted.nwk").write_text(UNROOTED + "\n")
    genes = PhyloTree(ROOTED).get_leaf_names()
    with open(tmp_path / "aln.fa", "w") as out:
        for gene in genes:
            out.write(f">{gene}\nACGTACGTAC\n")
    (tmp_path / "gf.txt").write_text("famR\trooted.nwk\nfamU\tunrooted.nwk\n")
    (tmp_path / "aln.txt").write_text("famR\taln.fa\nfamU\taln.fa\n")
    (tmp_path / "g.imap").write_text("".join(f"{g}\t{g.split('_')[0]}\n" for g in genes))
    proc = run_cli(tmp_path, ["Hybrid_Tracer", "--target_species", "H", "--mrca_node", "H,P2", "--input_GF_list", "gf.txt", "--input_Seq_GF_list", "aln.txt",
                              "--input_sps_tree", "sp.nwk", "--input_imap", "g.imap", "--output_dir", "out"])
    assert proc.returncode == 0, proc.stderr[-800:]
    with open(os.path.join(tmp_path, "out", "skipped_trees.tsv")) as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert [(r["tree_id"], r["category"]) for r in rows] == [("famU", "unrooted_gene_tree")]
    assert os.path.exists(os.path.join(tmp_path, "out", "hybrid_summary.txt"))
