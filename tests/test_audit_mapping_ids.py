"""Identifiers in mapping files are text, never numbers.

Audit 2026-12-11 (single-agent audit, item P1): ``read_and_return_dict`` read
the two-column maps with pandas type inference. A column that held only
numbers was turned into integers, so gene IDs such as ``001`` became ``1``,
species named by NCBI taxon IDs (``3702``) became ``int`` and family IDs lost
their leading zeros. The input checks read the same files as text, accepted
them, and the analysis then failed to match tree leaves to the map (every
tree skipped as ``unexpected_error``) or wrote renamed family IDs.
"""

import os
import subprocess
import sys

import pandas as pd

from phylotracer import gene_id_transfer, read_and_return_dict

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))


def _cli(tmp_path, *args):
    env = dict(os.environ, PYTHONPATH=REPO_ROOT, PYTHONHASHSEED="0")
    return subprocess.run([sys.executable, "-m", "phylotracer.Phylo_Tracer", *args],
                          cwd=tmp_path, env=env, capture_output=True, text=True)


def test_mapping_values_and_keys_stay_text(tmp_path):
    p = tmp_path / "m.tsv"
    p.write_text("001\t3702\n002\t3702\n010\tNA\n1.10\t4081\n")
    assert read_and_return_dict(str(p)) == {"001": "3702", "002": "3702", "010": "NA", "1.10": "4081"}


def test_gene_id_transfer_with_numeric_species_names(tmp_path):
    p = tmp_path / "m.tsv"
    p.write_text("g1\t3702\ng2\t3702\ng3\t4081\n")
    gene2new, new2gene, voucher2taxa, taxa2voucher = gene_id_transfer(str(p))
    assert set(taxa2voucher) == {"3702", "4081"}
    assert {new2gene[v] for v in gene2new.values()} == {"g1", "g2", "g3"}


# One duplication (species A and B in both child clades), mapped to the MRCA of A and B:
# expected one GD with two shared species, typed AABB, rows for A and B.
GENE_TREE = "(((G1:1,G3:1)100:1,(G2:1,G4:1)100:1)100:1,G5:1);"


def _detect(tmp_path, gene_ids, species, family_id="F1"):
    a, b, c = species
    names = dict(zip(["G1", "G2", "G3", "G4", "G5"], gene_ids))
    tree = GENE_TREE
    for old, new in names.items():
        tree = tree.replace(old, new)
    (tmp_path / "t.nwk").write_text(tree + "\n")
    (tmp_path / "gf.tsv").write_text(f"{family_id}\t{tmp_path / 't.nwk'}\n")
    sp_of = [a, a, b, b, c]
    (tmp_path / "imap.tsv").write_text("".join(f"{g}\t{s}\n" for g, s in zip(gene_ids, sp_of)))
    (tmp_path / "sp.nwk").write_text(f"(({a},{b}),{c});\n")
    p = _cli(tmp_path, "GD_Detector", "--input_GF_list", "gf.tsv", "--input_imap", "imap.tsv",
             "--input_sps_tree", "sp.nwk", "--output_dir", "out")
    assert p.returncode == 0, p.stderr[-2000:]
    return pd.read_csv(tmp_path / "out" / "gd_result_relaxed.txt", sep="\t", dtype=str)


def test_gd_detector_text_control(tmp_path):
    df = _detect(tmp_path, ["g1", "g2", "g3", "g4", "g5"], ["spA", "spB", "spC"])
    assert sorted(df["species"]) == ["spA", "spB"] and set(df["gd_type"]) == {"AABB"}


def test_gd_detector_numeric_species_names(tmp_path):
    df = _detect(tmp_path, ["g1", "g2", "g3", "g4", "g5"], ["3702", "4081", "9606"])
    assert sorted(df["species"]) == ["3702", "4081"] and set(df["gd_type"]) == {"AABB"}
    assert set(df["GD_dup_sps"]) == {"2"}


def test_gd_detector_numeric_gene_ids_and_family_id(tmp_path):
    df = _detect(tmp_path, ["0101", "0102", "0103", "0104", "0105"], ["spA", "spB", "spC"],
                 family_id="007")
    assert set(df["#tree_ID"]) == {"007"}
    pairs = sorted(zip(df["gene1"], df["gene2"]))
    assert pairs == [("0101", "0102"), ("0103", "0104")]
