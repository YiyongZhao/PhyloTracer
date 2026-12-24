"""GD_Detector must not fail with ``KeyError: 'Newick_label'`` when no tree is usable.

Before: with every listed tree skipped (e.g. only unrooted trees) the summary
table was built from an empty row list and ``sort_values("Newick_label")`` raised.
"""

from phylotracer.GD_Detector import write_gene_duplication_results
from phylotracer import gene_id_transfer, num_sptree, read_phylo_tree, rename_input_tre

from _release_helpers import TREE_NO_GD, TREE_UNROOTED, cli, no_traceback, write_inputs

HEADER = "Newick_label\tGD\tNUM\tGD_ratio\tGD_clades\tGD_clade_ratio\tAABB\tAXBB\tAABX\tComplex"


def _summary_lines(tmp_path):
    return (tmp_path / "out" / "gd_type_relaxed.tsv").read_text().splitlines()


def test_only_unrooted_trees_gives_header_only_tables_and_no_keyerror(tmp_path):
    write_inputs(tmp_path, {"GF1": TREE_UNROOTED, "GF2": TREE_UNROOTED})
    p = cli(tmp_path, "GD_Detector", "--input_GF_list", "gf.txt", "--input_imap", "imap",
            "--input_sps_tree", "sp.nwk", "--output_dir", "out")
    assert "KeyError" not in p.stderr and no_traceback(p), p.stderr[-1500:]
    assert _summary_lines(tmp_path) == [HEADER]
    result = (tmp_path / "out" / "gd_result_relaxed.txt").read_text().splitlines()
    assert len(result) == 1 and result[0].startswith("#tree_ID")


def test_summary_function_with_an_empty_tree_list(tmp_path, monkeypatch):
    write_inputs(tmp_path, {"GF1": TREE_NO_GD})
    monkeypatch.chdir(tmp_path)
    gene2new, new2gene, voucher2taxa, taxa2voucher = gene_id_transfer(str(tmp_path / "imap"))
    sptree = read_phylo_tree(str(tmp_path / "sp.nwk"))
    num_sptree(sptree)
    renamed = rename_input_tre(sptree, taxa2voucher)
    write_gene_duplication_results("gd_result_relaxed.txt", {}, 50, 0, 0, 2, renamed,
                                   gene2new, new2gene, voucher2taxa, 1)
    assert (tmp_path / "gd_type_relaxed.tsv").read_text().splitlines() == [HEADER]
    write_gene_duplication_results("gd_result_relaxed.txt", {}, 50, 0, 0, 2, renamed,
                                   gene2new, new2gene, voucher2taxa, 1, ils_check=True)
    suffix = "".join(f"\t{k}_ils_checked" for k in ("AABB", "AXBB", "AABX", "Complex", "uncertain"))
    assert (tmp_path / "gd_type_relaxed.tsv").read_text().splitlines() == [HEADER + suffix]
    # The CLI rejects this combination. Direct library calls still keep the strict summary schema.
    write_gene_duplication_results("gd_result_strict.txt", {}, 50, 0, 0, 2, renamed,
                                   gene2new, new2gene, voucher2taxa, 1, gdtype_mode="strict", ils_check=True)
    assert (tmp_path / "gd_type_strict.tsv").read_text().splitlines() == [HEADER]


def test_rooted_tree_without_gd_still_lists_its_clades(tmp_path):
    write_inputs(tmp_path, {"GF1": TREE_NO_GD})
    p = cli(tmp_path, "GD_Detector", "--input_GF_list", "gf.txt", "--input_imap", "imap",
            "--input_sps_tree", "sp.nwk", "--output_dir", "out")
    assert p.returncode == 0, p.stderr[-1500:]
    lines = _summary_lines(tmp_path)
    assert lines[0] == HEADER and len(lines) > 1 and all(l.split("\t")[1] == "0" for l in lines[1:])
