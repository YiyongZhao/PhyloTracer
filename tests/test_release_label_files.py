"""User label and mapping files: empty file, empty field, wrong column count, conflicting duplicates.

Every such problem stops the run before any output (exit code 2, no
traceback) with one message that names the option, the file and the line.
Model: ``read_gene_to_lineage`` (OrthoFilter_Mono ``--input_taxa``).
"""

import pytest

from _cov_helpers import needs_qt
from _release_helpers import TREE_GD, TREE_NO_GD, cli, write_inputs
from test_release_input_validation import assert_refused

from phylotracer.input_checks import (
    InputError,
    read_gene_categories,
    read_name_list,
    read_two_column_map,
    read_two_columns,
)

DETECTOR = ("GD_Detector", "--input_GF_list", "gf.txt", "--input_imap", "imap", "--input_sps_tree", "sp.nwk")


def _inputs(tmp_path):
    # 14 genes: imap and len have 14 lines, an appended line is line 15
    return write_inputs(tmp_path, {"GF1": TREE_GD, "GF2": TREE_NO_GD.replace("_1", "_5")})


def _append(path, text):
    with open(path, "a") as handle:
        handle.write(text)


# ----------------------------------------------------------------------
# the shared two-column reader (--input_imap, --input_GF_list, --input_Seq_GF_list)
# ----------------------------------------------------------------------

def test_map_line_with_three_columns_is_refused(tmp_path):
    _inputs(tmp_path)
    _append(tmp_path / "imap", "Z_1\tZ\textra\n")
    p = cli(tmp_path, *DETECTOR, "--output_dir", "out")
    assert_refused(p, tmp_path, "--input_imap", "imap, line 15", "expected two columns", "found 3")


def test_species_name_with_spaces_needs_a_tab(tmp_path):
    """Split at white space, 'Arabidopsis thaliana' would have become 'Arabidopsis'."""
    _inputs(tmp_path)
    _append(tmp_path / "imap", "Z_1 Arabidopsis thaliana\n")
    p = cli(tmp_path, *DETECTOR, "--output_dir", "out")
    assert_refused(p, tmp_path, "imap, line 15", "found 3", "needs a tab")


def test_empty_species_field_is_named(tmp_path):
    _inputs(tmp_path)
    _append(tmp_path / "imap", "Z_1\t\n")
    p = cli(tmp_path, *DETECTOR, "--output_dir", "out")
    assert_refused(p, tmp_path, "imap, line 15", "the second column is empty")


def test_trailing_tab_is_accepted(tmp_path):
    _inputs(tmp_path)
    text = (tmp_path / "imap").read_text()
    (tmp_path / "imap").write_text(text.replace("A_1\tA\n", "A_1\tA\t\n"))
    p = cli(tmp_path, *DETECTOR, "--output_dir", "out")
    assert p.returncode == 0, p.stderr[-1500:]


def test_tree_list_line_with_three_columns_is_refused(tmp_path):
    _inputs(tmp_path)
    _append(tmp_path / "gf.txt", f"GF3\t{tmp_path / 'GF1.nwk'}\tcomment\n")
    p = cli(tmp_path, *DETECTOR, "--output_dir", "out")
    assert_refused(p, tmp_path, "--input_GF_list", "gf.txt, line 3", "found 3")


def test_tree_path_with_spaces_without_a_tab_is_still_one_path(tmp_path):
    _inputs(tmp_path)
    folder = tmp_path / "my trees"
    folder.mkdir()
    (folder / "GF1.nwk").write_text((tmp_path / "GF1.nwk").read_text())
    (tmp_path / "gf.txt").write_text(f"GF1 {folder / 'GF1.nwk'}\n")
    p = cli(tmp_path, *DETECTOR, "--output_dir", "out")
    assert p.returncode == 0, p.stderr[-1500:]


def test_alignment_list_line_with_three_columns_is_refused(tmp_path):
    _inputs(tmp_path)
    (tmp_path / "aln.txt").write_text(f"GF1\t{tmp_path / 'a.fa'}\tx\n")
    p = cli(tmp_path, "Hybrid_Tracer", "--target_species", "A", "--mrca_node", "A,D", "--hyde", "--outgroup_species", "E", "--input_GF_list", "gf.txt", "--input_Seq_GF_list", "aln.txt",
            "--input_imap", "imap", "--input_sps_tree", "sp.nwk", "--output_dir", "out")
    assert_refused(p, tmp_path, "--input_Seq_GF_list", "aln.txt, line 1", "found 3")


def test_reader_functions_name_file_and_line(tmp_path):
    path = tmp_path / "m.txt"
    path.write_text("a\t1\nb\t2\na\t3\n")
    with pytest.raises(InputError, match=r"key 'a' has value '1' on line 1 and '3' on line 3"):
        read_two_column_map(str(path), "--x", "key<TAB>value", "key", "value")
    path.write_text("a\t1\nb\t2\na\t1\n")
    assert read_two_column_map(str(path), "--x", "key<TAB>value", "key", "value") == {"a": "1", "b": "2"}
    path.write_text("\n\n")
    with pytest.raises(InputError, match="has no entries"):
        read_two_columns(str(path), "--x", "key<TAB>value")


# ----------------------------------------------------------------------
# OrthoFilter_Mono --input_taxa (the model check, now also the column count)
# ----------------------------------------------------------------------

def test_lineage_file_with_three_columns_is_refused(tmp_path):
    genes = _inputs(tmp_path)
    (tmp_path / "taxa").write_text("".join(f"{g}\tL{g[0]}\textra\n" for g in sorted(genes)))
    p = cli(tmp_path, "OrthoFilter_Mono", "--input_GF_list", "gf.txt", "--input_imap", "imap", "--input_taxa",
            "taxa", "--input_sps_tree", "sp.nwk", "--output_dir", "out")
    assert_refused(p, tmp_path, "--input_taxa", "taxa, line 1", "found 3")


# ----------------------------------------------------------------------
# Tree_Visualizer --gene_categories and --heatmap_matrix
# ----------------------------------------------------------------------

def _visualize(tmp_path, *extra):
    return cli(tmp_path, "Tree_Visualizer", "--input_GF_list", "gf.txt", "--input_imap", "imap",
               "--input_sps_tree", "sp.nwk", *extra, "--output_dir", "out")


@pytest.mark.parametrize("content,needles", [
    ("", ["--gene_categories", "file is empty"]),
    ("gene_id\tFamily\n", ["--gene_categories", "has no entries"]),
    ("A_1\tfamA\nB_1\t\n", ["cat, line 2", "the second column is empty"]),
    ("A_1\tfamA\nB_1\tfamB\textra\n", ["cat, line 2", "found 3"]),
    ("A_1\tfamA\nB_1\tfamB\nA_1\tfamC\n", ["gene 'A_1' has category 'famA' on line 1 and 'famC' on line 3"]),
    ("gene_id\tFamily\nA_1\n", ["cat, line 2", "expected two tab-separated columns"]),
])
@needs_qt
def test_bad_category_file_is_refused_before_drawing(tmp_path, content, needles):
    _inputs(tmp_path)
    (tmp_path / "cat").write_text(content)
    p = _visualize(tmp_path, "--gene_categories", "cat")
    assert_refused(p, tmp_path, *needles)


def test_matrix_header_without_index_name_is_accepted(tmp_path):
    from phylotracer.input_checks import check_matrix_columns
    path = tmp_path / "m.csv"
    path.write_text("x,y\nA_1,1,2\nB_1,3,4\n")
    check_matrix_columns(str(path), ",")
    path.write_text("x,y\nA_1,1,2\nB_1,3\n")
    with pytest.raises(InputError, match="m.csv, line 3: 2 ','-separated fields"):
        check_matrix_columns(str(path), ",")


def test_category_file_header_and_repeated_identical_lines(tmp_path):
    path = tmp_path / "cat"
    path.write_text("Gene_ID\tOrder\nA_1\tfamA\nB_1\tfamB\nA_1\tfamA\n")
    assert read_gene_categories(str(path)) == ({"A_1": "famA", "B_1": "famB"}, "Order")
    path.write_text("A_1 famA\nB_1 famB\n")
    assert read_gene_categories(str(path)) == ({"A_1": "famA", "B_1": "famB"}, None)


@pytest.mark.parametrize("content,needles", [
    ("gene\tx\ty\n", ["--heatmap_matrix", "has no data rows"]),
    ("gene\tx\ty\nA_1\t1\t2\nB_1\t3\t4\nA_1\t5\t6\n", ["gene 'A_1' has more than one row (lines 2, 4)"]),
    ("gene\tx\ty\nA_1\t1\t2\nB_1\t3\t4\t5\t6\n", ["heat.tsv, line 3", "5 tab-separated fields", "header has 3"]),
    ("gene\tx\ty\nA_1\t1\t2\nB_1\t3\n", ["heat.tsv, line 3", "2 tab-separated fields"]),
])
@needs_qt
def test_bad_heatmap_matrix_is_refused_before_drawing(tmp_path, content, needles):
    _inputs(tmp_path)
    (tmp_path / "heat.tsv").write_text(content)
    (tmp_path / "cat").write_text("A_1\tfamA\n")
    p = _visualize(tmp_path, "--heatmap_matrix", "heat.tsv", "--gene_categories", "cat")
    assert_refused(p, tmp_path, *needles)


@needs_qt
def test_good_category_file_with_header_still_draws(tmp_path):
    genes = _inputs(tmp_path)
    (tmp_path / "cat").write_text("gene_id\tFamily\n" + "".join(f"{g}\tfam{g[0]}\n" for g in sorted(genes)))
    p = _visualize(tmp_path, "--gene_categories", "cat")
    assert p.returncode == 0, p.stderr[-1500:]
    assert (tmp_path / "out" / "GF1.png").is_file()
    assert (tmp_path / "out" / "GF1.svg").is_file()
    assert not (tmp_path / "out" / "GF1.pdf").exists()


# ----------------------------------------------------------------------
# Ortho_Retriever --input_gene_length (reader in Phylo_Tracer.py)
# ----------------------------------------------------------------------

@pytest.mark.parametrize("extra,needles", [
    ("A_1\t200\n", ["gene 'A_1' has length 100 on line 1 and 200 on line 15"]),
    ("Z_1\tlong\n", ["len, line 15", "is not a number"]),
    ("Z_1\t100\t5\n", ["len, line 15", "found 3"]),
    ("Z_1\t\n", ["len, line 15", "the second column is empty"]),
])
def test_bad_gene_length_file_is_refused(tmp_path, extra, needles):
    _inputs(tmp_path)
    _append(tmp_path / "len", extra)
    p = cli(tmp_path, "Ortho_Retriever", "--input_GF_list", "gf.txt", "--input_imap", "imap",
            "--input_gene_length", "len", "--output_dir", "out")
    assert_refused(p, tmp_path, "--input_gene_length", *needles)


def test_repeated_identical_gene_length_is_accepted(tmp_path):
    _inputs(tmp_path)
    _append(tmp_path / "len", "A_1\t100\n")
    p = cli(tmp_path, "Ortho_Retriever", "--input_GF_list", "gf.txt", "--input_imap", "imap",
            "--input_gene_length", "len", "--output_dir", "out")
    assert p.returncode == 0, p.stderr[-1500:]


# ----------------------------------------------------------------------
# Phylo_Rooter --outgroup (one name per line; reader in Phylo_Tracer.py)
# ----------------------------------------------------------------------

@pytest.mark.parametrize("content,needles", [
    ("", ["--outgroup", "file is empty"]),
    ("# only a comment\n\n", ["--outgroup", "no species listed"]),
    ("E\tD\n", ["--outgroup", "out.txt, line 1", "expected one species per line, found 2"]),
])
def test_bad_outgroup_list_is_refused(tmp_path, content, needles):
    _inputs(tmp_path)
    (tmp_path / "out.txt").write_text(content)
    p = cli(tmp_path, "Phylo_Rooter", "--input_GF_list", "gf.txt", "--input_imap", "imap", "--input_sps_tree",
            "sp.nwk", "--outgroup", "out.txt", "--output_dir", "out")
    assert_refused(p, tmp_path, *needles)


def test_name_list_keeps_names_with_spaces_and_skips_comments(tmp_path):
    path = tmp_path / "names"
    path.write_text("# outgroup\nHomo sapiens\n\nE\n")
    assert read_name_list(str(path), "--outgroup", "species") == ["Homo sapiens", "E"]
