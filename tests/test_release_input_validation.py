"""B8: one behaviour for wrong input, on every command.

* A problem in a shared file (tree list, gene-to-species map, species tree,
  an option value) stops the run before any output: exit code 2, one message
  that names the option, the file and the line, no traceback.
* A problem confined to one gene tree skips that tree: it is listed with the
  reason in ``skipped_trees.tsv``, the other trees are processed, exit code 0.
  If no listed tree could be processed the exit code is 1.
* Genes missing from the gene-to-species map stop the run (exit code 2) unless
  ``--skip_trees_with_unmapped_genes`` is given (``test_release_unmapped_genes.py``);
  the tests below that skip such trees pass that option.

Each case of section 3.4 of the code audit has a test here (the polytomous
species tree is in ``test_release_species_tree_polytomy.py``).
"""

import pytest

from _release_helpers import (
    SPECIES_TREE,
    TREE_GD,
    TREE_NO_GD,
    TREE_UNROOTED,
    cli,
    no_traceback,
    run_main,
    skipped_rows,
    write_inputs,
)

TREE_UNKNOWN_GENE = "(((A_1:1,B_1:1)90:1,(C_1:1,Z_9:1)90:1)95:1,E_1:3);"
TREE_GD_2 = TREE_GD.replace("_1", "_3").replace("_2", "_4")

COMMANDS = {
    "GD_Detector": ("--input_GF_list", "gf.txt", "--input_imap", "imap", "--input_sps_tree", "sp.nwk"),
    "Phylo_Rooter": ("--input_GF_list", "gf.txt", "--input_imap", "imap", "--input_sps_tree", "sp.nwk"),
    "GD_Loss_Tracker": ("--input_GF_list", "gf.txt", "--input_imap", "imap", "--input_sps_tree", "sp.nwk"),
}
MAIN_OUTPUT = {
    "GD_Detector": "gd_result_relaxed.txt",
    "Phylo_Rooter": "GF2.nwk",
    "GD_Loss_Tracker": "gd_loss.csv",
}


def run(tmp_path, command, *extra):
    return cli(tmp_path, command, *COMMANDS[command], "--output_dir", "out", *extra)


def assert_refused(proc, tmp_path, *needles):
    assert proc.returncode == 2, (proc.returncode, proc.stderr[-1500:])
    assert no_traceback(proc), proc.stderr[-1500:]
    assert "Input error" in proc.stderr
    for needle in needles:
        assert needle in proc.stderr, (needle, proc.stderr[-1500:])
    assert not (tmp_path / "out").exists(), "a refused run must not leave an output directory"


# ----------------------------------------------------------------------
# one bad tree file next to a good one
# ----------------------------------------------------------------------

def _break_tree(tmp_path, how):
    path = tmp_path / "GF1.nwk"
    if how == "corrupt":
        path.write_text("(((A_1:1,B_1:1)90:1,(C_1:1,D_1:1\n")
        return "cannot be parsed as a Newick tree"
    if how == "empty":
        path.write_text("")
        return "tree file is empty"
    path.unlink()
    return "tree file not found"


@pytest.mark.parametrize("command", sorted(COMMANDS))
@pytest.mark.parametrize("how", ["corrupt", "empty", "missing"])
def test_one_unusable_tree_file_is_skipped_and_the_other_tree_is_processed(tmp_path, command, how):
    write_inputs(tmp_path, {"GF1": TREE_GD, "GF2": TREE_GD})
    reason = _break_tree(tmp_path, how)
    p = run(tmp_path, command)
    assert p.returncode == 0, p.stderr[-1500:]
    assert no_traceback(p), p.stderr[-1500:]
    rows = skipped_rows(tmp_path / "out" / "skipped_trees.tsv")
    assert [r["tree_id"] for r in rows] == ["GF1"]
    assert rows[0]["stage"] == "input_check" and reason in rows[0]["reason"]
    assert "gf.txt, line 1" in rows[0]["reason"]
    assert rows[0]["tree_path"].endswith("GF1.nwk")
    assert "1 of 2 listed gene trees were skipped" in p.stderr
    out = tmp_path / "out" / MAIN_OUTPUT[command]
    assert out.exists() and "GF1" not in out.read_text()
    if command == "GD_Detector":
        assert sum(1 for l in out.read_text().splitlines() if l.startswith("GF2\t")) == 4
    if command == "Phylo_Rooter":
        assert not (tmp_path / "out" / "GF1.nwk").exists()


def test_a_clean_run_writes_a_header_only_skipped_trees_table(tmp_path):
    write_inputs(tmp_path, {"GF1": TREE_GD, "GF2": TREE_GD_2})
    p = run(tmp_path, "GD_Detector")
    assert p.returncode == 0, p.stderr[-1500:]
    assert skipped_rows(tmp_path / "out" / "skipped_trees.tsv") == []
    assert "were skipped" not in p.stderr


# ----------------------------------------------------------------------
# gene that is not in the gene-to-species map
# ----------------------------------------------------------------------

@pytest.mark.parametrize("command", sorted(COMMANDS))
def test_tree_with_a_gene_missing_from_the_map_is_skipped_with_the_gene_named(tmp_path, command):
    write_inputs(tmp_path, {"GF1": TREE_UNKNOWN_GENE, "GF2": TREE_GD})
    imap = tmp_path / "imap"
    imap.write_text("".join(l for l in imap.read_text().splitlines(True) if not l.startswith("Z_9")))
    p = run(tmp_path, command, "--skip_trees_with_unmapped_genes")
    assert p.returncode == 0 and no_traceback(p), p.stderr[-1500:]
    rows = skipped_rows(tmp_path / "out" / "skipped_trees.tsv")
    assert [r["tree_id"] for r in rows] == ["GF1"]
    assert "1 of 5 genes are not in --input_imap" in rows[0]["reason"] and "Z_9" in rows[0]["reason"]
    if command == "Phylo_Rooter":
        # before: the tree was rooted with a species guessed from the gene name
        assert not (tmp_path / "out" / "GF1.nwk").exists()
        assert (tmp_path / "out" / "GF2.nwk").exists()


@pytest.mark.parametrize("command", sorted(COMMANDS))
def test_exit_code_1_when_no_listed_tree_can_be_processed(tmp_path, command):
    write_inputs(tmp_path, {"GF1": TREE_UNKNOWN_GENE})
    imap = tmp_path / "imap"
    imap.write_text("".join(l for l in imap.read_text().splitlines(True) if not l.startswith("Z_9")))
    p = run(tmp_path, command, "--skip_trees_with_unmapped_genes")
    assert p.returncode == 1 and no_traceback(p), (p.returncode, p.stderr[-1500:])
    assert "None of the 1 gene trees listed in" in p.stderr
    assert len(skipped_rows(tmp_path / "out" / "skipped_trees.tsv")) == 1


def test_tree_with_a_species_missing_from_the_species_tree_is_skipped(tmp_path):
    write_inputs(tmp_path, {"GF1": TREE_UNKNOWN_GENE, "GF2": TREE_GD})  # Z_9 -> species Z
    p = run(tmp_path, "GD_Detector")
    assert p.returncode == 0 and no_traceback(p), p.stderr[-1500:]
    rows = skipped_rows(tmp_path / "out" / "skipped_trees.tsv")
    assert [r["tree_id"] for r in rows] == ["GF1"]
    assert "species 'Z' (gene Z_9) is not in the species tree" in rows[0]["reason"]
    assert "1 species in --input_imap" in p.stderr


def test_haplofinder_keeps_trees_with_species_outside_the_species_tree(tmp_path, caplog):
    """Bundled example 17 has arh/ari/ard in the map and ARH/ARI/ARD in the tree."""
    import argparse

    from phylotracer import input_checks

    write_inputs(tmp_path, {"GF1": TREE_UNKNOWN_GENE, "GF2": TREE_GD})  # Z_9 -> species Z, not in the tree
    skipped = {}
    for command in ("HaploFinder", "GD_Detector"):
        input_checks.reset_skipped_trees()
        args = argparse.Namespace(
            command=command, input_GF_list=str(tmp_path / "gf.txt"),
            input_imap=str(tmp_path / "imap"), input_sps_tree=str(tmp_path / "sp.nwk"),
        )
        with caplog.at_level("WARNING"):
            report = input_checks.preflight(args)
        skipped[command] = (report.n_trees_skipped, [row[0] for row in input_checks.skipped_trees()])
    input_checks.reset_skipped_trees()
    assert skipped["HaploFinder"] == (0, [])
    assert skipped["GD_Detector"] == (1, ["GF1"])
    assert "HaploFinder places them at an unknown position" in caplog.text


def test_no_species_of_the_map_in_the_species_tree_is_refused(tmp_path):
    write_inputs(tmp_path, {"GF1": TREE_GD}, species_tree="(((P,Q),(R,S)),T);")
    p = run(tmp_path, "GD_Detector")
    assert_refused(p, tmp_path, "--input_sps_tree", "none of the 5 species", "sp.nwk")


# ----------------------------------------------------------------------
# gene trees the command itself cannot use
# ----------------------------------------------------------------------

@pytest.mark.parametrize("threads", ["1", "2"])
@pytest.mark.parametrize("mixed", [False, True])
def test_loss_tracker_refuses_unrooted_gene_trees_before_any_output(tmp_path, threads, mixed):
    families = {"GF1": TREE_GD} if mixed else {}
    families["GF2"] = TREE_UNROOTED.replace("_1", "_3")
    write_inputs(tmp_path, families)
    p = run(tmp_path, "GD_Loss_Tracker", "--threads", threads, "--skip_trees_with_errors")
    assert_refused(p, tmp_path, "GF2", "GF2.nwk", "root has 3 children", "Phylo_Rooter")


def test_only_unrooted_gene_trees_are_all_skipped_with_exit_code_1(tmp_path):
    command = "GD_Detector"
    write_inputs(tmp_path, {"GF1": TREE_UNROOTED, "GF2": TREE_UNROOTED.replace("_1", "_2")})
    p = run(tmp_path, command)
    assert p.returncode == 1 and no_traceback(p), (p.returncode, p.stderr[-1500:])
    rows = skipped_rows(tmp_path / "out" / "skipped_trees.tsv")
    assert [r["tree_id"] for r in rows] == ["GF1", "GF2"]
    assert all(r["stage"] == command and "the root has 3 children" in r["reason"] for r in rows)
    assert "None of the 2 gene trees listed in" in p.stderr


def test_gene_tree_with_a_repeated_leaf_is_skipped(tmp_path):
    write_inputs(tmp_path, {"GF1": TREE_NO_GD.replace("B_1", "A_1"), "GF2": TREE_GD})
    p = run(tmp_path, "GD_Detector")
    assert p.returncode == 0 and no_traceback(p), p.stderr[-1500:]
    rows = skipped_rows(tmp_path / "out" / "skipped_trees.tsv")
    assert [r["tree_id"] for r in rows] == ["GF1"] and "gene 'A_1' is a leaf more than once" in rows[0]["reason"]


# ----------------------------------------------------------------------
# a tree that fails while it is processed
# ----------------------------------------------------------------------

def _three_families(tmp_path):
    write_inputs(tmp_path, {"GF1": TREE_GD, "GF2": TREE_NO_GD.replace("_1", "_5"), "GF3": TREE_GD_2})


def _fail_on_five_leaves(original):
    def patched(tree, *args, **kwargs):
        if len(tree) == 5:
            raise RuntimeError("planted failure\nsecond line")
        return original(tree, *args, **kwargs)
    return patched


def _text_outputs(directory):
    return {
        p.name: p.read_bytes()
        for p in sorted(directory.iterdir())
        if p.is_file() and p.name not in ("skipped_trees.tsv", "run_info.json")
    }


@pytest.mark.parametrize("accept", [False, True], ids=["default", "skip_trees_with_errors"])
@pytest.mark.parametrize("command,module_name,function_name", [
    ("GD_Detector", "GD_Detector", "find_dup_node"),
    ("Phylo_Rooter", "Phylo_Rooter", "_canonical_start_tree"),
    ("GD_Loss_Tracker", "GD_Loss_Tracker", "annotate_gene_tree"),
])
def test_a_tree_that_fails_during_processing_is_skipped_without_partial_output(
    tmp_path, monkeypatch, command, module_name, function_name, accept
):
    """An unexpected error: the tree is skipped, the others are written; exit code 1
    unless --skip_trees_with_errors is given (then 0)."""
    import importlib

    module = importlib.import_module(f"phylotracer.{module_name}")
    with_failure, reference = tmp_path / "a", tmp_path / "b"
    with_failure.mkdir()
    reference.mkdir()
    _three_families(with_failure)
    _three_families(reference)
    # reference: the failing family is simply not listed
    gf = reference / "gf.txt"
    gf.write_text("".join(l for l in gf.read_text().splitlines(True) if not l.startswith("GF2\t")))

    mode = []
    assert run_main(monkeypatch, reference, command, *COMMANDS[command], *mode, "--output_dir", "out") == 0
    monkeypatch.setattr(module, function_name, _fail_on_five_leaves(getattr(module, function_name)))
    extra = ["--skip_trees_with_errors"] + mode if accept else mode
    assert run_main(monkeypatch, with_failure, command, *COMMANDS[command], "--output_dir", "out", *extra) == (
        0 if accept else 1)

    rows = skipped_rows(with_failure / "out" / "skipped_trees.tsv")
    assert [(r["tree_id"], r["stage"], r["category"], r["reason"]) for r in rows] == [
        ("GF2", command, "unexpected_error", "RuntimeError: planted failure")
    ]
    # the other two trees give exactly the output of a run without the failing tree; the Phylo_Rooter
    # stat_matrix.csv and root_basis.tsv have one row per input tree, the failing one as not_rooted / skipped
    outputs = _text_outputs(with_failure / "out")
    if command == "Phylo_Rooter":
        lines = outputs["stat_matrix.csv"].decode().splitlines(True)
        failed = [line for line in lines if line.startswith("GF2_1,")]
        assert len(failed) == 1 and ",not_rooted," in failed[0]
        outputs["stat_matrix.csv"] = "".join(line for line in lines if line not in failed).encode()
        basis = outputs["root_basis.tsv"].decode().splitlines(True)
        assert "GF2\tskipped\tNA\tNA\tNA\n" in basis
        outputs["root_basis.tsv"] = "".join(line for line in basis if not line.startswith("GF2\t")).encode()
    assert outputs == _text_outputs(reference / "out")
    assert len(_text_outputs(reference / "out")) >= 2


# ----------------------------------------------------------------------
# problems in a shared file: refused before any output
# ----------------------------------------------------------------------

def test_duplicate_family_id_is_refused_with_both_lines(tmp_path):
    write_inputs(tmp_path, {"GF1": TREE_GD, "GF2": TREE_NO_GD})
    gf = tmp_path / "gf.txt"
    gf.write_text(gf.read_text().replace("GF2\t", "GF1\t"))
    p = run(tmp_path, "GD_Detector")
    assert_refused(p, tmp_path, "--input_GF_list", "gf.txt", "family ID 'GF1' is listed on line 1 and again on line 2")


@pytest.mark.parametrize("option,name", [
    ("--input_GF_list", "gf.txt"), ("--input_imap", "imap"), ("--input_sps_tree", "sp.nwk"),
])
@pytest.mark.parametrize("state", ["missing", "empty"])
def test_missing_or_empty_shared_file_is_refused(tmp_path, option, name, state):
    write_inputs(tmp_path, {"GF1": TREE_GD})
    if state == "missing":
        (tmp_path / name).unlink()
    else:
        (tmp_path / name).write_text("")
    p = run(tmp_path, "Phylo_Rooter")
    assert_refused(p, tmp_path, option, name, "file not found" if state == "missing" else "file is empty")


def test_tree_list_line_with_one_column_is_refused_with_file_and_line(tmp_path):
    write_inputs(tmp_path, {"GF1": TREE_GD})
    with open(tmp_path / "gf.txt", "a") as handle:
        handle.write("\nGF2_without_a_path\n")
    p = run(tmp_path, "GD_Detector")
    assert_refused(p, tmp_path, "--input_GF_list", "gf.txt, line 3", "expected two tab-separated columns")


def test_map_line_with_one_column_is_refused_with_file_and_line(tmp_path):
    write_inputs(tmp_path, {"GF1": TREE_GD})
    with open(tmp_path / "imap", "a") as handle:
        handle.write("gene_without_species\n")
    p = run(tmp_path, "GD_Detector")
    assert_refused(p, tmp_path, "--input_imap", "imap, line 10", "expected two tab-separated columns")


def test_gene_mapped_to_two_species_is_refused_with_both_lines(tmp_path):
    write_inputs(tmp_path, {"GF1": TREE_GD})
    with open(tmp_path / "imap", "a") as handle:
        handle.write("A_1\tB\n")
    p = run(tmp_path, "GD_Detector")
    assert_refused(p, tmp_path, "--input_imap", "gene 'A_1' is mapped to species 'A' on line 1 and to 'B' on line 10")


def test_species_tree_that_is_not_newick_is_refused(tmp_path):
    write_inputs(tmp_path, {"GF1": TREE_GD}, species_tree="(((A,B),(C,D)),E")
    p = run(tmp_path, "GD_Detector")
    assert_refused(p, tmp_path, "--input_sps_tree", "sp.nwk", "cannot parse")


def test_species_listed_twice_in_the_species_tree_is_refused(tmp_path):
    write_inputs(tmp_path, {"GF1": TREE_GD}, species_tree="(((A,B),(C,A)),E);")
    p = run(tmp_path, "GD_Detector")
    assert_refused(p, tmp_path, "--input_sps_tree", "more than once", "A")


def test_comment_and_blank_lines_in_the_tree_list_are_ignored(tmp_path):
    write_inputs(tmp_path, {"GF1": TREE_GD})
    gf = tmp_path / "gf.txt"
    gf.write_text("# my families\n\n" + gf.read_text())
    p = run(tmp_path, "GD_Detector")
    assert p.returncode == 0, p.stderr[-1500:]
    assert skipped_rows(tmp_path / "out" / "skipped_trees.tsv") == []
    assert "GF1\t" in (tmp_path / "out" / "gd_result_relaxed.txt").read_text()


# ----------------------------------------------------------------------
# option values: an error is an error (non-zero exit code)
# ----------------------------------------------------------------------

@pytest.mark.parametrize("args", [["--weights", "0.3", "0.1", "0.3", "0.1", "0.1", "0.1"],
                                  ["--root_mode", "composite"], ["--root_mode", "score"]])
def test_rooter_removed_composite_options_are_refused(tmp_path, args):
    write_inputs(tmp_path, {"GF1": TREE_GD})
    p = run(tmp_path, "Phylo_Rooter", *args)
    assert_refused(p, tmp_path, "composite score", "Remove --root_mode and --weights")


def test_distance_mode_2_without_species_tree_is_refused(tmp_path):
    write_inputs(tmp_path, {"GF1": TREE_GD})
    p = cli(tmp_path, "Tree_Comparator", "--input_GF_list", "gf.txt", "--input_imap", "imap",
            "--mode", "2", "--output_dir", "distance")
    assert_refused(p, tmp_path, "--mode 2 requires --input_sps_tree")
    assert not (tmp_path / "distance").exists(), "a refused run must not leave output files"


def test_loss_tracker_gd_node_with_an_unknown_species_is_refused(tmp_path):
    write_inputs(tmp_path, {"GF1": TREE_GD})
    p = run(tmp_path, "GD_Loss_Tracker", "--gd_node", "A,Nobody")
    assert p.returncode == 2 and no_traceback(p), (p.returncode, p.stderr[-1500:])
    assert "--gd_node: cannot find the MRCA of 'A' and 'Nobody'" in p.stderr


def test_good_inputs_still_exit_zero(tmp_path):
    write_inputs(tmp_path, {"GF1": TREE_GD, "GF2": TREE_GD_2}, species_tree=SPECIES_TREE)
    for command in sorted(COMMANDS):
        p = cli(tmp_path, command, *COMMANDS[command], "--output_dir", f"out_{command}")
        assert p.returncode == 0 and no_traceback(p), (command, p.stderr[-1500:])


@pytest.mark.parametrize("threads", [1, 2])
def test_loss_batch_api_does_not_swallow_root_error(tmp_path, threads):
    from phylotracer import gene_id_transfer, num_sptree, read_phylo_tree
    from phylotracer.GD_Loss_Tracker import get_path_str_num_dic
    from phylotracer.input_checks import InputError

    write_inputs(tmp_path, {"GF1": TREE_GD, "GF2": TREE_UNROOTED.replace("_1", "_3")})
    sptree = read_phylo_tree(str(tmp_path / "sp.nwk"))
    num_sptree(sptree)
    mapping = gene_id_transfer(str(tmp_path / "imap"))
    files = {key: str(tmp_path / f"{key}.nwk") for key in ("GF1", "GF2")}
    with pytest.raises(InputError, match="GF2"):
        get_path_str_num_dic(files, sptree, *mapping, threads=threads)
