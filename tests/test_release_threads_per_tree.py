"""``--threads`` on the per-tree commands added after Phylo_Rooter / GD_Detector / Tree_Comparator.

Every output file must be byte-identical for any number of worker processes,
and a tree that fails inside a worker must be skipped exactly as in one process.
"""

import multiprocessing

import pytest

from _release_helpers import (
    TREE_GD,
    TREE_NO_GD,
    TREE_UNROOTED,
    cli,
    run_main,
    skipped_rows,
    write_inputs,
)


def _families():
    families = {}
    for index in range(1, 5):
        a, b = 2 * index + 9, 2 * index + 10
        families[f"GD{index}"] = TREE_GD.replace("_1", f"_{a}").replace("_2", f"_{b}")
        families[f"SC{index}"] = TREE_NO_GD.replace("_1", f"_{a + 20}")
    families["UNROOTED"] = TREE_UNROOTED.replace("_1", "_40")
    families["CONFLICT"] = "(((A_41:1,C_41:1)90:1,(B_41:1,D_41:1)90:1)95:1,(E_41:3,(A_42:1,B_42:2)80:1)70:1);"
    families["LOWSUP"] = "(((A_43:1e-05,B_43:1)30:1,(C_43:1,D_43:1)40:1)95:1,E_43:3);"
    families["NESTED"] = "((((A_44:1,B_44:1)90:1,(C_44:1,(A_45:1,D_44:1)95:1)90:1)95:1,(B_45:1,E_44:1)99:1)99:1,E_45:3);"
    families["LONG"] = "(((A_46:1,B_46:40)90:1,(C_46:1,D_46:1)90:1)95:1,E_46:3);"
    return families


def _write(tmp_path, command=None):
    families = _families()
    if command == "GD_Loss_Tracker":
        # This command rejects unrooted input before starting any workers.
        del families["UNROOTED"]
    genes = write_inputs(tmp_path, families)
    # two lineages for OrthoFilter_Mono: (A, B) and (C, D, E)
    (tmp_path / "taxa").write_text("".join(f"{g}\t{'L1' if g[0] in 'AB' else 'L2'}\n" for g in sorted(genes)))
    return genes


COMMANDS = {
    "PhyloTree_CollapseExpand": ["--input_GF_list", "gf.txt", "--support_value", "50", "--revert"],
    "PhyloSupport_Scaler": ["--input_GF_list", "gf.txt", "--scale_to", "1"],
    "BranchLength_NumericConverter": ["--input_GF_list", "gf.txt", "--decimal_place", "3"],
    "OrthoFilter_LB": ["--input_GF_list", "gf.txt", "--input_imap", "imap", "--rrbr_cutoff", "2",
                       "--srbr_cutoff", "2"],
    "OrthoFilter_Mono": ["--input_GF_list", "gf.txt", "--input_imap", "imap", "--input_taxa", "taxa",
                         "--input_sps_tree", "sp.nwk"],
    "GD_Loss_Tracker": ["--input_GF_list", "gf.txt", "--input_imap", "imap", "--input_sps_tree", "sp.nwk"],
}


def _files(directory):
    """Every output file below ``directory`` (sub-folders included), except run_info.json."""
    return {
        str(p.relative_to(directory)): p.read_bytes()
        for p in sorted(directory.rglob("*"))
        if p.is_file() and p.name != "run_info.json"
    }


@pytest.mark.parametrize("command", sorted(COMMANDS))
def test_outputs_are_byte_identical_for_one_and_three_processes(tmp_path, command):
    _write(tmp_path, command)
    outputs = {}
    for threads in (1, 3):
        p = cli(tmp_path, command, *COMMANDS[command], "--output_dir", f"out{threads}", "--threads", threads)
        assert p.returncode == 0, p.stderr[-1500:]
        outputs[threads] = _files(tmp_path / f"out{threads}")
        if threads == 3:
            assert "Using 3 worker processes" in p.stderr
    assert len(outputs[1]) >= 3, sorted(outputs[1])
    assert outputs[3] == outputs[1]


@pytest.mark.parametrize("command", sorted(COMMANDS))
def test_threads_must_be_positive_and_default_is_one_process(tmp_path, command):
    _write(tmp_path, command)
    p = cli(tmp_path, command, *COMMANDS[command], "--threads", "0")
    assert p.returncode == 2 and "--threads" in p.stderr
    assert "--threads" in cli(tmp_path, command, "--help").stdout
    p = cli(tmp_path, command, *COMMANDS[command], "--output_dir", "out")
    assert p.returncode == 0, p.stderr[-1500:]
    assert "worker processes" not in p.stderr


def test_gd_ids_continue_across_trees_like_in_one_process(tmp_path):
    """GD_Loss_Tracker numbers GDs per tree in the workers and shifts them in input order."""
    _write(tmp_path, "GD_Loss_Tracker")
    for threads in (1, 4):
        p = cli(tmp_path, *["GD_Loss_Tracker"] + COMMANDS["GD_Loss_Tracker"], "--output_dir", f"o{threads}",
                "--threads", threads)
        assert p.returncode == 0, p.stderr[-1500:]
    lines = (tmp_path / "o4" / "gd_loss.csv").read_text().splitlines()
    header = lines[0].split(",")
    column = next(i for i, name in enumerate(header) if name.strip().lower() in ("gd id", "gd_id"))
    gd_ids = sorted({int(line.split(",")[column]) for line in lines[1:] if line.split(",")[column].isdigit()})
    assert gd_ids == list(range(1, len(gd_ids) + 1)) and len(gd_ids) >= 4
    assert (tmp_path / "o4" / "gd_loss.csv").read_bytes() == (tmp_path / "o1" / "gd_loss.csv").read_bytes()


PLANTED = {
    # command: (module, function that is made to fail for the 5-gene trees)
    "PhyloTree_CollapseExpand": ("PhyloTree_CollapseExpand", "collapse_nodes"),
    "PhyloSupport_Scaler": ("PhyloSupport_Scaler", "scale_support"),
    "BranchLength_NumericConverter": ("BranchLength_NumericConverter", "trans_branch_length"),
    "OrthoFilter_LB": ("OrthoFilter_LB", "remove_long_branches"),
    "OrthoFilter_Mono": ("OrthoFilter_Mono", "prune_nested_genes"),
    "GD_Loss_Tracker": ("GD_Loss_Tracker", "find_dup_node"),
}


@pytest.mark.skipif(multiprocessing.get_start_method() != "fork",
                    reason="the planted failure reaches the workers only when they are forked")
@pytest.mark.parametrize("command", sorted(PLANTED))
def test_a_tree_that_fails_in_a_worker_is_skipped_like_in_one_process(tmp_path, monkeypatch, command):
    import importlib

    module_name, function_name = PLANTED[command]
    module = importlib.import_module(f"phylotracer.{module_name}")
    original = getattr(module, function_name)

    def planted(*args, **kwargs):
        tree = args[0] if args else next(iter(kwargs.values()))
        # the single-copy families have 5 genes
        if len(tree) == 5:
            raise RuntimeError("planted failure")
        return original(*args, **kwargs)

    monkeypatch.setattr(module, function_name, planted)
    for threads in (1, 3):
        work = tmp_path / f"t{threads}"
        work.mkdir()
        _write(work, command)
        # an unexpected error: exit code 1 by default, 0 with --skip_trees_with_errors
        assert run_main(monkeypatch, work, command, *COMMANDS[command], "--output_dir", "out",
                        "--threads", threads, "--skip_trees_with_errors") == 0
    rows = {t: skipped_rows(tmp_path / f"t{t}" / "out" / "skipped_trees.tsv") for t in (1, 3)}
    failed = [r["tree_id"] for r in rows[1] if r["category"] == "unexpected_error"]
    assert {f"SC{i}" for i in range(1, 5)} <= set(failed)
    assert all(r["reason"] == "RuntimeError: planted failure" for r in rows[1] if r["category"] == "unexpected_error")
    assert [(r["tree_id"], r["stage"], r["category"], r["reason"]) for r in rows[3]] == \
        [(r["tree_id"], r["stage"], r["category"], r["reason"]) for r in rows[1]]
    one, three = _files(tmp_path / "t1" / "out"), _files(tmp_path / "t3" / "out")
    one.pop("skipped_trees.tsv"), three.pop("skipped_trees.tsv")  # tree paths differ between the two folders
    assert one == three
    # a failed tree leaves no output file of its own
    assert not any(name.startswith("SC1.") or "/SC1." in name for name in one), sorted(one)


# ----------------------------------------------------------------------
# figures: Tree_Visualizer and OrthoFilter_* --visual
# ----------------------------------------------------------------------
# Qt writes a creation time and orders font objects differently from run to
# run, so a PDF differs in bytes even between two runs with one process. The
# drawn page (the decoded content stream) must be the same; every other
# output file must be byte-identical.

from _cov_helpers import needs_qt  # noqa: E402


def _drawn_pages(path):
    from pypdf import PdfReader

    return [page.get_contents().get_data() for page in PdfReader(str(path)).pages]


def _compare_with_figures(one, three):
    assert sorted(one) == sorted(three)
    pngs = [name for name in one if name.endswith(".png")]
    svgs = [name for name in one if name.endswith(".svg")]
    assert pngs and svgs and not any(name.endswith(".pdf") for name in one)
    for name in one:
        assert one[name].read_bytes() == three[name].read_bytes(), name


def _paths(directory):
    return {str(p.relative_to(directory)): p for p in sorted(directory.rglob("*"))
            if p.is_file() and p.name != "run_info.json"}


@needs_qt
def test_tree_visualizer_draws_the_same_pages_with_three_processes(tmp_path):
    genes = _write(tmp_path)
    (tmp_path / "cat").write_text("".join(f"{g}\tfam{g[0]}\n" for g in sorted(genes)))
    for threads in (1, 3):
        # the family map is drawn in the main process before the gene trees: the
        # workers must not be forked from it (they are started with "spawn")
        p = cli(tmp_path, "Tree_Visualizer", "--input_GF_list", "gf.txt", "--input_imap", "imap",
                "--input_sps_tree", "sp.nwk", "--visual_gd", "--gene_categories", "cat",
                "--output_dir", f"v{threads}", "--threads", threads)
        assert p.returncode == 0, p.stderr[-1500:]
    one, three = _paths(tmp_path / "v1"), _paths(tmp_path / "v3")
    assert "genefamily_map2_sptree.png" in one and "genefamily_map2_sptree.svg" in one
    assert "GD1.png" in one and "GD1.svg" in one
    _compare_with_figures(one, three)


@needs_qt
@pytest.mark.parametrize("command", ["OrthoFilter_LB", "OrthoFilter_Mono"])
def test_orthofilter_visual_pages_are_the_same_with_three_processes(tmp_path, command):
    _write(tmp_path)
    for threads in (1, 3):
        p = cli(tmp_path, command, *COMMANDS[command], "--visual", "--output_dir", f"v{threads}",
                "--threads", threads)
        assert p.returncode == 0, p.stderr[-1500:]
    _compare_with_figures(_paths(tmp_path / "v1"), _paths(tmp_path / "v3"))
