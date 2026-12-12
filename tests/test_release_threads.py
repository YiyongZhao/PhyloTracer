"""B10: ``--threads`` must not change any output byte."""

import multiprocessing
import os
import time

import pytest

from phylotracer.input_checks import RunError
from phylotracer.parallel import map_ordered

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
    return families


def _files(directory):
    return {
        p.name: p.read_bytes()
        for p in sorted(directory.iterdir())
        if p.is_file() and p.name != "run_info.json"
    }


@pytest.mark.parametrize("command", ["Phylo_Rooter", "GD_Detector"])
def test_outputs_are_byte_identical_for_any_thread_count(tmp_path, command):
    write_inputs(tmp_path, _families())
    outputs = {}
    for threads in (1, 2, 5):
        p = cli(tmp_path, command, "--input_GF_list", "gf.txt", "--input_imap", "imap",
                "--input_sps_tree", "sp.nwk", "--output_dir", f"out{threads}", "--threads", threads)
        assert p.returncode == 0, p.stderr[-1500:]
        outputs[threads] = _files(tmp_path / f"out{threads}")
    assert len(outputs[1]) >= 3
    assert outputs[2] == outputs[1]
    assert outputs[5] == outputs[1]
    if command == "GD_Detector":
        # the unrooted tree is skipped in every run, in the same place
        assert [r["tree_id"] for r in skipped_rows(tmp_path / "out5" / "skipped_trees.tsv")] == ["UNROOTED"]
    else:
        assert sum(1 for name in outputs[1] if name.endswith(".nwk")) == len(_families())


def test_default_is_one_process_and_zero_is_rejected(tmp_path):
    write_inputs(tmp_path, {"GF1": TREE_GD})
    p = cli(tmp_path, "Phylo_Rooter", "--input_GF_list", "gf.txt", "--input_imap", "imap",
            "--input_sps_tree", "sp.nwk", "--threads", "0")
    assert p.returncode == 2 and "--threads" in p.stderr
    p = cli(tmp_path, "Phylo_Rooter", "--input_GF_list", "gf.txt", "--input_imap", "imap",
            "--input_sps_tree", "sp.nwk")
    assert p.returncode == 0 and "worker processes" not in p.stderr


@pytest.mark.skipif(multiprocessing.get_start_method() != "fork",
                    reason="the planted failure reaches the workers only when they are forked")
@pytest.mark.parametrize("command,module_name,function_name", [
    ("Phylo_Rooter", "Phylo_Rooter", "_canonical_start_tree"),
    ("GD_Detector", "GD_Detector", "find_dup_node"),
])
def test_a_tree_that_fails_in_a_worker_is_skipped_like_in_a_single_process(
    tmp_path, monkeypatch, command, module_name, function_name
):
    import importlib

    module = importlib.import_module(f"phylotracer.{module_name}")
    original = getattr(module, function_name)

    def patched(tree, *args, **kwargs):
        if len(tree) == 5:
            raise RuntimeError("planted failure")
        return original(tree, *args, **kwargs)

    monkeypatch.setattr(module, function_name, patched)
    families = {k: v for k, v in _families().items() if k != "UNROOTED"}
    for threads in (1, 3):
        work = tmp_path / f"t{threads}"
        work.mkdir()
        write_inputs(work, families)
        # an unexpected error: exit code 1 by default, 0 with --skip_trees_with_errors (test_release_skip_summary.py)
        assert run_main(monkeypatch, work, command, "--input_GF_list", "gf.txt", "--input_imap", "imap",
                        "--input_sps_tree", "sp.nwk", "--output_dir", "out", "--threads", threads,
                        "--skip_trees_with_errors") == 0
    rows = {t: skipped_rows(tmp_path / f"t{t}" / "out" / "skipped_trees.tsv") for t in (1, 3)}
    assert [(r["tree_id"], r["category"], r["reason"]) for r in rows[1]] == [
        (f"SC{i}", "unexpected_error", "RuntimeError: planted failure") for i in range(1, 5)
    ]
    assert [(r["tree_id"], r["stage"], r["reason"]) for r in rows[3]] == \
        [(r["tree_id"], r["stage"], r["reason"]) for r in rows[1]]
    one, three = _files(tmp_path / "t1" / "out"), _files(tmp_path / "t3" / "out")
    one.pop("skipped_trees.tsv"), three.pop("skipped_trees.tsv")  # tree paths differ between the two folders
    assert one == three


# ----------------------------------------------------------------------
# the ordered map itself
# ----------------------------------------------------------------------

_OFFSET = []


def _set_offset(value):
    del _OFFSET[:]
    _OFFSET.append(value)


def _slow_square(number):
    time.sleep(0.05 if number % 3 == 0 else 0.0)  # later items finish first
    return number * number + _OFFSET[0]


def _die(number):
    os._exit(7)


@pytest.mark.parametrize("threads", [1, 3])
def test_map_ordered_keeps_the_input_order(threads):
    result = list(map_ordered(_slow_square, range(12), threads=threads, initializer=_set_offset, initargs=(1000,)))
    assert result == [n * n + 1000 for n in range(12)]


def test_map_ordered_reports_a_dead_worker_instead_of_hanging():
    with pytest.raises(RunError, match="worker process ended unexpectedly"):
        list(map_ordered(_die, range(4), threads=2))
