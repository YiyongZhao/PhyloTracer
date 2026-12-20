"""B3: one version number, ``PhyloTracer --version`` and ``run_info.json``."""

import datetime
import hashlib
import json
import os
import platform
import re

import pytest

import phylotracer
from phylotracer import Phylo_Tracer, run_info
from phylotracer._version import __version__

from _release_helpers import REPO, TREE_GD, TREE_UNROOTED, cli, run_main, write_inputs

GD_ARGS = ("GD_Detector", "--input_GF_list", "gf.txt", "--input_imap", "imap",
           "--input_sps_tree", "sp.nwk", "--output_dir", "out")


def _read(*parts):
    with open(os.path.join(REPO, *parts), encoding="utf-8") as handle:
        return handle.read()


def _sha256(path):
    return hashlib.sha256(open(str(path), "rb").read()).hexdigest()


# ----------------------------------------------------------------------
# single source of the version
# ----------------------------------------------------------------------

def test_package_version_comes_from_the_version_module():
    assert phylotracer.__version__ == __version__
    assert re.fullmatch(r"\d+\.\d+\.\d+(?:\.dev\d+)?", __version__)


def test_pyproject_reads_the_version_from_the_package():
    text = _read("pyproject.toml")
    assert 'dynamic = ["version"]' in text
    assert 'version = {attr = "phylotracer._version.__version__"}' in text
    project = text.split("[project]", 1)[1].split("\n[", 1)[0]
    assert not re.search(r"^version\s*=", project, re.M), "no second, static version in [project]"


@pytest.mark.parametrize("parts,pattern", [
    ((".zenodo.json",), r'^  "version": "([^"]+)"'),
    (("CITATION.cff",), r'^version: "([^"]+)"'),
    (("Dockerfile",), r'^LABEL version="([^"]+)"'),
    (("docs", "conf.py"), r"^release = '([^']+)'"),
    (("README.md",), r"badge/Version-([0-9.a-z]+)-"),
])
def test_files_that_repeat_the_version_agree_with_the_package(parts, pattern):
    found = re.findall(pattern, _read(*parts), re.M)
    assert found == [__version__], (parts, found)


def test_banner_shows_the_version_and_no_stale_release_lines():
    assert f"Version: {__version__}" in Phylo_Tracer.BANNER
    assert "2023-7" not in Phylo_Tracer.BANNER and "XXXX" not in Phylo_Tracer.BANNER
    widths = {len(line) for line in Phylo_Tracer.BANNER.strip().splitlines()}
    assert len(widths) == 1, widths


def test_version_option_prints_one_line(tmp_path):
    p = cli(tmp_path, "--version")
    assert p.returncode == 0
    assert p.stdout == f"PhyloTracer {__version__}\n"


# ----------------------------------------------------------------------
# run_info.json
# ----------------------------------------------------------------------

def test_run_info_of_a_finished_run(tmp_path):
    write_inputs(tmp_path, {"GF1": TREE_GD, "GF2": TREE_UNROOTED})
    p = cli(tmp_path, *GD_ARGS, "--gd_support", "60")
    assert p.returncode == 0, p.stderr[-1500:]
    info = json.loads((tmp_path / "out" / "run_info.json").read_text())

    assert info["phylotracer_version"] == __version__
    assert info["command"] == "GD_Detector"
    assert info["command_line"][1:] == [*GD_ARGS, "--gd_support", "60"]
    assert info["working_directory"] == str(tmp_path.resolve()) or os.path.samefile(info["working_directory"], tmp_path)
    assert os.path.samefile(info["output_directory"], tmp_path / "out")
    assert info["status"] == "finished" and info["exit_code"] == 0 and info["error"] is None
    assert (info["n_trees_listed"], info["n_trees_skipped"]) == (2, 1)
    start = datetime.datetime.fromisoformat(info["start_time"])
    end = datetime.datetime.fromisoformat(info["end_time"])
    assert start <= end and info["duration_seconds"] >= 0
    assert info["python_version"] == platform.python_version()
    for package in ("ete3", "numpy", "pandas"):
        assert re.match(r"\d", info["dependencies"][package])
    assert info["git_commit"] is None or re.fullmatch(r"[0-9a-f]{40}", info["git_commit"])

    by_option = {entry["option"]: entry for entry in info["inputs"]}
    assert set(by_option) == {"--input_GF_list", "--input_imap", "--input_sps_tree"}
    assert by_option["--input_imap"]["sha256"] == _sha256(tmp_path / "imap")
    assert by_option["--input_sps_tree"]["sha256"] == _sha256(tmp_path / "sp.nwk")
    trees = by_option["--input_GF_list"]
    assert trees["sha256"] == _sha256(tmp_path / "gf.txt")
    assert os.path.samefile(trees["path"], tmp_path / "gf.txt")  # the user's file, not a temporary copy
    assert trees["n_listed_files"] == 2
    assert {k: v["sha256"] for k, v in trees["listed_files"].items()} == {
        "GF1": _sha256(tmp_path / "GF1.nwk"), "GF2": _sha256(tmp_path / "GF2.nwk"),
    }
    combined = hashlib.sha256()
    for family in ("GF1", "GF2"):
        combined.update(f"{family}\t{_sha256(tmp_path / (family + '.nwk'))}\n".encode())
    assert trees["listed_files_sha256"] == combined.hexdigest()


def test_run_info_records_a_run_without_usable_trees_as_failed(tmp_path):
    write_inputs(tmp_path, {"GF1": TREE_UNROOTED})
    p = cli(tmp_path, *GD_ARGS)
    assert p.returncode == 1
    info = json.loads((tmp_path / "out" / "run_info.json").read_text())
    assert info["status"] == "failed" and info["exit_code"] == 1
    assert info["error"] == "no listed gene tree could be processed"
    assert (info["n_trees_listed"], info["n_trees_skipped"]) == (1, 1)


def test_refused_run_writes_no_run_info(tmp_path):
    write_inputs(tmp_path, {"GF1": TREE_GD})
    (tmp_path / "imap").write_text("")
    p = cli(tmp_path, *GD_ARGS)
    assert p.returncode == 2
    assert not (tmp_path / "out").exists()


def test_run_info_records_an_unexpected_failure_and_the_traceback_is_kept(tmp_path, monkeypatch):
    write_inputs(tmp_path, {"GF1": TREE_GD})

    def boom(cli_args):
        raise ZeroDivisionError("planted")

    monkeypatch.setitem(Phylo_Tracer.COMMAND_HANDLERS, "GD_Detector", boom)
    with pytest.raises(ZeroDivisionError):
        run_main(monkeypatch, tmp_path, *GD_ARGS)
    info = json.loads((tmp_path / "out" / "run_info.json").read_text())
    assert info["status"] == "failed" and info["exit_code"] == 1
    assert info["error"] == "ZeroDivisionError: planted"
    assert info["end_time"] is not None


def test_tree_comparator_writes_run_info_into_its_output_dir(tmp_path):
    write_inputs(tmp_path, {"GF1": TREE_GD, "GF2": TREE_GD.replace("_1", "_3").replace("_2", "_4")})
    p = cli(tmp_path, "Tree_Comparator", "--input_GF_list", "gf.txt", "--input_imap", "imap",
            "--mode", "1", "--output_dir", "dist")
    assert p.returncode == 0, p.stderr[-1500:]
    info = json.loads((tmp_path / "dist" / "run_info.json").read_text())
    assert info["command"] == "Tree_Comparator" and info["status"] == "finished"
    assert (tmp_path / "dist" / "skipped_trees.tsv").exists()
    assert (tmp_path / "dist" / "tree_comparator_mode1.tsv").exists()


def test_git_commit_is_a_full_hash_or_absent():
    commit, modified = run_info.git_commit()
    if commit is None:
        assert modified is None
    else:
        assert re.fullmatch(r"[0-9a-f]{40}", commit) and modified in (True, False, None)
