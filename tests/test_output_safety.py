"""Results must belong to one invocation, including in embedded use."""
from pathlib import Path
import json

import pytest
from phylotracer import Phylo_Tracer as cli


def invoke(path, out, command="BranchLength_NumericConverter", extra=()):
    args = cli._parser.parse_args([command, "--input_GF_list", str(path/"list"),
                                   "--output_dir", str(out), *extra])
    return cli.run_command(args, cli.COMMAND_HANDLERS[command])


def test_result_directory_is_exclusive(tmp_path):
    cwd = Path.cwd()
    (tmp_path/"a.nwk").write_text("((a:1,b:1),c);")
    listing = tmp_path/"list"
    listing.write_text("a\ta.nwk\nb\ta.nwk\n")
    out = tmp_path/"run"
    assert invoke(tmp_path, out) == 0
    previous = {p: p.read_bytes() for p in out.iterdir()}
    listing.write_text("b\ta.nwk\n")
    assert invoke(tmp_path, out) == 2
    assert previous == {p: p.read_bytes() for p in out.iterdir()}
    other = tmp_path/"new"
    other.mkdir()
    (tmp_path/"link").symlink_to(other, target_is_directory=True)
    assert invoke(tmp_path, tmp_path/"link") == 2
    listing.write_text("../leak\ta.nwk\n")
    assert invoke(tmp_path, other) == 2
    assert not (tmp_path/"leak.nwk").exists()
    listing.write_text("b\ta.nwk\n")
    assert invoke(tmp_path, other) == 0
    assert [p.name for p in other.glob("*.nwk")] == ["b.nwk"]
    assert len(json.loads((other/"run_info.json").read_text())["source_sha256"]) == 64
    assert Path.cwd() == cwd


@pytest.mark.parametrize("command", ["OrthoFilter_LB", "OrthoFilter_Mono"])
def test_keep_foreign_files(tmp_path, command):
    (tmp_path/"a.nwk").write_text("((a:1,b:1),c);")
    (tmp_path/"list").write_text("f\ta.nwk\n")
    (tmp_path/"sp").write_text("((A,B),C);")
    (tmp_path/"map").write_text("a\tA\nb\tB\nc\tC\n")
    extra = ["--input_imap", str(tmp_path/"map")]
    if command.endswith("Mono"):
        extra += ["--input_taxa", str(tmp_path/"map"), "--input_sps_tree", str(tmp_path/"sp")]
    out = tmp_path/"out"
    (out/"pruned_tree").mkdir(parents=True)
    keep = out/"pruned_tree"/"user.txt"
    keep.write_text("private")
    assert invoke(tmp_path, out, command, extra) == 2
    assert keep.read_text() == "private"
    assert invoke(tmp_path, tmp_path/"fresh", command, extra) == 0
