"""GD_Visualizer and GD_Loss_Visualizer: ``--output_dir`` with fixed file names; ``--output`` is a deprecated alias.

Both commands take
``--output_dir`` like every other command. Old scripts that pass ``--output``
keep working and get a deprecation warning; giving both is refused.
"""

import pytest

from _cov_helpers import example, figure_text, needs_qt
from _release_helpers import cli

COMMANDS = {
    "GD_Visualizer": (
        "gd_visualizer", "gd_visualizer",
        ["--input_sps_tree", example("11_GD_Visualizer", "numed_sptree.nwk"),
         "--gd_result", example("11_GD_Visualizer", "gd_result_relaxed.txt"),
         "--input_imap", example("11_GD_Visualizer", "gene2sps.imap")],
    ),
    "GD_Loss_Visualizer": (
        "gd_loss_visualizer", "gd_loss_visualizer",
        ["--gd_loss_result", example("12_GD_Loss_Tracker", "gd_loss_tracker", "parsimony", "gd_loss.csv"),
         "--input_sps_tree", example("12_GD_Loss_Tracker", "gd_loss_tracker", "parsimony", "numed_sptree.nwk")],
    ),
}


@needs_qt
@pytest.mark.parametrize("command", sorted(COMMANDS))
def test_default_is_a_subfolder_with_a_fixed_file_name(tmp_path, command):
    folder, stem, args = COMMANDS[command]
    p = cli(tmp_path, command, *args)
    assert p.returncode == 0, p.stderr[-1500:]
    assert sorted(x.name for x in tmp_path.iterdir()) == [folder]
    assert sorted(x.name for x in (tmp_path / folder).iterdir()) == [f"{stem}.png", f"{stem}.svg", "run_info.json"]
    figure_text(tmp_path / folder / stem)
    assert "deprecated" not in p.stderr


@needs_qt
@pytest.mark.parametrize("command", sorted(COMMANDS))
def test_output_dir_holds_the_figure_and_run_info(tmp_path, command):
    _, stem, args = COMMANDS[command]
    p = cli(tmp_path, command, *args, "--output_dir", "figs/run1")
    assert p.returncode == 0, p.stderr[-1500:]
    assert sorted(x.name for x in (tmp_path / "figs" / "run1").iterdir()) == [f"{stem}.png", f"{stem}.svg", "run_info.json"]
    figure_text(tmp_path / "figs" / "run1" / stem)


@needs_qt
@pytest.mark.parametrize("command", sorted(COMMANDS))
@pytest.mark.parametrize("filename", ["figure", "figure.png", "figure.pdf"])
def test_deprecated_output_writes_pair_and_warns(tmp_path, command, filename):
    folder, _, args = COMMANDS[command]
    (tmp_path / "old").mkdir()
    p = cli(tmp_path, command, *args, "--output", f"old/{filename}")
    assert p.returncode == 0, p.stderr[-1500:]
    assert "--output is deprecated" in p.stderr and "--output_dir" in p.stderr
    figure_text(tmp_path / "old" / "figure")
    # The run record keeps the supplied path while both figures use the stem.
    assert {x.name for x in (tmp_path / "old").iterdir()} == {
        f"{filename}.run_info.json", "figure.png", "figure.svg",
    }
    assert not (tmp_path / folder).exists()


@pytest.mark.parametrize("command", sorted(COMMANDS))
def test_output_and_output_dir_together_are_refused(tmp_path, command):
    _, _, args = COMMANDS[command]
    p = cli(tmp_path, command, *args, "--output", "figure", "--output_dir", "d")
    assert p.returncode == 2
    assert "not both" in p.stderr
    assert list(tmp_path.iterdir()) == []


@pytest.mark.parametrize("command", sorted(COMMANDS))
def test_abbreviations_cannot_turn_one_option_into_the_other(command):
    from phylotracer.Phylo_Tracer import _parser

    _, _, args = COMMANDS[command]
    parsed = _parser.parse_args([command, *args, "--output", "figure"])
    assert (parsed.output, parsed.output_dir) == ("figure", None)
    parsed = _parser.parse_args([command, *args, "--output_dir", "d"])
    assert (parsed.output, parsed.output_dir) == (None, "d")
    # a shortened option name that fits both is an error, never one of them
    for prefix in ("--out", "--outp", "--outpu"):
        with pytest.raises(SystemExit) as exc:
            _parser.parse_args([command, *args, prefix, "x"])
        assert exc.value.code == 2


@pytest.mark.parametrize("command", sorted(COMMANDS))
def test_help_names_both_options(tmp_path, command):
    text = cli(tmp_path, command, "--help").stdout
    assert "--output_dir" in text and "Deprecated, use --output_dir" in text


@needs_qt
def test_legacy_manifest_preserves_neighbors_and_refuses_existing_sidecar(tmp_path):
    command = "GD_Visualizer"
    _, _, args = COMMANDS[command]
    neighbor = tmp_path / "figure.pdf.run_info.json.tmp"
    neighbor.write_text("keep")
    p = cli(tmp_path, command, *args, "--output", "figure.pdf")
    assert p.returncode == 0, p.stderr[-1500:]
    assert neighbor.read_text() == "keep"
    manifest = tmp_path / "other.pdf.run_info.json"
    manifest.write_text("reserved")
    p = cli(tmp_path, command, *args, "--output", "other.pdf")
    assert p.returncode == 2 and manifest.read_text() == "reserved"
    assert not (tmp_path / "other.pdf").exists()


@pytest.mark.parametrize("command", sorted(COMMANDS))
@pytest.mark.parametrize("existing_name, output_arg, broken_symlink", [
    ("prior.png", "prior.pdf", False),
    ("prior.svg", "prior.pdf", False),
    ("prior.png", "prior.PDF", False),
    ("prior.svg", "prior.PDF", True),
    ("prior.png", "prior.pdf", True),
    ("prior.pdf.run_info.json", "prior.pdf", True),
])
def test_legacy_output_preflights_real_targets_broken_symlinks_and_sidecar(
    tmp_path, command, existing_name, output_arg, broken_symlink
):
    _, _, args = COMMANDS[command]
    target = tmp_path / existing_name
    if broken_symlink:
        target.symlink_to(tmp_path / "does_not_exist_target")
    else:
        target.write_text("preserve-me")
    p = cli(tmp_path, command, *args, "--output", output_arg)
    assert p.returncode == 2
    assert "already exists" in p.stderr
    if broken_symlink:
        assert target.is_symlink()
    else:
        assert target.read_text() == "preserve-me"
    # No sidecar or companion figure created when refused.
    sidecar = tmp_path / f"{output_arg}.run_info.json"
    if existing_name != sidecar.name:
        assert not sidecar.exists() and not sidecar.is_symlink()
    other_ext = "prior.svg" if existing_name == "prior.png" else "prior.png"
    if existing_name in ("prior.png", "prior.svg"):
        assert not (tmp_path / other_ext).exists() and not (tmp_path / other_ext).is_symlink()
