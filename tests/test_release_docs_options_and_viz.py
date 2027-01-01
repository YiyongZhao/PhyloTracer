"""Every option used in the docs exists; the output-option convention holds; missing PyQt5 gives a clear error."""
import argparse
import glob
import os
import re
import subprocess
import sys

import pytest

from phylotracer.Phylo_Tracer import TREE_RENDERING_COMMANDS, _parser

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SUBCOMMANDS = next(a for a in _parser._actions if isinstance(a, argparse._SubParsersAction)).choices
OPTIONS = {c: {s for a in p._actions for s in a.option_strings} for c, p in SUBCOMMANDS.items()}
COMMAND_LINE = re.compile(r"(?:PhyloTracer|Phylo_Tracer(?:\.py)?|run_cmd \S+ \d)\s+([A-Za-z_]+)\b(.*)")
OPTION = re.compile(r"(?<![\w-])(--[A-Za-z][\w-]*)")


def _documents():
    names = ["README.md", os.path.join("example_data", "README.md"), os.path.join("example_data", "run_all_examples.sh")]
    names += sorted(os.path.relpath(p, REPO) for p in glob.glob(os.path.join(REPO, "docs", "*.rst")))
    return [n for n in names if os.path.exists(os.path.join(REPO, n))]


def test_every_option_used_in_the_documents_exists():
    unknown, seen = [], 0
    for name in _documents():
        with open(os.path.join(REPO, name), encoding="utf-8") as handle:
            text = handle.read()
        for line in text.replace("\\\n", " ").splitlines():
            for match in COMMAND_LINE.finditer(line):
                command = match.group(1)
                if command not in SUBCOMMANDS:
                    continue
                for option in OPTION.findall(match.group(2)):
                    seen += 1
                    if option not in OPTIONS[command]:
                        unknown.append((name, command, option))
        current = None  # option lists under a heading that names a command
        for line in text.splitlines():
            heading = re.match(r"^#{2,4}\s+`?([A-Za-z_]+)`?\s*$", line)
            if heading:
                current = heading.group(1) if heading.group(1) in SUBCOMMANDS else None
                continue
            listed = re.match(r"^\s{2,}(--[A-Za-z][\w-]*)\s{2,}", line)
            if current and listed:
                seen += 1
                if listed.group(1) not in OPTIONS[current]:
                    unknown.append((name, current, listed.group(1)))
    assert seen > 200, seen  # the scan found the command lines and option lists
    assert unknown == []


def test_every_command_takes_output_dir_and_output_is_only_a_deprecated_alias():
    assert all("--output_dir" in o for o in OPTIONS.values())
    # The legacy --output option supplies a stem for the PNG and SVG pair.
    assert {c for c, o in OPTIONS.items() if "--output" in o} == {"GD_Visualizer", "GD_Loss_Visualizer"}


@pytest.mark.parametrize("args", [["Tree_Visualizer", "--help"], ["Hybrid_Visualizer", "--hyde_out", "x", "--input_sps_tree", "y"],
                                  ["OrthoFilter_LB", "--input_GF_list", "x", "--input_imap", "y", "--visual"]])
def test_missing_pyqt5_stops_tree_drawing_commands_with_advice(args, tmp_path):
    code = ("import sys; sys.modules['PyQt5'] = None\n"
            "from phylotracer.Phylo_Tracer import main\n"
            "sys.argv = ['PhyloTracer'] + sys.argv[1:]\nmain()\n")
    p = subprocess.run([sys.executable, "-c", code, *args], capture_output=True, text=True, cwd=tmp_path,
                       env=dict(os.environ, PYTHONPATH=REPO), timeout=300)
    if "--help" in args:
        assert p.returncode == 0  # help still works
        return
    assert p.returncode == 2, p.stderr[-400:]
    assert 'pip install ".[viz]"' in p.stderr and "Traceback" not in p.stderr
    assert not any(tmp_path.iterdir()), "nothing may be written before the error"


def test_tree_drawing_commands_are_known():
    assert set(TREE_RENDERING_COMMANDS) <= set(SUBCOMMANDS)


@pytest.mark.parametrize("command,option", [
    ("OrthoFilter_LB", "--visual"), ("OrthoFilter_Mono", "--visual"),
    ("TreeTopology_Summarizer", "--output_dir"), ("Tree_Visualizer", "--output_dir"),
    ("Tree_Visualizer", "--threads"),
    ("GD_Visualizer", "--output_dir"), ("GD_Loss_Visualizer", "--output_dir"),
    ("Hybrid_Tracer", "--output_dir"), ("Hybrid_Visualizer", "--output_dir"),
    ("HaploFinder", "--output_dir"),
])
def test_figure_option_names_both_output_formats(command, option):
    action = next(a for a in SUBCOMMANDS[command]._actions if option in a.option_strings)
    text = action.help.lower()
    assert "png" in text and "svg" in text, (command, option, text)


def test_public_instructions_describe_current_figure_formats():
    for path in [*_documents(), "benchmarks/scaling/README.md"]:
        with open(os.path.join(REPO, path), encoding="utf-8") as stream:
            assert not re.search(r"\bpdfs?\b", stream.read(), re.I), path
    for name, parser in SUBCOMMANDS.items():
        assert not re.search(r"\bpdfs?\b", parser.format_help(), re.I), name
