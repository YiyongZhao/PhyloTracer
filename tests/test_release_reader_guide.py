"""Keep the single-page manual and worked examples usable alongside the parser."""
import argparse
import re
import shlex
import textwrap
from pathlib import Path

from phylotracer.Phylo_Tracer import _parser


ROOT = Path(__file__).resolve().parents[1]
README = (ROOT / "README.md").read_text(encoding="utf-8")
MANUAL = (ROOT / "docs" / "workflows.rst").read_text(encoding="utf-8")
PARSERS = next(a for a in _parser._actions if isinstance(a, argparse._SubParsersAction)).choices


def test_required_and_optional_arguments_are_separate():
    """Check every listed option against the parser for its command."""
    sections = re.split(r"(?m)^### (\w+)\s*$", README)
    blocks = dict(zip(sections[1::2], sections[2::2]))
    assert set(blocks) == set(PARSERS) and len(sections) == 2 * len(PARSERS) + 1
    for name, parser in PARSERS.items():
        options = {}
        # Single-column layout. Count only the leading flag of each entry,
        # since a description can also mention related options.
        for group in re.finditer(
                r"(?m)^\*\*(Required inputs|Options and defaults|Microsynteny options)\*\*\n\n"
                r"((?:^- .*\n)+)", blocks[name]):
            for line in group[2].splitlines():
                entry = re.match(r"^- `(--[\w-]+)` · \S", line)
                assert entry, (name, line)
                flag = entry[1]
                assert flag not in options, (name, flag)
                options[flag] = group[1] == "Required inputs"
        visible = [a for a in parser._actions if a.help != argparse.SUPPRESS and
                   a.dest not in {"help", "skip_trees_with_unmapped_genes", "skip_trees_with_errors"}]
        for action in visible:
            assert any(options.get(flag) is action.required for flag in action.option_strings), (
                name, action.option_strings, action.required)
        assert set(options) <= {flag for a in visible for flag in a.option_strings}, name


def test_readme_examples_cover_commands_and_parse():
    """Check the actual manual commands, including paths into the example data."""
    seen = set()
    for block in re.findall(r"(?ms)^```bash\n(.*?)^```$", README):
        example = ""
        for line in block.replace("\\\n", " ").splitlines():
            if line.startswith("ex="):
                example = line[3:]
            if not line.startswith("PhyloTracer ") or line.startswith("PhyloTracer --"):
                continue
            args = shlex.split(line.split(" >", 1)[0].replace("$ex/", example + "/"))[1:]
            _parser.parse_args(args)
            seen.add(args[0])
            for value in args:
                if value.startswith("example_data/"):
                    assert (ROOT / value).is_file(), value
    assert seen == set(PARSERS)


def test_readme_links_and_workflows_exist():
    for target in re.findall(r"\]\(([^)]+)\)", README):
        if target.startswith(("https://", "#")):
            continue
        assert (ROOT / target).exists(), target
    assert "workflows" in (ROOT / "docs" / "index.rst").read_text(encoding="utf-8")


def test_workflow_examples_parse_and_resolve_paths():
    """Check the shell blocks without executing external commands."""
    used = set()
    for block in re.findall(r"\.\. code-block:: bash\n\n((?:   [^\n]*\n)+)", MANUAL):
        example = ""
        for raw in textwrap.dedent(block).replace("\\\n", " ").splitlines():
            if raw.startswith("ex="):
                example = raw[3:]
            if not raw.startswith("PhyloTracer "):
                continue
            tokens = shlex.split(raw.replace("$ex/", example + "/"))
            _parser.parse_args(tokens[1:])
            used.add(tokens[1])
            for value in tokens:
                if value.startswith("example_data/"):
                    assert (ROOT / value).is_file(), value
    assert used >= {"Phylo_Rooter", "Ortho_Retriever", "Tree_Comparator", "TreeTopology_Summarizer",
                    "GD_Detector", "GD_Visualizer", "GD_Loss_Tracker", "Hybrid_Tracer",
                    "HaploFinder"}


def test_grouped_duplication_defaults_in_manual():
    """Check each set of five thresholds against the corresponding parser."""
    import math

    manual = (ROOT / "docs" / "analyze.rst").read_text(encoding="utf-8")
    keys = ("gd_support", "subclade_support", "dup_species_proportion", "dup_species_num", "deepvar")
    for command in ("GD_Loss_Tracker", "Hybrid_Tracer", "Tree_Visualizer"):
        section = re.split(r"(?m)^" + command + r"\n~+$", manual)[1]
        section = re.split(r"(?m)^\w+\n~+$", section)[0]
        options, values = re.search(
            r"(?m)^   \* - (``--gd_support``, [^\n]+\n +``--dup_species_num``, ``--deepvar``)\n     - (.+)$",
            section,
        ).groups()
        assert re.findall(r"--(\w+)", options) == list(keys)
        defaults = [PARSERS[command].get_default(key) for key in keys]
        assert values.split(", ") == ["unlimited" if v == math.inf else f"{v:g}" for v in defaults]


def test_peanut_heatmap_table_matches_the_focal_rows():
    """Use S13 from the ordinary screen, not the standalone plotting fixture."""
    import csv
    from collections import defaultdict
    from statistics import mean

    folder = ROOT / "example_data" / "15_Hybrid_Tracer" / "hybrid_tracer"

    def rows(name):
        with (folder / name).open(encoding="utf-8") as handle:
            return list(csv.DictReader(handle, delimiter="\t"))

    tests = rows("hyde_out.txt")
    usable, retained = defaultdict(list), defaultdict(list)
    for entry in rows("hyde_batches.tsv"):
        if entry["gd_node"] != "S13" or entry["outgroup"] != "MED":
            continue
        row = tests[int(entry["result_row"]) - 1]
        h, g = row["Hybrid"], float(row["Gamma"])
        if 0 < g < 1 and abs(float(row["Zscore"])) != 99999.9:
            usable[h].append(g if row["P1"] < row["P2"] else 1 - g)
        if entry["filtered_row"]:
            retained[h].append(entry["batch"])
    assert set(usable) == {"ard", "arh", "ari"}
    for h, estimates in usable.items():
        batches = ", ".join(retained[h]) or "None"
        assert f"| `{h}` | `{h}.png` | {len(estimates)} | {mean(estimates):.3f} | {batches} |" in README
