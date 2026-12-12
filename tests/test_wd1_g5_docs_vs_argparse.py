"""G5 docs = code (watchdog round 1, 5_revision/57_watchdog_r1).

tests/test_release_docs_options_and_viz.py already checks that every option named in the
documents exists. This file adds the other direction and the values:

* every visible option of every subcommand is listed in that command's README block
  (the two global skip options are checked once, in the README section that names the
  commands which accept them);
* a default stated in README, in docs/*.rst (``--opt`` ... ``(default X)``) or in the
  argparse help text equals the argparse default;
* every choice of an option with choices is named in the README block.
"""

import argparse
import glob
import os
import re

import pytest

from phylotracer.Phylo_Tracer import _parser

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SUBCOMMANDS = next(a for a in _parser._actions if isinstance(a, argparse._SubParsersAction)).choices
GLOBAL = {"--skip_trees_with_errors", "--skip_trees_with_unmapped_genes", "-h", "--help"}
DEFAULT = re.compile(r"(?:\bdefault\s*[=:]\s*|\(default\s+)`*([A-Za-z0-9_.+\-]+)", re.I)


def _text(path):
    with open(os.path.join(REPO, path), encoding="utf-8") as handle:
        return handle.read()


def _visible_actions(command):
    for action in SUBCOMMANDS[command]._actions:
        if action.help == argparse.SUPPRESS or not action.option_strings or isinstance(action, argparse._HelpAction):
            continue
        yield action


SECTIONS = {}


def _readme_blocks():
    """``{command: {option: description}}`` from the README option blocks (### <command>).

    Option lines are ``    --opt   text`` (continuation lines indented further) or
    bullets ``- `--opt ...`: text``. The whole section text goes to ``SECTIONS``.
    """
    blocks, current, last = {}, None, None
    for line in _text("README.md").splitlines():
        heading = re.match(r"^#{2,3}\s+`?([A-Za-z_]+)`?.*$", line)
        if heading:
            current = heading.group(1) if heading.group(1) in SUBCOMMANDS else None
            last = None
            if current:
                blocks[current] = {}
                SECTIONS[current] = ""
            continue
        if not current:
            continue
        SECTIONS[current] += line + "\n"
        bullet = re.match(r"^- `(--[A-Za-z][\w-]*)[^`]*`(.*)$", line)
        if bullet:
            blocks[current].setdefault(bullet.group(1), bullet.group(2))
            last = None
            continue
        opt = re.match(r"^\s{2,}(--[A-Za-z][\w-]*)(?:\s*,\s*--[\w-]+)*\s{2,}(.*)$", line)
        if opt:
            last = opt.group(1)
            blocks[current][last] = opt.group(2)
        elif last and re.match(r"^\s{8,}\S", line):
            blocks[current][last] += " " + line.strip()
        else:
            last = None
    return blocks


def _same(stated, default):
    stated = stated.strip("`.,;)")
    if isinstance(default, bool):
        if stated.lower() not in ("true", "false", "on", "off"):
            return True  # prose such as "(default the ...)" states no value
        return stated.lower() in (str(default).lower(), "off" if not default else "on")
    if default is None:
        return stated.lower() in ("none",)
    try:
        return float(stated) == float(default)
    except (TypeError, ValueError):
        return stated == str(default)


README = _readme_blocks()


def test_readme_has_a_block_for_every_command():
    assert sorted(set(SUBCOMMANDS) - set(README)) == []


def _missing_from_readme():
    out = []
    for command in sorted(SUBCOMMANDS):
        for action in _visible_actions(command):
            names = set(action.option_strings) - GLOBAL
            section = SECTIONS.get(command, "")
            if names and not any(re.search(rf"(?<![\w-]){re.escape(n)}(?![\w-])", section) for n in names):
                out.append(f"{command} {sorted(names)[0]}")
    return out


@pytest.mark.xfail(strict=True, reason="WD1-D1")
def test_every_option_is_listed_in_its_readme_block():
    assert _missing_from_readme() == []


def _readme_default_mismatches():
    out = []
    for command in sorted(SUBCOMMANDS):
        for action in _visible_actions(command):
            for name in action.option_strings:
                text = README.get(command, {}).get(name)
                if text is None or action.default is None:
                    continue  # None = computed default, described in words
                for stated in DEFAULT.findall(text):
                    if not _same(stated, action.default):
                        out.append(f"README {command} {name}: says default {stated!r}, argparse {action.default!r}")
    return out


def test_readme_defaults_equal_argparse_defaults():
    assert _readme_default_mismatches() == []


def _help_default_mismatches():
    out = []
    for command in sorted(SUBCOMMANDS):
        for action in _visible_actions(command):
            if action.default is None:
                continue
            for stated in DEFAULT.findall(action.help or ""):
                if not _same(stated, action.default):
                    out.append(f"--help {command} {action.option_strings[0]}: says {stated!r}, "
                               f"argparse {action.default!r}")
    return out


def test_help_text_defaults_equal_argparse_defaults():
    assert _help_default_mismatches() == []


def _choice_gaps():
    out = []
    for command in sorted(SUBCOMMANDS):
        for action in _visible_actions(command):
            if not action.choices:
                continue
            text = SECTIONS.get(command, "")
            for choice in action.choices:
                if not re.search(rf"(?<![\w-]){re.escape(str(choice))}(?![\w-])", text):
                    out.append(f"README {command} {action.option_strings[0]}: choice {choice!r} not named")
    return out


def test_readme_names_every_choice():
    assert _choice_gaps() == []


RST_DEFAULT = re.compile(r"``(--[\w-]+)(?:\s+[^`]*)?``[^.;`]{0,80}?\(default[ =:]*``?([\w.\-]+)")


def _rst_default_mismatches():
    defaults = {}
    for command in SUBCOMMANDS:
        for action in _visible_actions(command):
            for name in action.option_strings:
                defaults.setdefault(name, set()).add(repr(action.default))
    out, seen = [], 0
    for path in sorted(glob.glob(os.path.join(REPO, "docs", "*.rst"))) + [os.path.join(REPO, "README.md")]:
        text = _text(path).replace("\n", " ")
        for name, stated in RST_DEFAULT.findall(text):
            seen += 1
            if name not in defaults or defaults[name] == {"None"}:
                continue
            ok = False
            for value in defaults[name]:
                try:
                    ok |= _same(stated, eval(value))  # repr of int/float/str/bool/None
                except Exception:
                    pass
            if not ok:
                out.append(f"{os.path.relpath(path, REPO)} {name}: says default {stated!r}, argparse {defaults[name]}")
    assert seen >= 5, f"the default pattern found only {seen} statements; the scan is broken"
    return out


def test_rst_defaults_equal_argparse_defaults():
    assert _rst_default_mismatches() == []


def test_global_skip_options_listed_with_the_commands_that_take_them():
    readme = _text("README.md")
    para = next(p for p in readme.split("\n\n") if "Give `--skip_trees_with_errors`" in p)
    named = set(re.findall(r"`([A-Za-z_]+)`", para.split("The option exists for the commands")[1].split(";")[0]))
    taking = {c for c in SUBCOMMANDS if any("--skip_trees_with_errors" in a.option_strings
                                             for a in SUBCOMMANDS[c]._actions)}
    assert named == taking


# ----------------------------------------------------------------------
# docs/analyze.rst: one section per command (title underlined with ~), options in a list-table
# ----------------------------------------------------------------------

def _rst_sections():
    lines = _text(os.path.join("docs", "analyze.rst")).splitlines()
    sections, current = {}, None
    for i, line in enumerate(lines):
        if i + 1 < len(lines) and re.match(r"^~{4,}$", lines[i + 1]):
            current = line.strip() if line.strip() in SUBCOMMANDS else None
            if current:
                sections[current] = []
            continue
        if current:
            sections[current].append(line)
    return sections


RST = _rst_sections()


def _rst_table_defaults(command):
    """``{option: stated default}`` from the list-table rows of one section."""
    rows, lines = {}, RST.get(command, [])
    for i, line in enumerate(lines):
        m = re.match(r"^\s*\* - ``(--[\w-]+)[^`]*``", line)
        if m and i + 1 < len(lines):
            d = re.match(r"^\s*- (.*)$", lines[i + 1])
            if d:
                rows[m.group(1)] = d.group(1).strip().strip("`")
    return rows


def test_rst_has_a_section_for_every_command():
    assert sorted(set(SUBCOMMANDS) - set(RST)) == []


def _rst_missing_options():
    out = []
    for command in sorted(SUBCOMMANDS):
        text = "\n".join(RST.get(command, []))
        for action in _visible_actions(command):
            if not any(re.search(rf"(?<![\w-]){re.escape(n)}(?![\w-])", text) for n in action.option_strings):
                out.append(f"analyze.rst {command} {action.option_strings[0]}")
    return out


@pytest.mark.xfail(strict=True, reason="WD1-D2")
def test_every_option_is_named_in_its_rst_section():
    assert _rst_missing_options() == []


def _rst_table_mismatches():
    out = []
    for command in sorted(SUBCOMMANDS):
        actions = {n: a for a in _visible_actions(command) for n in a.option_strings}
        for name, stated in _rst_table_defaults(command).items():
            action = actions.get(name)
            if action is None:
                out.append(f"analyze.rst {command} {name}: not an option")
                continue
            low = stated.lower()
            if action.required:
                if low != "required":
                    out.append(f"analyze.rst {command} {name}: required, table says {stated!r}")
                continue
            if low == "required":
                out.append(f"analyze.rst {command} {name}: table says required, argparse optional")
                continue
            if action.default is None or low in ("none", "-", ""):
                continue
            if isinstance(action.default, bool):
                if low in ("on", "off", "true", "false") and low not in (
                        ("on", "true") if action.default else ("off", "false")):
                    out.append(f"analyze.rst {command} {name}: table {stated!r}, argparse {action.default!r}")
                continue
            if not _same(stated.split()[0], action.default):
                out.append(f"analyze.rst {command} {name}: table {stated!r}, argparse {action.default!r}")
    return out


def test_rst_table_defaults_equal_argparse():
    assert _rst_table_mismatches() == []


def _required_heading_mismatches():
    """Options listed under 'Required parameters:' must be required, and the other way round."""
    out = []
    for command in sorted(SUBCOMMANDS):
        required = {n for a in _visible_actions(command) if a.required for n in a.option_strings}
        heading = None
        for line in SECTIONS.get(command, "").splitlines():
            if re.match(r"^Required parameters:", line.strip()):
                heading = "required"
                continue
            if re.match(r"^(Optional parameters|Usage|Output|Description)", line.strip()):
                heading = "other"
                continue
            opt = re.match(r"^\s{2,}(--[A-Za-z][\w-]*)\s{2,}", line)
            if not opt or heading is None:
                continue
            if heading == "required" and opt.group(1) not in required:
                out.append(f"README {command}: {opt.group(1)} under 'Required parameters' but optional")
            if heading == "other" and opt.group(1) in required:
                out.append(f"README {command}: {opt.group(1)} under 'Optional parameters' but required")
    return out


@pytest.mark.xfail(strict=True, reason="WD1-D3")
def test_readme_required_headings_match_argparse():
    assert _required_heading_mismatches() == []
