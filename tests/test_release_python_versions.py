"""B5: the declared Python range has to be true.

``X | None`` in an annotation is evaluated when the function is defined unless
the module starts with ``from __future__ import annotations``; on Python 3.9
such a module cannot even be imported. This static check runs on any Python.
"""

import ast
import glob
import os

import pytest

from _release_helpers import REPO

MODULES = sorted(glob.glob(os.path.join(REPO, "phylotracer", "*.py")))


def _annotations(tree):
    for node in ast.walk(tree):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            arguments = node.args
            for arg in arguments.args + arguments.kwonlyargs + getattr(arguments, "posonlyargs", []):
                if arg.annotation is not None:
                    yield arg.annotation
            for arg in (arguments.vararg, arguments.kwarg):
                if arg is not None and arg.annotation is not None:
                    yield arg.annotation
            if node.returns is not None:
                yield node.returns
        elif isinstance(node, ast.AnnAssign):
            yield node.annotation


def _uses_union_operator(annotation):
    return any(isinstance(n, ast.BinOp) and isinstance(n.op, ast.BitOr) for n in ast.walk(annotation))


def _has_future_annotations(tree):
    return any(
        isinstance(node, ast.ImportFrom) and node.module == "__future__"
        and any(alias.name == "annotations" for alias in node.names)
        for node in tree.body
    )


@pytest.mark.parametrize("path", MODULES, ids=[os.path.basename(p) for p in MODULES])
def test_union_operator_in_annotations_needs_the_future_import(path):
    with open(path, encoding="utf-8") as handle:
        tree = ast.parse(handle.read())
    lines = sorted({a.lineno for a in _annotations(tree) if _uses_union_operator(a)})
    if lines:
        assert _has_future_annotations(tree), (
            f"{os.path.basename(path)} uses 'X | Y' in annotations (lines {lines[:5]}) "
            "and must start with 'from __future__ import annotations' to import on Python 3.9"
        )


def test_there_are_modules_to_check():
    assert len(MODULES) >= 15


# ----------------------------------------------------------------------
# the declared range: one statement in every file
# ----------------------------------------------------------------------

DECLARED = ["3.12"]   # the one supported version: the full suite and the examples are run on it


def _text(*parts):
    with open(os.path.join(REPO, *parts), encoding="utf-8") as handle:
        return handle.read()


def test_pyproject_declares_exactly_the_tested_versions():
    import re

    text = _text("pyproject.toml")
    assert 'requires-python = ">=3.12,<3.13"' in text
    assert re.findall(r'"Programming Language :: Python :: (3\.\d+)"', text) == DECLARED
    assert 'target-version = "py312"' in text


def test_other_files_state_the_same_range():
    assert "python=3.12" in _text("environment.yml")
    readme = _text("README.md")
    assert "Python-3.12-" in readme and "3.9–3.12" not in readme and "3.9--3.12" not in readme
    assert "Python 3.12" in _text("docs", "installation.rst") and "3.9–3.12" not in _text("docs", "installation.rst")
    assert "3.8–3.12" not in _text("docs", "installation.rst")
