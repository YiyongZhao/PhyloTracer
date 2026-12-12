"""Format tools must not invent support values (smoke test 2026-12-12, 5_revision/24_untested_modules_smoke).

ete3 gives every internal node of a tree without supports the default support
1.0. Before the fix PhyloSupport_Scaler wrote it as 100, and
BranchLength_NumericConverter and PhyloTree_CollapseExpand wrote it as 1. The
absence of supports is now decided from the input Newick text (no numeric
internal label), and such trees are written without supports. Trees with
supports are written exactly as before (expected strings below are the
outputs of release 13b78bf0).
"""

import re

import pytest

from phylotracer import newick_format_for_source, source_has_no_supports

from _release_helpers import cli

NO_SUPPORT = "(((a:1,b:1):1,c:1):1,(d:1,e:1):1);"
NO_SUPPORT_NO_LENGTH = "(((a,b),c),(d,e));"
FRACTION = "(((a:1,b:1)0.29:1,c:1)0.9:1,(d:1,e:1)0.9:1);"
PERCENT = "(((a:0.1,b:0.2)29:0.3,c:0.4)90:0.5,(d:0.6,e:0.7)90:0.8);"
SH_UFBOOT = "(((a:1,b:1)80/95:1,c:1)90/99:1,(d:1,e:1)90/99:1);"


@pytest.mark.parametrize("newick, expected", [
    (NO_SUPPORT, True),
    (NO_SUPPORT_NO_LENGTH, True),
    ("((('x(1)':1,b:1):1,c:1):1,(d:1,e:1):1);", True),   # parenthesis inside a quoted name
    ("[&R] (((a:1,b:1)[c]:1,c:1):1,(d:1,e:1):1);", True),  # comments
    ("(((a:1,b:1)N1:1,c:1)N2:1,(d:1,e:1)N3:1)N0;", True),  # internal names only
    (FRACTION, False),
    (PERCENT, False),
    (SH_UFBOOT, False),
    ("(((a:1,b:1)/95:1,c:1):1,(d:1,e:1):1);", False),
    ("(((a:1,b:1)1e-05:1,c:1):1,(d:1,e:1):1);", False),
    ("(((a:1,b:1):1,c:1):1,(d:1,e:1):1)100;", False),      # a root label counts
])
def test_source_has_no_supports(tmp_path, newick, expected):
    path = tmp_path / "t.nwk"
    path.write_text(newick + "\n")
    assert source_has_no_supports(str(path)) is expected
    assert newick_format_for_source(str(path), 0) == (5 if expected else 0)
    assert newick_format_for_source(str(path), 1) == 1


def test_not_a_file_is_not_a_tree_without_supports(tmp_path):
    assert source_has_no_supports(None) is False
    assert source_has_no_supports(NO_SUPPORT) is False
    assert source_has_no_supports(str(tmp_path / "missing.nwk")) is False


def _run(tmp_path, command, newick, *options):
    (tmp_path / "t.nwk").write_text(newick + "\n")
    (tmp_path / "gf.txt").write_text(f"T1\t{tmp_path / 't.nwk'}\n")
    p = cli(tmp_path, command, "--input_GF_list", "gf.txt", *options, "--output_dir", "out")
    assert p.returncode == 0, p.stderr[-1500:]
    return (tmp_path / "out" / "T1.nwk").read_text().strip()


SCALER = [
    (NO_SUPPORT, "100", NO_SUPPORT),
    (NO_SUPPORT, "1", NO_SUPPORT),
    (NO_SUPPORT_NO_LENGTH, "100", NO_SUPPORT_NO_LENGTH),
    (FRACTION, "100", "(((a:1,b:1)29:1,c:1)90:1,(d:1,e:1)90:1);"),
    (PERCENT, "1", "(((a:0.1,b:0.2)0.29:0.3,c:0.4)0.9:0.5,(d:0.6,e:0.7)0.9:0.8);"),
    (SH_UFBOOT, "1", "(((a:1,b:1)0.8:1,c:1)0.9:1,(d:1,e:1)0.9:1);"),
]


@pytest.mark.parametrize("newick, scale, expected", SCALER)
def test_support_scaler(tmp_path, newick, scale, expected):
    assert _run(tmp_path, "PhyloSupport_Scaler", newick, "--scale_to", scale) == expected


CONVERTER = [
    (NO_SUPPORT, "4", "(((a:1.0000,b:1.0000):1.0000,c:1.0000):1.0000,(d:1.0000,e:1.0000):1.0000);"),
    (NO_SUPPORT_NO_LENGTH, "4", NO_SUPPORT_NO_LENGTH),
    (FRACTION, "2", "(((a:1.00,b:1.00)0.29:1.00,c:1.00)0.9:1.00,(d:1.00,e:1.00)0.9:1.00);"),
    (PERCENT, "0", "(((a:0,b:0)29:0,c:0)90:0,(d:1,e:1)90:1);"),
]


@pytest.mark.parametrize("newick, decimals, expected", CONVERTER)
def test_branch_length_converter(tmp_path, newick, decimals, expected):
    assert _run(tmp_path, "BranchLength_NumericConverter", newick, "--decimal_place", decimals) == expected


COLLAPSE = [
    (NO_SUPPORT, (), NO_SUPPORT),
    (NO_SUPPORT_NO_LENGTH, (), NO_SUPPORT_NO_LENGTH),
    ("((a:1,b:1,c:1):1,(d:1,e:1):1);", ("--revert",), None),
    (FRACTION, ("--support_value", "50"), "((c:1,a:2,b:2)0.9:1,(d:1,e:1)0.9:1);"),
    (PERCENT, ("--support_value", "50"), "((c:0.4,a:0.4,b:0.5)90:0.5,(d:0.6,e:0.7)90:0.8);"),
]


@pytest.mark.parametrize("newick, options, expected", COLLAPSE)
def test_collapse_expand(tmp_path, newick, options, expected):
    out = _run(tmp_path, "PhyloTree_CollapseExpand", newick, *options)
    if expected is None:          # --revert: inserted nodes, still no supports written
        assert out.count("(") == 4 and re.search(r"\)[0-9.]", out) is None, out
    else:
        assert out == expected
