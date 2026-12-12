"""BranchLength_NumericConverter warns when a non-zero length is written as 0 (smoke test 2026-12-12).

The converter always writes fixed-point decimals with --decimal_place digits
(the README said it preserved scientific notation; it never did). A length
such as 1e-05 becomes 0.0000 with 4 decimals; the numbers are still written as
asked, but the run now logs a warning naming the tree and the count.
"""

from ete3 import Tree

from phylotracer.BranchLength_NumericConverter import count_lengths_written_as_zero

from _release_helpers import cli

TREE = "(((a:1e-05,b:0.5):1,c:1.23e-05):1,(d:1,e:0):1);"


def test_count_lengths_written_as_zero():
    tree = Tree(TREE)
    assert count_lengths_written_as_zero(tree, 4) == (2, 1e-05)
    assert count_lengths_written_as_zero(tree, 5) == (0, None)   # 1e-05 -> 0.00001, 1.23e-05 -> 0.00001
    assert count_lengths_written_as_zero(tree, 0) == (3, 1e-05)  # 0.5 -> 0 as well; e:0 is not counted


def _run(tmp_path, decimals):
    (tmp_path / "t.nwk").write_text(TREE + "\n")
    (tmp_path / "gf.txt").write_text(f"T1\t{tmp_path / 't.nwk'}\n")
    out = f"out{decimals}"
    p = cli(tmp_path, "BranchLength_NumericConverter", "--input_GF_list", "gf.txt",
            "--decimal_place", decimals, "--output_dir", out)
    assert p.returncode == 0, p.stderr[-1500:]
    return (tmp_path / out / "T1.nwk").read_text().strip(), p.stderr


def test_fixed_point_output_and_warning(tmp_path):
    tree, log = _run(tmp_path, 4)
    # numbers are unchanged by the fix: fixed-point, scientific notation converted
    assert tree == "(((a:0.0000,b:0.5000):1.0000,c:0.0000):1.0000,(d:1.0000,e:0.0000):1.0000);"
    assert "T1: 2 non-zero branch length(s) are written as 0 with 4 decimal places" in log


def test_no_warning_when_precision_suffices(tmp_path):
    tree, log = _run(tmp_path, 7)
    assert tree == ("(((a:0.0000100,b:0.5000000):1.0000000,c:0.0000123):1.0000000,"
                    "(d:1.0000000,e:0.0000000):1.0000000);")
    assert "written as 0" not in log
