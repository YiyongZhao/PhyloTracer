"""Duet round 4, R4-03 (folder 85_lb_srbr_gate): OrthoFilter_LB removed tips of normal or short length by
SRBR alone when their sister sits close to the root. SRBR now counts only for a tip whose RRBR is at least
0.25 (pre-registered choice among 0 / 0.25 / 0.5 / 1). The two Duet examples failed on 27db00a5."""

import io

from phylotracer import read_tree
from phylotracer.OrthoFilter_LB import remove_long_branches

EX1_REST = "(B_1:0.5,C_1:0.5):0.05):0.05,((D_1:0.5,E_1:0.5):0.05,(F_1:0.5,G_1:0.5):0.05):0.05);"


def _removed(newick, rrbr=5, srbr=2.5, mode="or"):
    buf = io.StringIO()
    remove_long_branches(read_tree(newick), rrbr, srbr, mode, buf, "t", {})
    return {r.split("\t")[1]: (float(r.split("\t")[2]), float(r.split("\t")[3])) for r in buf.getvalue().splitlines()}


def test_duet_example1_tip_of_average_length_next_to_a_near_root_sister_is_kept():
    # A_1 root-to-tip 0.60, like B_1 .. G_1; only its sister X_1 is short (RRBR 0.116, SRBR 4.94 on 27db00a5)
    assert _removed(f"(((X_1:0.001,A_1:0.5):0.05,{EX1_REST}") == {}


def test_duet_example2_short_tip_next_to_a_zero_length_sister_is_kept():
    # A_2 shorter than the tree mean (RRBR -0.54, SRBR 3.6 on 27db00a5)
    newick = ("((A_1:0.000001,A_2:0.05)100:0.000001,((B_1:0.05,B_2:0.05)100:0.05,"
              "(C_1:0.05,C_2:0.05)100:0.05)100:0.05);")
    assert _removed(newick) == {}


def test_long_contaminant_next_to_a_near_root_sister_is_still_removed_by_srbr():
    # example 1 with A_1 a real long branch: RRBR 2.65 < 5, so only SRBR (29.7) removes it
    rows = _removed(f"(((X_1:0.001,A_1:3.0):0.05,{EX1_REST}")
    assert set(rows) == {"A_1"}
    assert 0.25 <= rows["A_1"][0] < 5 and rows["A_1"][1] >= 2.5


def test_srbr_gate_boundary():
    # A_1 at the gate: kept just below RRBR 0.25, removed just above (SRBR far above 2.5 in both)
    def tree(a):
        return f"(((X_1:0.001,A_1:{a}):0.05,{EX1_REST}"
    # mean root-to-tip = (0.101 + 6 * 0.6 + (0.1 + a)) / 8; RRBR(A_1) = 0.25 <=> a = 0.5854 (0.58: 0.242, 0.59: 0.257)
    assert _removed(tree(0.58)) == {}
    assert set(_removed(tree(0.59))) == {"A_1"}


def test_gate_also_applies_with_lb_mode_and():
    # and-mode with a low RRBR cutoff: the tip passes RRBR >= 0.1 but not the 0.25 gate of SRBR
    assert _removed(f"(((X_1:0.001,A_1:0.5):0.05,{EX1_REST}", rrbr=0.1, mode="and") == {}
