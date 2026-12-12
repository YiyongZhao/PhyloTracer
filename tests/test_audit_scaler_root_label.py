"""PhyloSupport_Scaler scale inference (audit round 2).

The scaler decided the input scale from the maximum support over all nodes,
root included, while every other command uses infer_support_scale (non-root
internal nodes only). A 0-1 tree whose root carries a label above 1 was taken
as 0-100 and left unscaled by --scale 100.
"""

from phylotracer import read_tree
from phylotracer.PhyloSupport_Scaler import scale_support


def _supports(tree):
    return sorted(round(n.support, 6) for n in tree.traverse() if not n.is_leaf() and not n.is_root())


def test_root_label_does_not_decide_the_scale(tmp_path):
    p = tmp_path / "t.nwk"
    p.write_text("((A:1,B:1)0.9:1,(C:1,D:1)0.8:1)100:0;\n")
    assert _supports(scale_support(read_tree(str(p)), "100")) == [80.0, 90.0]


def test_plain_trees_unchanged(tmp_path):
    p01 = tmp_path / "a.nwk"
    p01.write_text("((A:1,B:1)0.9:1,(C:1,D:1)0.8:1);\n")
    assert _supports(scale_support(read_tree(str(p01)), "100")) == [80.0, 90.0]
    p100 = tmp_path / "b.nwk"
    p100.write_text("((A:1,B:1)90:1,(C:1,D:1)80:1);\n")
    assert _supports(scale_support(read_tree(str(p100)), "1")) == [0.8, 0.9]
    assert _supports(scale_support(read_tree(str(p100)), "100")) == [80.0, 90.0]
