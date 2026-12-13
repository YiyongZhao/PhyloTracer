"""Warning for internal nodes with non-numeric names (audit round 2; revised for Duet R3-06).

Such nodes used to keep ete3's default support 1.0 and the warning said they
counted as fully supported, but on a 0-100 scale 1.0 is 1 %, so they failed
every cutoff. In a tree that has support values their support is now unknown
(NaN, never passes a cutoff), like an internal node without a label, and the
warning says so. See also tests/test_duet_r3_fixes.py.
"""

import logging
import math

from phylotracer import read_tree


def test_warning_says_named_nodes_have_an_unknown_support(tmp_path, caplog):
    p = tmp_path / "t.nwk"
    p.write_text("((A:1,B:1)cladeX:1,(C:1,D:1)95:1);\n")
    caplog.set_level(logging.WARNING)
    tree = read_tree(str(p))
    node = tree.search_nodes(name="cladeX")[0]
    assert math.isnan(node.support)
    msgs = [r.getMessage() for r in caplog.records if "non-numeric names" in r.getMessage()]
    assert msgs and "unknown" in msgs[0] and "fully supported" not in msgs[0]
