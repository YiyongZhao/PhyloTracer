"""Warning for internal nodes with non-numeric names (audit round 2).

Such nodes keep ete3's default support 1.0, which the per-tree support scale
reads as fully supported (the author's decision), so support cutoffs keep them.
The warning said the supports were "treated as missing", which suggests the
opposite.
"""

import logging

from phylotracer import read_tree


def test_warning_says_named_nodes_count_as_fully_supported(tmp_path, caplog):
    p = tmp_path / "t.nwk"
    p.write_text("((A:1,B:1)cladeX:1,(C:1,D:1)95:1);\n")
    caplog.set_level(logging.WARNING)
    tree = read_tree(str(p))
    node = tree.search_nodes(name="cladeX")[0]
    assert node.support == 1.0
    msgs = [r.getMessage() for r in caplog.records if "non-numeric names" in r.getMessage()]
    assert msgs and "fully supported" in msgs[0] and "treated as missing" not in msgs[0]
