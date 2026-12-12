"""TreeTopology_Summarizer lists every tree it leaves out (smoke test 2026-12-12).

Before, a multi-copy tree gave only a log warning and a one-species tree was
dropped silently; only trees with a three-child root were written to
skipped_trees.tsv. Both are now listed with a category and a reason.
"""

from _release_helpers import cli, skipped_rows, write_inputs

TREES = {
    "OK1": "(((A_1:1,B_1:1):1,C_1:1):1,D_1:1);",
    "OK2": "(((A_2:1,C_2:1):1,B_2:1):1,D_2:1);",
    "MULTI": "(((A_3:1,A_4:1):1,B_3:1):1,C_3:1);",
    "ONESP": "(A_5:1,A_6:1);",
    "ONELEAF": "(A_7:1);",
    "UNROOTED": "(A_8:1,B_8:1,C_8:1);",
}


def test_multi_copy_and_one_species_trees_are_listed(tmp_path):
    write_inputs(tmp_path, TREES, species_tree=None)
    p = cli(tmp_path, "TreeTopology_Summarizer", "--input_GF_list", "gf.txt", "--input_imap", "imap",
            "--output_dir", "out")
    assert p.returncode == 0, p.stderr[-2000:]
    rows = {row["tree_id"]: row for row in skipped_rows(tmp_path / "out" / "skipped_trees.tsv")}
    assert set(rows) == {"MULTI", "ONESP", "ONELEAF", "UNROOTED"}, rows
    assert rows["MULTI"]["category"] == "not_single_copy"
    assert "4 genes for 3 species" in rows["MULTI"]["reason"]
    assert rows["ONESP"]["category"] == "single_species"
    assert rows["ONELEAF"]["category"] == "single_species"
    assert rows["UNROOTED"]["category"] == "unrooted_gene_tree"
    assert all(row["stage"] == "TreeTopology_Summarizer" for row in rows.values())
    # the summary counts only the two usable trees
    absolute = (tmp_path / "out" / "absolute_topology.txt").read_text()
    assert "OK1" in absolute and "OK2" in absolute
    assert not any(name in absolute for name in ("MULTI", "ONESP", "ONELEAF", "UNROOTED"))
    assert "Skipped trees: 4 of 6" in p.stderr
