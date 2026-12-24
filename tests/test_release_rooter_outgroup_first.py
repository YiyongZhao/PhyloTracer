"""Phylo_Rooter: root on the outgroup branch when one exists; otherwise use the OrthoFinder outgroup
rule (rooter steps 2 and 4, 2026-12-12). --root_mode composite / score and --weights are unsupported
(5_revision/41: the composite score was less accurate than outgroup rooting)."""

import csv

from ete3 import Tree

from _release_helpers import cli, write_inputs

SPECIES = "(((A,B),(C,D)),E);"          # outgroup of a tree with E = {E}; without E = {C, D} side, etc.
CLEAN = "(((A_1:1,E_1:9)60:1,(B_1:1,C_1:1)90:1)95:1,(D_1:1,E_2:9)70:1);"   # E genes split -> no clean branch
CLEAN_OUT = "((A_1:1,B_1:1)90:1,(C_1:1,D_1:1)90:1,(E_1:3,E_2:3)99:1);"    # E genes form one clade
NO_E = "((A_1:1,B_1:1)90:1,(C_1:1,D_1:2)90:1,(A_2:1,B_2:1)80:1);"        # outgroup = {C, D}


def _run(tmp_path, families, mode, out):
    args = ["Phylo_Rooter", "--input_GF_list", "gf.txt", "--input_imap", "imap", "--input_sps_tree", "sp.nwk",
            "--output_dir", out]
    if mode:
        args += ["--root_mode", mode]
    p = cli(tmp_path, *args)
    assert p.returncode == 0, p.stderr[-1500:]
    return tmp_path / out


def _basis(out):
    with open(out / "root_basis.tsv") as fh:
        return {r["tree_id"]: r["root_basis"] for r in csv.DictReader(fh, delimiter="\t")}


def _root_sides(path):
    t = Tree(str(path))
    return sorted(sorted(c.get_leaf_names()) for c in t.children)


def test_clean_outgroup_is_used_and_recorded(tmp_path):
    write_inputs(tmp_path, {"SPLIT": CLEAN, "CLEAN": CLEAN_OUT, "NOE": NO_E}, species_tree=SPECIES)
    out = _run(tmp_path, None, "outgroup_first", "og")
    basis = _basis(out)
    assert basis == {"SPLIT": "outgroup_rule", "CLEAN": "outgroup", "NOE": "outgroup"}
    assert ["E_1", "E_2"] in _root_sides(out / "CLEAN.nwk")
    assert ["C_1", "D_1"] in _root_sides(out / "NOE.nwk")
    with open(out / "stat_matrix.csv") as fh:
        rows = list(csv.DictReader(fh))
    assert {r["Tree"].rsplit("_", 1)[0]: r["root_method"] for r in rows} == {
        "SPLIT": "outgroup_rule", "CLEAN": "outgroup", "NOE": "outgroup"}


def test_root_mode_outgroup_first_is_still_accepted_and_changes_nothing(tmp_path):
    write_inputs(tmp_path, {"SPLIT": CLEAN, "CLEAN": CLEAN_OUT}, species_tree=SPECIES)
    a = _run(tmp_path, None, "outgroup_first", "a")
    b = _run(tmp_path, None, None, "b")
    for name in ("SPLIT.nwk", "CLEAN.nwk", "root_basis.tsv", "stat_matrix.csv"):
        assert (a / name).read_bytes() == (b / name).read_bytes()


def test_outgroup_root_does_not_depend_on_where_the_input_was_rooted(tmp_path):
    t = Tree(CLEAN_OUT)
    variants = {}
    for i, leaf in enumerate(["A_1", "C_1", "E_1"]):
        c = t.copy()
        c.set_outgroup(c & leaf)
        variants[f"V{i}"] = c.write(format=0)
    write_inputs(tmp_path, variants, species_tree=SPECIES)
    out = _run(tmp_path, None, "outgroup_first", "og")
    assert set(_basis(out).values()) == {"outgroup"}
    sides = {_root_sides(out / f"V{i}.nwk").__repr__() for i in range(3)}
    assert len(sides) == 1


def test_small_trees_are_rooted_on_their_outgroup_and_one_species_trees_are_unscored(tmp_path):
    # minor review fix 4: a tree of at most three genes with an outgroup gene is rooted on it
    write_inputs(tmp_path, {"TINY": "(A_1:1,B_1:1,E_1:1);", "ONE": "(A_1:1,A_2:1,A_3:1);", "CLEAN": CLEAN_OUT},
                 species_tree=SPECIES)
    out = _run(tmp_path, None, "outgroup_first", "og")
    assert _basis(out) == {"TINY": "outgroup", "ONE": "unscored", "CLEAN": "outgroup"}


def test_composite_and_other_modes_are_rejected(tmp_path):
    write_inputs(tmp_path, {"CLEAN": CLEAN_OUT}, species_tree=SPECIES)
    for mode in ("composite", "score", "midpoint"):
        p = cli(tmp_path, "Phylo_Rooter", "--input_GF_list", "gf.txt", "--input_imap", "imap", "--input_sps_tree",
                "sp.nwk", "--root_mode", mode, "--output_dir", "x" + mode)
        assert p.returncode != 0 and "no longer supports the composite score" in p.stderr
        assert not (tmp_path / ("x" + mode) / "CLEAN.nwk").exists()


def test_help_no_longer_lists_the_composite_options(tmp_path):
    p = cli(tmp_path, "Phylo_Rooter", "--help")
    assert p.returncode == 0 and "--root_mode" not in p.stdout and "--weights" not in p.stdout
