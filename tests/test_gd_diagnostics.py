"""Integrated split audit contracts, including cases outside the GD candidate set."""

import json
import math

import pytest
from ete3 import PhyloTree

from phylotracer import gd_diagnostics as diag
from phylotracer import hybrid_workflow as wf
from phylotracer import num_sptree
from test_hybrid_tracer_gd_blindspot import HYBRID_CLADE, ONE_HYBRID
from test_hybrid_workflow import fixture_files, read, run


def inspect(tmp_path, reference, topology, labels, masked=False, **settings):
    sp = num_sptree(PhyloTree(reference, format=1))
    target = sp.get_common_ancestor(*labels).name
    names = PhyloTree(topology).get_leaf_names()
    (tmp_path/"tree").write_text(topology)
    (tmp_path/"fa").write_text("".join(f">{g}\n{'NN' if masked else 'AC'}\n" for g in names))
    from itertools import product
    groups = [[s for s in labels if labels[s] == k] for k in sorted(set(labels.values()))]
    trios = sorted(tuple(sorted(x)) for x in product(*groups))
    design = wf.Design(sp, target, trios, "O", {g:g for g in names}, {s:s for s in sp.get_leaf_names()},
                       dict(diag.DEFAULTS, **settings), labels)
    _, _, audit, tally, ids, splits, skipped = wf.extract_family(("fam", str(tmp_path/"tree"), str(tmp_path/"fa")), design)
    assert not skipped
    rows = [dict(zip(diag.FIELDS.split(), r, strict=True)) for r in diag.diagnostic_rows(splits, audit)]
    for row in rows:
        if row["gd"] is not None:
            assert row["event_key"] == ids[row["gd"]]["event_key"] and not row["actual_failures"]
        else:
            assert row["actual_failures"] and row["used_fragments"] is None
    assert len({r["gd"] for r in rows if r["gd"]}) == tally["accepted"]
    assert sum(r["shared_count"] > 0 for r in rows) == 3*tally["candidates"]
    return rows


@pytest.mark.parametrize("case,n", [(ONE_HYBRID, 1), (HYBRID_CLADE, 2)])
def test_deep_blindspots_and_fixed_denominators(tmp_path, case, n):
    # These deep trees require H to be a subset of the first focal lineage.
    labels = {s: s if s in ("P2", "C") else "X" for s in PhyloTree(case[0]).get_leaf_names() if s != "O"}
    expected = "shared_species,deepvar" if n == 1 else "deepvar"
    def focal(**kw):
        return next(r for r in inspect(tmp_path, *case, labels, **kw) if r["H_lineage"] == "X" and r["shared_count"])
    default = focal()
    assert default["ordinary_failures"] == default["actual_failures"] == ""
    assert default["gd"]
    strict = focal(dup_species_num=2, max_topology_distance=1)
    assert strict["actual_failures"] == expected and strict["ordinary_failures"] == ""
    assert strict["gd"] is None
    assert default["depth_difference"] == 4 and default["shared_count"] == n
    assert default["H_total"] == n+3 and default["H_shared"] == n
    assert focal(dup_species_num=1, max_topology_distance=3)["actual_failures"] == "deepvar"
    relaxed = focal(dup_species_num=1, max_topology_distance=4)
    assert relaxed["gd"] and relaxed["event_key"] == default["event_key"]
    assert relaxed["ordinary_failures"] == ""


@pytest.mark.parametrize("tree,reason,possible,used", [
    ("(((A_1,B_1),C_1),O_1);", "not_gd", 1, None),
    ("((A_1,B_1),(B_2,C_1));", "missing_outgroup", 0, 0),
    ("(((A_1,B_1),(B_2,C_1)),O_1);", "incomplete_daughters", 0, 0),
    ("((((A_1,B_1),C_1),B_2),O_1);", "used", 1, 1),
])
def test_extraction(tmp_path, tree, reason, possible, used):
    def rows(masked):
        return inspect(tmp_path, "(((A,B),C),O);", tree, dict(A="A", B="B", C="C"),
                       masked, dup_species_num=1, gd_support=0, max_topology_distance=math.inf)
    r = rows(False)[-1]
    assert (r["extraction"], r["complete_trio_possible"], r["used_fragments"]) == (reason, possible, used)
    if reason == "not_gd":
        assert r["depth_difference"] is None and "no_overlap_lca" in r["actual_failures"]
    if used:
        assert rows(True)[-1]["extraction"] == "no_complete_sites"


def test_nested_owner_and_family_missing_member(tmp_path):
    rows = inspect(tmp_path, "((((A,X),B),C),O);", "(((((A_1,B_1),C_1),B_2),B_3),O_1);",
                   dict(A="AX", X="AX", B="B", C="C"), dup_species_num=1, max_topology_distance=math.inf)
    subset = [r for r in rows if r["H_lineage"] == "AX" and r["gd"]]
    assert [r["extraction"] for r in subset] == ["used", "nested_duplicate"]
    assert subset[0]["H_observed"] == 1 and subset[0]["H_total"] == 2
    assert sum(r["quartet_sites"] for r in subset) == 2


def test_all_support_reasons():
    settings = dict(diag.DEFAULTS, clade_support=.7, dup_species_percent=.5,
                    dup_species_num=2, max_topology_distance=1)
    assert diag.failures([math.nan, 60, 80], 1, 4, 4, settings) == (
        "gd_support,clade_support,shared_species,overlap_fraction,deepvar")
    assert not diag.failures([50, 70, 70], 2, 4, 1, settings)


def test_member_recheck_keeps_original_results():
    labels = dict(A="X", B="X", C="Y", D="Z")
    rows = [dict(P1="C", Hybrid=h, P2="D", p_rep=.04, p_adjusted=.08) for h in "AB"]
    result = list(wf.member_sensitivity(rows, labels))
    assert len(result) == 6
    assert result[0][:4] == ("A", "X", "X", 1)
    assert json.loads(result[0][-2]) == ["B"]
    assert rows[1]["p_adjusted"] == .08


def test_cli_join_and_parallel(tmp_path):
    fixture_files(tmp_path, 3, complementary=True)
    assert run(tmp_path, "serial") == run(tmp_path, "parallel", "--threads", "2") == 0
    path = tmp_path/"serial"
    table = path/"details/gd_diagnostics.tsv"
    assert table.read_bytes() == (tmp_path/"parallel"/"details/gd_diagnostics.tsv").read_bytes()
    ids = {(r["family"], str(r["local_id"])):r["event_key"]
           for r in map(json.loads, (path/"duplication_ids.jsonl").read_text().splitlines())}
    rows = read(table)
    assert len(rows) == 18 and sum(r["extraction"] == "not_gd" for r in rows) == 9
    rows = [r for r in rows if r["gd"]]
    assert len(rows) == 9
    for r in rows:
        assert ids[r["family"],r["gd"]] == r["event_key"]
        assert r["actual_failures"] == "" and r["ordinary_failures"] == ""
        assert r["used_fragments"] == "0" and r["extraction"] == "incomplete_daughters"


def test_unknown_support_and_nested_incomplete(tmp_path):
    args = dict(dup_species_num=1, max_topology_distance=math.inf)
    rows = inspect(tmp_path, "((((A,B),C),O),R);",
                   "((((A_1,B_1)91,(B_2,C_1)91),O_1)91,R_1);", dict(A="A", B="B", C="C"), **args)
    rejected = next(r for r in rows if r["shared_count"])
    assert rejected["support"] is None and rejected["actual_failures"] == "gd_support"
    assert rejected["ordinary_failures"] == "gd_support"
    nested = inspect(tmp_path, "(((A,B),C),O);",
                     "((((A_1,B_1),(B_2,C_1)),B_3),O_1);", dict(A="A", B="B", C="C"), **args)
    # The outer daughter contains all species but it splits again.
    assert nested[-1]["complete_trio_possible"] == 0
    assert nested[-1]["extraction"] == "incomplete_daughters"


def test_multispecies_member_file(tmp_path):
    fixture_files(tmp_path, 5)
    (tmp_path/"sp").write_text("((((A,X),B),C),O);\n")
    (tmp_path/"labels").write_text("A\tAX\nX\tAX\nB\tB\nC\tC\n")
    for j in range(5):
        path = tmp_path/f"f{j}.nwk"
        path.write_text(path.read_text().replace(f"a{j}", f"(a{j},x{j})"))
        with (tmp_path/"imap").open("a") as f:
            f.write(f"x{j}\tX\n")
        path = tmp_path/f"f{j}.fa"
        with path.open("a") as f:
            f.write(f">x{j}\n{path.read_text().splitlines()[1]}\n")
    assert run(tmp_path, "out", "--lineage_map", str(tmp_path/"labels")) == 0
    rows = read(tmp_path/"out/details/member_sensitivity.tsv")
    assert len(rows) == 6 and {r["omitted"] for r in rows} == {"A", "X"}
    for row in rows:
        assert row["remaining_members"] == "1"
        assert row["omitted"] not in json.loads(row["testable_members"])
    assert all(json.loads(r["signal_members"]) == ["B"] for r in rows if r["H_lineage"] == "B")
