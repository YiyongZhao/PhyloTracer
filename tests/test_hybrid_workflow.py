"""Integrated workflow contracts. Fixtures exercise wiring, not origin accuracy."""
import csv
import math

import pytest
from ete3 import PhyloTree

from phylotracer import Hybrid_Event as event
from phylotracer import Hybrid_Tracer as tracer
from phylotracer import Phylo_Tracer as cli
from phylotracer import hybrid_workflow as wf
from phylotracer import num_sptree
from phylotracer.input_checks import InputError


def result(p, gamma=.4, z=3):
    return {"Pvalue": p, "Gamma": gamma, "Zscore": z}


def test_replication_and_holm():
    extreme = wf.combine([result(p) for p in (1e-30, .3, .4, .5, .6)])
    repeated = wf.combine([result(p) for p in (.001, .002, .003, .7, .9)])
    missing = wf.combine([result(.0001), None, result(.001, z=-99999.9)])
    wf.holm([extreme, repeated, missing])
    assert extreme["p_adjusted"] == 1
    assert repeated["p_rep"] == pytest.approx(.009)
    assert repeated["p_adjusted"] == pytest.approx(.027)
    assert missing["p_adjusted"] is None
    assert wf.combine([result(0.), result(.001), None, None, None])["p_rep"] is None
    assert wf.combine([result(.0001, z=-3)])["p_rep"] == 1
    assert wf.combine([result(.01)])["p_rep"] == .01


@pytest.mark.parametrize("t", [result(.001, z=math.inf), result(math.nan), result(.01, 1.3), None])
def test_invalid(t):
    assert not wf.valid(t)


def test_linked_units():
    genes = {"a":["g1"], "b":["g2","g3"], "c":["g4"], "d":["g5"], "e":["g6"]}
    with pytest.raises(InputError, match="repeated across families"):
        wf.family_units({"f1":["g1"], "f2":["g1"]}, {})
    units = wf.family_units(genes, dict(g1="X", g2="X", g3="Y", g4="Y"))
    weights = dict(a=1, b=2, c=3, d=6, e=7)
    groups = wf.partition(weights, units, 3, 1)
    assert groups["a"] == groups["b"] == groups["c"]
    assert len(set(groups.values())) == 3
    assert wf.partition(dict(reversed(weights.items())), units, 3, 1) == groups
    with pytest.raises(InputError):
        wf.family_units(genes, {"missing":"Z"})


def test_multispecies(tmp_path):
    tree = num_sptree(PhyloTree("((((A,B),(C,D)),(E,F)),O);"))
    names = set(tree.get_leaf_names())
    target = tree.get_common_ancestor("A", "F").name
    mapping = tmp_path / "labels"
    mapping.write_text("A\tX\nB\tX\nC\tY\nD\tY\nE\tZ\nF\tZ\n")
    trios, _, out = wf.focal_design(tree, target, None, mapping, dict.fromkeys(names))
    assert len(trios) == 8 and out == "O"
    with pytest.raises(InputError, match="outside"):
        wf.focal_design(tree, target, "C", mapping, dict.fromkeys(names))
    mapping.write_text("A\tX\nB\tY\nC\tX\nD\tY\nE\tZ\nF\tZ\n")
    with pytest.raises(InputError, match="monophyletic"):
        wf.focal_design(tree, target, None, mapping, dict.fromkeys(names))


def test_dna_validation(tmp_path):
    fa = tmp_path / "seq.fa"
    for data in (">a\nA\n>b\nCT\n", ">a\nAC\n>a\nGT\n", ">a\nPEPTIDE\n", ">b\nAGT\n"):
        fa.write_text(data)
        with pytest.raises(InputError):
            wf.read_alignment(fa, "f", ["a"])
    assert wf.complete_sites(("ACTN","ATTT","G-CC","AAAC")) == ("AT","AT","GC","AA")


def fixture_files(directory, n, complementary=False):
    (directory / "sp").write_text("(((A,B),C),O);\n")
    imap, trees, alignments = [], [], []
    # Patterns in O,A,B,C order. Give both AB and BC more support than AC.
    columns = ["AAAA"]*150 + ["AACC"]*45 + ["ACAC"]*5 + ["ACCA"]*35 + ["AACA"]*5
    seq = dict(zip("OABC", ["".join(x) for x in zip(*columns)]))
    for i in range(n):
        filename = f"f{i}"
        topology = "((a,b),(d,c))" if complementary else "(((a,b),c),d)"
        tree = f"({topology},o);"
        for g, sp in zip("abcdo", "ABCBO"):
            tree = tree.replace(g, g+str(i))
            imap.append(f"{g}{i}\t{sp}\n")
        (directory / f"{filename}.nwk").write_text(tree)
        (directory / f"{filename}.fa").write_text("".join(
            f">{g}{i}\n{seq[sp]}\n" for g, sp in zip("abcdo", "ABCBO")))
        trees.append(f"{filename}\t{filename}.nwk\n")
        alignments.append(f"{filename}\t{filename}.fa\n")
    for path, lines in (("imap", imap), ("trees", trees), ("seqs", alignments)):
        (directory / path).write_text("".join(lines))
    return [seq[s] for s in "ABCO"]


def run(path, out, *extra):
    args = cli._parser.parse_args(["Hybrid_Tracer", "--integrated", "--mrca_node", "A,C",
                                   "--input_GF_list", str(path/"trees"), "--input_Seq_GF_list", str(path/"seqs"),
                                   "--input_sps_tree", str(path/"sp"), "--input_imap", str(path/"imap"),
                                   "--output_dir", str(path/out), *extra])
    return cli.run_command(args, cli.handle_hybrid_tracer)


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def test_grouped_cli_direct_hyde_and_determinism(tmp_path):
    seqs = fixture_files(tmp_path, 5)
    assert run(tmp_path, "one", "--visualize") == 0
    assert run(tmp_path, "two", "--threads", "2") == 0
    path = tmp_path/"one"
    for f in ("hybrid_results.tsv", "details/family_groups.tsv", "hyde/hyde_group_results.tsv"):
        assert (path/f).read_bytes() == (tmp_path/"two"/f).read_bytes()
    for ext in ("pdf", "svg"):
        for kind in ("hybrid_gamma", "group_consistency"):
            assert (path/"figures"/f"{kind}.{ext}").stat().st_size > 500
    assert not (tmp_path/"two"/"figures").exists()
    assert run(tmp_path, "one") == 2
    summary = read(path/"hybrid_results.tsv")
    assert [r["Hybrid"] for r in summary if r["interpretation"] == "signal_only"] == ["B"]
    raw = read(path/"hyde/hyde_group_results.tsv")
    assert len(raw) == 15
    phy, imap = tmp_path/"direct.phy", tmp_path/"direct.imap"
    phy.write_text(f"4 {len(seqs[0])}\n"+"".join(f"{s} {seq}\n" for s, seq in zip("ABCO", seqs)))
    imap.write_text("A\tA\nB\tB\nC\tC\nO\tO\n")
    hd = tracer.hd.HydeData(str(phy), str(imap), "O", 4, 4, len(seqs[0]), quiet=True)
    for r in raw:
        direct = hd.test_triple(r["P1"], r["Hybrid"], r["P2"])
        for field in ("Gamma", "Pvalue", "Zscore"):
            assert float(r[field]) == pytest.approx(direct[field], nan_ok=True)
    assert run(tmp_path, "single", "--split_groups", "1", "--deepvar", "0") == 0
    assert all(r["status"] == "no_sites" for r in read(tmp_path/"single/hyde/hyde_group_results.tsv"))


def test_no_borrowing_and_event_denominator(tmp_path):
    fixture_files(tmp_path, 5, complementary=True)
    assert run(tmp_path, "out", "--visualize") == 0
    rows = read(tmp_path/"out/hybrid_results.tsv")
    assert all(r["interpretation"] == "hyde_untestable" for r in rows)
    assert [r["event_families"] for r in rows] == ["0", "5", "0"]
    assert not (tmp_path/"out/figures").exists()
    assert set(r["status"] for r in read(tmp_path/"out/details/gd_assignments.tsv")) == {"incomplete_daughters"}


def test_missing_family_rejected(tmp_path):
    fixture_files(tmp_path, 2)
    (tmp_path/"seqs").write_text("f0\tf0.fa\n")
    assert run(tmp_path, "out") == 2


def test_event_minimum_and_adapter(monkeypatch):
    def analyse(families, **kw):
        return dict(blocks=kw["blocks"], n=len(families))
    monkeypatch.setattr(event, "analyse", analyse)
    fams = {str(i): ["test"] for i in range(20)}
    units = {f:f for f in fams}
    opts = dict(n_boot=500, seed=1, threads=1)
    assert event.focal_origin(fams, units, **opts)["n"] == 20
    units["1"] = "0"
    assert event.focal_origin(fams, units, **opts)["call"] == "insufficient_data"


def test_linked_cli_and_lineage_metadata(tmp_path, monkeypatch):
    fixture_files(tmp_path, 5)
    monkeypatch.chdir(tmp_path)
    (tmp_path/"map").write_text("A\tX\nB\tY\nC\tZ\n")
    (tmp_path/"blocks").write_text("a0\tblk\na1\tblk\n")
    assert run(tmp_path, "linked", "--lineage_map", "map", "--gene_blocks", "blocks") == 0
    groups = read(tmp_path/"linked/details/family_groups.tsv")
    assert groups[0]["group"] == groups[1]["group"]
    assert "--lineage_map" in (tmp_path/"linked/run_info.json").read_text()
    assert read(tmp_path/"linked/hybrid_results.tsv")[1]["event_units"] == "4"


def test_outgroup_ties_preserve_callable_copy(tmp_path):
    fixture_files(tmp_path, 5)
    for i in range(5):
        with (tmp_path/"imap").open("a") as f:
            f.write(f"x{i}\tO\n")
        with (tmp_path/f"f{i}.fa").open("a") as f:
            f.write(f">x{i}\n" + "N"*240 + "\n")
        p = tmp_path/f"f{i}.nwk"
        p.write_text(p.read_text().replace(f"o{i}", f"(x{i},o{i})"))
    assert run(tmp_path, "one") == 0
    for i in range(5):
        p = tmp_path/f"f{i}.nwk"
        p.write_text(p.read_text().replace(f"(x{i},o{i})", f"(o{i},x{i})"))
    assert run(tmp_path, "two", "--threads", "2") == 0
    for name in ("hybrid_results.tsv", "details/gd_assignments.tsv"):
        assert (tmp_path/"one"/name).read_bytes() == (tmp_path/"two"/name).read_bytes()
    assert read(tmp_path/"one/hybrid_results.tsv")[1]["valid_groups"] == "5"


def test_tail_and_target_audit(tmp_path):
    import json
    assert wf.tail_probability(result(0., z=14)) == pytest.approx(7.7935368191928e-45, abs=1e-55)
    assert wf.tail_probability(result(0., z=-99999.9)) is None
    fixture_files(tmp_path, 5)
    assert run(tmp_path, "few", "--dup_species_num", "2") == 0
    counts = json.loads((tmp_path/"few/gd_filters.json").read_text())["counts"]
    assert counts["candidates"] == counts["shared_species"] == 5
    assert counts["accepted"] == 0
