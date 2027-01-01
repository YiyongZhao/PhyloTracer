"""Target-first workflow contracts. Fixtures exercise wiring, not origin accuracy."""
import csv
import math

import pytest

from phylotracer import Phylo_Tracer as cli
from phylotracer import hybrid_workflow as wf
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


def fixture_files(directory, n, complementary=True):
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
    args = cli._parser.parse_args(["Hybrid_Tracer", "--hyde", "--mrca_node", "A,C", "--target_species", "B",
        "--input_GF_list", str(path/"trees"), "--input_Seq_GF_list", str(path/"seqs"), "--outgroup_species", "O",
        "--input_sps_tree", str(path/"sp"), "--input_imap", str(path/"imap"), "--min_classified", "1", "--min_pair", "1",
        "--output_dir", str(path/out), *extra])
    return cli.run_command(args, cli.handle_hybrid_tracer)


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def test_grouped_cli_direct_hyde_and_determinism(tmp_path):
    import phyde
    seqs = fixture_files(tmp_path, 5)
    assert run(tmp_path, "one", "--split_groups", "5") == 0
    assert run(tmp_path, "two", "--threads", "2", "--split_groups", "5") == 0
    path = tmp_path/"one"
    for f in ("hybrid_results.tsv", "diagnostics/stage2_family_assignments.tsv", "diagnostics/hyde_stage2_results.tsv"):
        assert (path/f).read_bytes() == (tmp_path/"two"/f).read_bytes()
    for ext in ("png", "svg"):
        for kind in ("prescreen_topologies", "stage2_site_patterns", "sister_pair_counts"):
            assert (path/"figures"/f"{kind}.{ext}").stat().st_size > 500
            assert (tmp_path/"two"/"figures"/f"{kind}.{ext}").stat().st_size > 500
    assert run(tmp_path,"one") == 2
    rows = read(path/"diagnostics/hyde_stage2_results.tsv")
    raw = [r for r in rows if r["arm"]=="eligible_2copy" and r["scope"]!="pooled"]
    assert len(raw)==15
    phy, imap = tmp_path/"direct.phy", tmp_path/"direct.imap"
    phy.write_text(f"4 {2*len(seqs[0])}\n"+"".join(f"{s} {seq*2}\n" for s, seq in zip("ABCO", seqs)))
    imap.write_text("A\tA\nB\tB\nC\tC\nO\tO\n")
    hd=phyde.HydeData(str(phy),str(imap),"O",4,4,2*len(seqs[0]),quiet=True)
    for r in raw:
        direct=hd.test_triple(r["P1"],r["Hybrid"],r["P2"])
        for field in ("Gamma","Pvalue","Zscore"):
            if math.isfinite(direct[field]):
                assert float(r[field]) == pytest.approx(direct[field])
            else:
                assert r[field] == "NA"
    from phylotracer.Hybrid_Visualizer import parse_hyde_out
    assert len(parse_hyde_out(path/"diagnostics/hyde_stage2_results.tsv")) == sum(
        r['valid']=='True' and r['scope']=='pooled' and r['arm']=='eligible_2copy' for r in rows)


def test_missing_family_audited(tmp_path):
    fixture_files(tmp_path, 2)
    (tmp_path/"seqs").write_text("f0\tf0.fa\n")
    assert run(tmp_path, "out") == 0
    qc=read(tmp_path/"out/diagnostics/alignment_qc.tsv")
    assert len(qc)==2 and qc[1]['reason']=='og_not_in_seq_list'


def test_linked_cli_and_lineage_metadata(tmp_path,monkeypatch):
    fixture_files(tmp_path,5)
    monkeypatch.chdir(tmp_path)
    (tmp_path/"map").write_text("A\tX\nB\tY\nC\tZ\n")
    (tmp_path/"blocks").write_text("a0\tblk\na1\tblk\n")
    assert run(tmp_path,"linked","--lineage_map","map","--gene_blocks","blocks","--split_groups","3")==0
    groups=read(tmp_path/"linked/diagnostics/stage2_family_assignments.tsv")[:5]
    assert len({r['resample_unit'] for r in groups})==4 and groups[0]['batch']==groups[1]['batch']
    assert "--lineage_map" in (tmp_path/"linked/run_info.json").read_text()
    assert read(tmp_path/"linked/hybrid_results.tsv")[0]['parents']=='A,C'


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
    for name in ("hybrid_results.tsv", "diagnostics/stage2_family_assignments.tsv"):
        assert (tmp_path/"one"/name).read_bytes() == (tmp_path/"two"/name).read_bytes()
    assert {r["O_gene"] for r in read(tmp_path/"one/diagnostics/stage2_family_assignments.tsv")} == {f"o{i}" for i in range(5)}


def test_tail_and_target_audit(tmp_path):
    assert wf.tail_probability(result(0., z=14)) == pytest.approx(7.7935368191928e-45, abs=1e-55)
    assert wf.tail_probability(result(0., z=-99999.9)) is None



def test_primary_keeps_mixed_sisters_and_unresolved_nested_nodes(tmp_path):
    import json
    fixture_files(tmp_path,5)
    for i,subtree in [(3,'(((a3,x3),b3),(c3,d3))'),(4,'(((a4,b4)99,c4)10,d4)95')]:
        (tmp_path/f'f{i}.nwk').write_text(f'({subtree},o{i});')
    (tmp_path/'sp').write_text('((((A,X),B),C),O);')
    with (tmp_path/'imap').open('a') as stream:
        stream.write('x3\tX\n')
    assert run(tmp_path,'out')==0
    d=json.loads((tmp_path/'out/hybrid_decision.json').read_text())
    assert d['parents']==['A','C']
    assert d['stage2_hyde']['eligible_2copy']['n_families']==5
    assert d['stage2_hyde']['T1_only_diagnostic']['n_families']==3
    assert d['stage2_hyde']['external_sisters']['n_families']==3


def test_one_linkage_unit_limits_inference(tmp_path):
    import json
    fixture_files(tmp_path,25)
    blocks=tmp_path/'linkage'
    blocks.write_text(''.join(f'b{i}\tlinked\n' for i in range(25)))
    assert run(tmp_path,'out','--gene_blocks',str(blocks))==0
    d=json.loads((tmp_path/'out/hybrid_decision.json').read_text())
    assert d['hyde_status']=='INSUFFICIENT_INDEPENDENT_UNITS'
    assert d['stage2_hyde']['eligible_2copy']['bootstrap_delta']['delta_ci_low'] is None


def test_target_role_cannot_be_rescued_by_swaps():
    from phylotracer.hybrid_parents import interpret
    row=dict(Zscore=10.,Gamma=.5,valid=True,P_tail=1e-25,direction_role='swap_P1_as_H')
    arm=dict(n_families=12,n_resample_units=12,pooled=[row,dict(row,direction_role='target_H',valid=False)])
    assert interpret(dict(n_valid_tests=1,arms=dict(eligible_2copy=arm)),1)=='TARGET_H_UNTESTABLE'


@pytest.mark.parametrize('option', ['gene_blocks','subgenome_labels'])
def test_conflicting_side_tables_are_refused(tmp_path,option):
    fixture_files(tmp_path,3)
    side=tmp_path/'side'
    side.write_text('b0\tgroup1\nb0\tgroup2\n')
    assert run(tmp_path,'out','--'+option,str(side))==2
    assert not (tmp_path/'out').exists()
