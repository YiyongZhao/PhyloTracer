"""Same event under rotation and across the four CLI paths."""
import csv
import json

from ete3 import Tree

from phylotracer import cross_run
from _release_helpers import run_main


def test_stable_gene_split_key():
    def identity(family, nwk):
        return cross_run.event(family, Tree(nwk), {"x": "a", "y": "b", "z": "c"})
    a = identity("f", "((x,y),z);")
    b = identity("f", "(z,(y,x));")
    assert a["event_key"] == b["event_key"]
    assert (a["copy_1"], b["copy_1"]) == ("A", "B")
    assert a["event_key"] != identity("g", "((x,y),z);")["event_key"]
    assert a["event_key"] != identity("f", "(y,(x,z));")["event_key"]


def test_matched_gd_keys_and_sides(tmp_path, monkeypatch):
    (tmp_path / "sp").write_text("(((A,B),C),O);\n")
    families, alignments, imap = [], [], []
    for i in range(10):
        f = f"family-{i}"
        genes = [f"{t}{i}" for t in "abcdef"]
        a, b, c, d, e, out = genes
        (tmp_path / f).write_text(f"(((({a},{b}),{c}),({d},{e})),{out});\n")
        (tmp_path / (f+".fa")).write_text("".join(f">{g}\nACGTACGT\n" for g in genes))
        imap.extend(f"{g}\t{s}\n" for g, s in zip(genes, "ABCABO"))
        families.append(f"{f}\t{f}\n")
        alignments.append(f"{f}\t{f}.fa\n")
    for name, rows in (("imap", imap), ("gf", families), ("seq", alignments)):
        (tmp_path / name).write_text("".join(rows))

    common = ["--input_GF_list", "gf", "--input_imap", "imap", "--input_sps_tree", "sp"]
    hybrid = ["--target_species", "A", "--mrca_node", "A,C", "--outgroup_species", "O"]
    expected = None
    for i, (cmd, args) in enumerate([("GD_Detector", []), ("GD_Loss_Tracker", []),
                                     ("Hybrid_Tracer", hybrid), ("Hybrid_Tracer", [*hybrid, "--hyde", "--input_Seq_GF_list", "seq"])]):
        assert run_main(monkeypatch, tmp_path, cmd, *common, *args, "--output_dir", str(i)) == 0
        d = tmp_path / str(i)
        species = json.loads((d/"lineage_ids.json").read_text())
        numbered = Tree(str(d/"numed_sptree.nwk"), format=1)
        assert {n.name for n in numbered.traverse() if not n.is_leaf()} == species.keys()
        if cmd == 'Hybrid_Tracer':
            assert not (d/'duplication_ids.jsonl').exists()
            with (d/'per_unit_topologies.tsv').open() as stream:
                keys={(r['og_id'],r['unit_id']) for r in csv.DictReader(stream,delimiter='\t')}
            assert len(keys)==10
            if i==2: target_keys=keys
            else: assert keys==target_keys
            continue
        ids = [json.loads(x) for x in (d/"duplication_ids.jsonl").read_text().splitlines()]
        assert len(ids) == 10
        observed = {(r["family"], r["event_key"], r["copy_1"], species[r["species_node"]]["clade_key"])
                    for r in ids}
        if expected is None:
            expected = observed
        assert observed == expected
