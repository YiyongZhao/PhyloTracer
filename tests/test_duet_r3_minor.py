"""Duet round 3, minor items (5_revision/80_duet_r3_minor).

Each test names its item (R3-nn; M1 and m2 are watchdog-81 findings). The tests of a fix failed on
integrate/v1.1.0-20261213 (a6ed4c87) before it. The R3-39, R3-40 and R3-41 tests lock behaviour that was
already right and fail when it is broken on purpose; see 80_duet_r3_minor/OUTCOME.md (mutation check).
"""
import os

import pytest
from ete3 import PhyloTree

from _release_helpers import cli, skipped_rows, write_inputs
from phylotracer import read_phylo_tree, read_tree


def _gd_rows(path):
    return [line.split("\t") for line in open(path).read().splitlines()[1:] if line.strip()]


# ---------------------------------------------------------------- R3-18 / R3-25: unary nodes

UNARY = "((((A_1:1,B_1:1)90:1):0.2,(A_2:1,B_2:1)90:1)90:1,O_1:1);"   # reviewer's tree, with lengths
PLAIN = "(((A_1:1,B_1:1)90:1.2,(A_2:1,B_2:1)90:1)90:1,O_1:1);"      # the same tree without the extra pair


@pytest.mark.parametrize("reader", [read_tree, read_phylo_tree])
def test_r3_18_readers_remove_unary_nodes(reader):
    tree = reader(UNARY)
    assert all(len(node.children) != 1 for node in tree.traverse())
    clade = tree.get_common_ancestor("A_1", "B_1")
    assert clade.support == 90 and clade.dist == pytest.approx(1.2)   # lower node's support, lengths summed
    assert tree.robinson_foulds(PhyloTree(PLAIN))[0] == 0
    root_unary = reader("(((A_1:1,B_1:1)80:1,C_1:1)70:2);")
    assert len(root_unary.children) == 2 and root_unary.up is None


def test_r3_18_unary_node_no_longer_blocks_the_gd(tmp_path):
    write_inputs(tmp_path, {"U": UNARY, "P": PLAIN}, species_tree="((A,B),O);")
    # --subclade_support 50: since M1 a cutoff of 0 accepts an unknown support, so only a positive cutoff
    # shows the unary node's unknown support
    p = cli(tmp_path, "GD_Detector", "--input_GF_list", "gf.txt", "--input_imap", "imap",
            "--input_sps_tree", "sp.nwk", "--subclade_support", "50", "--output_dir", "out")
    assert p.returncode == 0, p.stderr[-1500:]
    rows = _gd_rows(tmp_path / "out" / "gd_result_relaxed.txt")
    n_gds = {tree: len({r[1] for r in rows if r[0] == tree}) for tree in ("U", "P")}
    assert n_gds == {"U": 1, "P": 1}          # was U: 0 GDs (unknown support of the unary node)


def test_r3_25_haplofinder_reads_a_tree_with_a_unary_node(tmp_path, monkeypatch):
    from phylotracer.HaploFinder import process_gd_result

    write_inputs(tmp_path, {"U": UNARY, "P": PLAIN}, species_tree="((A,B),O);")
    monkeypatch.chdir(tmp_path)
    (tmp_path / "gf.txt").write_text(f"F\t{tmp_path / 'U.nwk'}\n")
    # was IndexError in ete3's get_evol_events_from_root (the whole run stopped)
    unary, _, _ = process_gd_result("gf.txt", "imap", "sp.nwk", "A", "B", 50, 50)
    (tmp_path / "gf.txt").write_text(f"F\t{tmp_path / 'P.nwk'}\n")
    plain, _, _ = process_gd_result("gf.txt", "imap", "sp.nwk", "A", "B", 50, 50)
    assert unary == plain and plain


# ---------------------------------------------------------------- R3-20: supports that were not there

def test_r3_20_writer_does_not_invent_supports(tmp_path):
    from phylotracer import serialize_tree_by_input_branch_length_style

    src = tmp_path / "t.nwk"
    src.write_text("((A_1:1,B_1:1):1,((A_2:1,B_2:1):1,O_1:1):1);\n")
    out = serialize_tree_by_input_branch_length_style(read_tree(str(src)), source_tree_path=str(src))
    assert out == "((A_1:1,B_1:1):1,((A_2:1,B_2:1):1,O_1:1):1);"       # was ((A_1:1,B_1:1)1:1,...)1:1);
    with_supports = tmp_path / "s.nwk"
    with_supports.write_text("((A_1:1,B_1:1)80:1,((A_2:1,B_2:1)90:1,O_1:1)70:1);\n")
    kept = serialize_tree_by_input_branch_length_style(read_tree(str(with_supports)),
                                                       source_tree_path=str(with_supports))
    assert "80:1" in kept and "90:1" in kept


def test_r3_20_rooter_output_has_no_invented_supports_and_mono_still_warns(tmp_path):
    genes = write_inputs(tmp_path, {"T": "((A_1,B_1),((A_2,B_2),O_1));"}, species_tree="((A,B),O);")
    p = cli(tmp_path, "Phylo_Rooter", "--input_GF_list", "gf.txt", "--input_imap", "imap",
            "--input_sps_tree", "sp.nwk", "--output_dir", "root")
    assert p.returncode == 0, p.stderr[-1500:]
    rooted = (tmp_path / "root" / "T.nwk").read_text().strip()
    assert rooted == "(((A_1,B_1),(A_2,B_2)),O_1);"                    # was (((A_1,B_1)1,(A_2,B_2)1)1,O_1);
    (tmp_path / "gf2.txt").write_text(f"T\t{tmp_path / 'root' / 'T.nwk'}\n")
    (tmp_path / "taxa").write_text("".join(f"{g}\t{g.split('_')[0]}\n" for g in sorted(genes)))
    p = cli(tmp_path, "OrthoFilter_Mono", "--input_GF_list", "gf2.txt", "--input_imap", "imap",
            "--input_taxa", "taxa", "--input_sps_tree", "sp.nwk", "--output_dir", "mono")
    assert p.returncode == 0, p.stderr[-1500:]
    assert "1 of 1 gene trees have no support values" in p.stderr      # was silent (supports "1" = 1 %)


# ---------------------------------------------------------------- R3-16: names ete3 rewrites on write

@pytest.mark.parametrize("command", ["PhyloSupport_Scaler", "OrthoFilter_LB"])
def test_r3_16_gene_names_ete3_rewrites_are_an_input_error(tmp_path, command):
    tree = "((A=1:1,A_1:1)90:1,(B_1:1,C_1:1)90:1);"
    (tmp_path / "t.nwk").write_text(tree + "\n")
    (tmp_path / "ok.nwk").write_text("((A_2:1,B_2:1)90:1,C_2:1);\n")
    (tmp_path / "gf.txt").write_text(f"T\t{tmp_path / 't.nwk'}\nOK\t{tmp_path / 'ok.nwk'}\n")
    genes = ["A=1", "A_1", "B_1", "C_1", "A_2", "B_2", "C_2"]
    (tmp_path / "imap").write_text("".join(f"{g}\t{g[0]}\n" for g in genes))
    extra = {"PhyloSupport_Scaler": ["--scale_to", "1"], "OrthoFilter_LB": ["--input_imap", "imap"]}[command]
    p = cli(tmp_path, command, "--input_GF_list", "gf.txt", *extra, "--output_dir", "out")
    # was exit 0 and an output tree with two leaves A_1
    assert p.returncode == 2, p.stderr[-1500:]
    assert "T (A=1)" in p.stderr and "'='" in p.stderr and "Traceback" not in p.stderr
    assert not (tmp_path / "out").exists() or not any((tmp_path / "out").rglob("*.nwk"))


# ---------------------------------------------------------------- R3-23: supports outside 0-100

def test_r3_23_out_of_range_supports_are_warned(tmp_path):
    write_inputs(tmp_path, {"T": "(((A_1:1,B_1:1)150:1,(C_1:1,D_1:1)-5:1)90:1,E_1:1);",
                            "OK": "(((A_1:1,B_1:1)80:1,(C_1:1,D_1:1)70:1)90:1,E_1:1);"})
    p = cli(tmp_path, "PhyloSupport_Scaler", "--input_GF_list", "gf.txt", "--scale_to", "1", "--output_dir", "out")
    assert p.returncode == 0, p.stderr[-1500:]
    assert "1 gene tree(s) have 1 support value(s) above 100 (e.g. T (1))" in p.stderr
    # was silent: -5 was written as -0.05
    assert "1 gene tree(s) have 1 negative support value(s) (e.g. T (1))" in p.stderr
    assert "PhyloSupport_Scaler" in p.stderr.split("negative support value(s)")[1].splitlines()[0]


# ---------------------------------------------------------------- R3-34: nan / inf options

@pytest.mark.parametrize("value", ["nan", "NaN", "inf", "-inf"])
def test_r3_34_bounded_float_refuses_nan_and_inf(value):
    import argparse

    from phylotracer.Phylo_Tracer import bounded_float

    with pytest.raises(argparse.ArgumentTypeError, match="finite"):
        bounded_float(0.0, 100.0)(value)
    with pytest.raises(argparse.ArgumentTypeError, match="finite"):
        bounded_float(0.0)(value)
    assert bounded_float(0.0, 100.0)("50") == 50.0


def test_r3_34_gd_support_nan_is_a_usage_error(tmp_path):
    from _release_helpers import TREE_GD

    write_inputs(tmp_path, {"F": TREE_GD})
    p = cli(tmp_path, "GD_Detector", "--input_GF_list", "gf.txt", "--input_imap", "imap",
            "--input_sps_tree", "sp.nwk", "--gd_support", "nan", "--output_dir", "out")
    assert p.returncode == 2 and "finite" in p.stderr          # was exit 0 with an empty result
    assert not (tmp_path / "out").exists()


# ---------------------------------------------------------------- R3-19: --root_mode warning text

def test_r3_19_root_mode_warning_says_what_happens(tmp_path):
    from _release_helpers import TREE_GD

    write_inputs(tmp_path, {"F": TREE_GD})
    p = cli(tmp_path, "Phylo_Rooter", "--input_GF_list", "gf.txt", "--input_imap", "imap",
            "--input_sps_tree", "sp.nwk", "--root_mode", "outgroup_first", "--output_dir", "out")
    assert p.returncode == 0, p.stderr[-1500:]
    # was "outgroup_first is the only rooting rule since 1.1.0" (trees without an outgroup use EBc)
    assert "--root_mode is ignored" in p.stderr and "EBc" in p.stderr
    assert "only rooting rule" not in p.stderr


# ---------------------------------------------------------------- watchdog 81 m2: --outgroup checked against the species tree

@pytest.mark.parametrize("outgroup, warned", [("D", True), ("E", False), ("A\nE", True)])
def test_m2_rooter_outgroup_not_at_the_species_tree_root_is_warned(tmp_path, outgroup, warned):
    write_inputs(tmp_path, {"F": "((((A_1:1,B_1:1)90:1,C_1:1)90:1,D_1:1)90:1,E_1:1);"},
                 species_tree="((((A,B),C),D),E);")
    (tmp_path / "out.txt").write_text(outgroup + "\n")
    p = cli(tmp_path, "Phylo_Rooter", "--input_GF_list", "gf.txt", "--input_imap", "imap",
            "--input_sps_tree", "sp.nwk", "--outgroup", "out.txt", "--output_dir", "out")
    assert p.returncode == 0, p.stderr[-1500:]
    assert ("not one side of the species-tree root" in p.stderr) is warned   # was never warned


# ---------------------------------------------------------------- watchdog 81 M1: cutoff 0 and unknown support

M1_TREE = "(((((A_1,B_1)100,C_1),((A_2,B_2)100,C_2)100)95,D_1)100,E_1);"   # child clade (A_1,B_1,C_1) unlabelled
M1_SPECIES = "((((A,B),C),D),E);"


def test_m1_support_passes_cutoff_zero_accepts_unknown_support():
    from phylotracer import infer_support_scale, support_passes

    tree = read_tree(M1_TREE)
    clade = tree.get_common_ancestor("A_1", "C_1")
    scale = infer_support_scale(tree)
    assert clade.support != clade.support                           # unknown (NaN)
    assert support_passes(clade, 0, scale)                           # was False: NaN >= 0
    assert not support_passes(clade, 1, scale) and not support_passes(clade, 50, scale)


@pytest.mark.parametrize("subclade_support, n_gds", [(None, 1), ("50", 0)])
def test_m1_unlabelled_child_clade_passes_default_subclade_support(tmp_path, subclade_support, n_gds):
    write_inputs(tmp_path, {"F": M1_TREE}, species_tree=M1_SPECIES)
    extra = ["--subclade_support", subclade_support] if subclade_support else []
    p = cli(tmp_path, "GD_Detector", "--input_GF_list", "gf.txt", "--input_imap", "imap",
            "--input_sps_tree", "sp.nwk", *extra, "--output_dir", "out")
    assert p.returncode == 0, p.stderr[-1500:]
    rows = _gd_rows(tmp_path / "out" / "gd_result_relaxed.txt")
    assert len({r[1] for r in rows}) == n_gds             # default was 0 GDs (GD silently dropped)


# ---------------------------------------------------------------- R3-35: run_info.json input hashes

def test_r3_35_run_info_hashes_outgroup_file(tmp_path):
    import json

    from _release_helpers import TREE_GD
    from phylotracer.run_info import sha256_of_file

    write_inputs(tmp_path, {"F": TREE_GD})
    (tmp_path / "out.txt").write_text("E\n")
    p = cli(tmp_path, "Phylo_Rooter", "--input_GF_list", "gf.txt", "--input_imap", "imap",
            "--input_sps_tree", "sp.nwk", "--outgroup", "out.txt", "--output_dir", "out")
    assert p.returncode == 0, p.stderr[-1500:]
    inputs = json.load(open(tmp_path / "out" / "run_info.json"))["inputs"]
    entry = [e for e in inputs if e["option"] == "--outgroup"]      # was missing
    assert len(entry) == 1 and entry[0]["sha256"] == sha256_of_file(str(tmp_path / "out.txt"))


def test_r3_35_run_info_hashes_hybrid_event_side_files(tmp_path):
    import argparse

    from phylotracer.run_info import collect_inputs

    for name in ("labels.tsv", "blocks.tsv"):
        (tmp_path / name).write_text("H_1\tx\n")
    args = argparse.Namespace(subgenome_labels=str(tmp_path / "labels.tsv"), gene_blocks=str(tmp_path / "blocks.tsv"))
    assert {e["option"] for e in collect_inputs(args)} == {"--subgenome_labels", "--gene_blocks"}


# ---------------------------------------------------------------- R3-43: TreeTopology_Summarizer without PyQt5

def test_r3_43_topology_summarizer_without_pyqt5_writes_tables_and_says_the_pdfs_are_missing(tmp_path):
    import subprocess
    import sys

    from _release_helpers import REPO, TREE_NO_GD

    write_inputs(tmp_path, {"F1": TREE_NO_GD, "F2": "(((A_1:1,C_1:1)90:1,(B_1:1,D_1:1)90:1)95:1,E_1:3);"})
    code = ("import sys; sys.modules['PyQt5'] = None\n"
            "from phylotracer.Phylo_Tracer import main\n"
            "sys.argv = ['PhyloTracer'] + sys.argv[1:]\nmain()\n")
    p = subprocess.run([sys.executable, "-c", code, "TreeTopology_Summarizer", "--input_GF_list", "gf.txt",
                        "--input_imap", "imap", "--output_dir", "out"], capture_output=True, text=True,
                       cwd=tmp_path, env=dict(os.environ, PYTHONPATH=REPO), timeout=300)
    assert p.returncode == 0, p.stderr[-1500:]       # README: only the tree-drawing commands stop
    out = tmp_path / "out"
    assert list(out.glob("*.txt")) and not list(out.glob("*.pdf"))
    # was: "ete3 visualization components ... not available; skipping tree visualization."
    assert p.stderr.count("was NOT written") == 2, p.stderr[-1500:]
    assert 'pip install "PhyloTracer[viz]"' in p.stderr


# ---------------------------------------------------------------- R3-27: Hybrid_Visualizer inputs that cannot be drawn

HYDE_HEADER = "P1\tHybrid\tP2\tZscore\tPvalue\tGamma\n"


@pytest.mark.parametrize("node", [False, True])
def test_r3_27_header_only_table_is_warned(tmp_path, node):
    (tmp_path / "hyde.txt").write_text(HYDE_HEADER)
    (tmp_path / "sp.nwk").write_text("((A,B),(C,D));\n")
    p = cli(tmp_path, "Hybrid_Visualizer", "--hyde_out", "hyde.txt", "--input_sps_tree", "sp.nwk",
            *(["--node"] if node else []), "--output_dir", "out")
    assert p.returncode == 0, p.stderr[-1500:]
    assert "has no data row that can be drawn" in p.stderr         # was silent (exit 0, no figure in leaf mode)


def test_r3_27_hybrid_not_in_species_tree_is_an_input_error(tmp_path):
    (tmp_path / "hyde.txt").write_text(HYDE_HEADER + "A\tX\tC\t3.0\t0.001\t0.4\nA\tB\tC\t3.0\t0.001\t0.4\n")
    (tmp_path / "sp.nwk").write_text("((A,B),(C,D));\n")
    p = cli(tmp_path, "Hybrid_Visualizer", "--hyde_out", "hyde.txt", "--input_sps_tree", "sp.nwk", "--output_dir", "out")
    # was exit 0 with a figure for X in which nothing is marked
    assert p.returncode == 2 and "hybrid(s) X are not leaves of the species tree" in p.stderr, p.stderr[-1500:]
    assert not list(tmp_path.glob("out/*.pdf")) and not list(tmp_path.glob("out/*.png"))


# ---------------------------------------------------------------- R3-29: X and Y named in the descriptions

def _x_sister_lineage(h):
    from phylotracer import Hybrid_Event as he

    def walk(node):
        if isinstance(node, str):
            return None
        _, a, b = node
        for one, other in ((a, b), (b, a)):
            if one == "Xa":
                return other
        return walk(a) or walk(b)

    sister = walk(he._world(h, [1.0] * he.NPAR[h], "a"))
    return sister[:2]          # "P1" or "P2"


def test_r3_29_oriented_descriptions_define_x_and_y():
    from phylotracer import Hybrid_Event as he

    for h in he.ORIENTED:
        text = he.DESCRIPTIONS[h]
        assert "(X)" in text and "(Y)" in text, h                    # was undefined for users
        assert f"one copy (X) from the {_x_sister_lineage(h)} lineage" in text, h
    assert {_x_sister_lineage(h) for h in ("ghost2", "p2stem")} == {"P2"}
    for h in set(he.DESCRIPTIONS) - set(he.ORIENTED):
        assert "(X)" not in he.DESCRIPTIONS[h]


# ---------------------------------------------------------------- R3-31: "support set", not "confidence set"

def test_r3_31_outputs_say_support_set(tmp_path, monkeypatch, he_stub):
    _he_inputs(tmp_path, HE_TREES)
    assert _he_cli(monkeypatch, tmp_path, "--n_boot", "100") == 0
    header = (tmp_path / "out" / "hybrid_event_hypotheses.tsv").read_text().splitlines()[0].split("\t")
    assert header[4] == "in_support_set"                             # was in_confidence_set
    call = (tmp_path / "out" / "hybrid_event_call.txt").read_text()
    assert "support_set\tallo\t(cumulative support >= 0.95)\n" in call
    assert "confidence" not in call


# ---------------------------------------------------------------- Hybrid_Event helpers (fit replaced by a stub)

HE_TREES = {
    "F1": "((((H_a1,P_a1),(H_b1,Q_a1)),E_a1),O_a1);",
    "F2": "((((H_a2,P_a2),((H_b2,Q_a2),Q_b2)),E_a2),O_a2);",
    "F3": "(((H_a3,(P_a3,(H_b3,Q_a3))),E_a3),O_a3);",
}


@pytest.fixture
def he_stub(monkeypatch):
    from phylotracer import Hybrid_Event as he

    seen = {}

    def stub(families, labelled=False, blocks=None, **kw):
        seen.update(families=families)
        names = [n for n, _, _ in he.hypothesis_list(labelled)]
        return {"diagnostics": {n: (1, 0, 20) for n in names}, "tied_resamples": 0,
                "names": names, "cll": {n: 0.0 for n in names},
                "params": {n: [1.0] * he.NPAR[he.base_of(n)] for n in names},
                "support": {n: (1.0 if n == names[0] else 0.0) for n in names}, "confidence_set": [names[0]],
                "call": "undetermined", "n_families": len(families), "n_units": len(families)}

    monkeypatch.setattr(he, "analyse", stub)
    return seen


def _he_inputs(tmp_path, trees):
    rows, genes = [], set()
    for fam, nwk in trees.items():
        (tmp_path / f"{fam}.nwk").write_text(nwk + "\n")
        rows.append(f"{fam}\t{tmp_path / (fam + '.nwk')}")
        genes |= set(read_tree(nwk).get_leaf_names())
    (tmp_path / "gf.txt").write_text("\n".join(rows) + "\n")
    (tmp_path / "imap.txt").write_text("".join(f"{g}\t{g.split('_')[0]}\n" for g in sorted(genes)))
    return str(tmp_path / "gf.txt"), str(tmp_path / "imap.txt")


def _he_cli(monkeypatch, tmp_path, *extra):
    from _release_helpers import run_main

    return run_main(monkeypatch, tmp_path, "Hybrid_Event", "--input_GF_list", "gf.txt", "--input_imap", "imap.txt",
                    "--hybrid", "H", "--parents", "P", "Q", "--outgroup_species", "E", "--root_species", "O",
                    "--output_dir", "out", *extra)


# ---------------------------------------------------------------- R3-32: families skipped inside Hybrid_Event

def test_r3_32_structurally_unusable_families_are_skipped_trees(tmp_path, monkeypatch, he_stub):
    trees = dict(HE_TREES,
                 POLY="(((H_a5,P_a5,(H_b5,Q_a5)),E_a5),O_a5);",                  # polytomy
                 NOTMONO="((((H_a6,P_a6),(H_b6,O_b6)),(E_a6,Q_a6)),O_a6);",      # O genes not one clade
                 NOROOT="(((H_a7,P_a7),(H_b7,Q_a7)),E_a7);",                      # no gene of --root_species
                 FEW="(((H_a8,P_a8),Q_a8),(E_a8,O_a8));")                         # copy number: not a skip
    _he_inputs(tmp_path, trees)
    assert _he_cli(monkeypatch, tmp_path, "--n_boot", "100") == 0
    rows = {r["tree_id"]: r for r in skipped_rows(tmp_path / "out" / "skipped_trees.tsv")}
    # was: header only, and "Skipped trees: 0 of 7"
    assert {k: r["category"] for k, r in rows.items()} == {
        "POLY": "polytomy_in_gene_tree", "NOTMONO": "root_species_not_monophyletic",
        "NOROOT": "no_root_species_gene"}
    assert all(r["stage"] == "Hybrid_Event" for r in rows.values())
    fams = (tmp_path / "out" / "hybrid_event_families.tsv").read_text()
    assert "FEW\tcopy number" in fams and sorted(he_stub["families"]) == ["F1", "F2", "F3"]


# ---------------------------------------------------------------- R3-33: --subgenome_labels lines that are ignored

def test_r3_33_labels_of_other_species_and_unknown_genes_are_warned(tmp_path, caplog):
    import logging

    from phylotracer import Hybrid_Event as he

    (tmp_path / "labels.tsv").write_text("H_a1\tsubA\nH_b1\tsubB\nP_a1\tsubA\nX_9\tsubB\nZ_1\tsubA\n")
    gene2sp = {"H_a1": "H", "H_b1": "H", "P_a1": "P"}
    with caplog.at_level(logging.WARNING):
        labels, values = he._read_labels(str(tmp_path / "labels.tsv"), "H", gene2sp)
    assert labels == {"H_a1": "A", "H_b1": "B"} and values == ["subA", "subB"]
    msgs = [r.getMessage() for r in caplog.records if r.levelno >= logging.WARNING]
    # was silent
    assert len(msgs) == 1 and "3 of 5 listed genes are ignored: 1 are genes of other species" in msgs[0]
    assert "2 are not in --input_imap" in msgs[0]


# ---------------------------------------------------------------- R3-40: no usable family -> reasons named (b4e23423)

def test_r3_40_no_usable_family_names_the_skip_reasons(tmp_path):
    from phylotracer import Hybrid_Event as he

    gf, imap = _he_inputs(tmp_path, {"F1": "(((H_a1,P_a1),Q_a1),(E_a1,O_a1));",
                                     "F2": "(((H_a2,P_a2,(H_b2,Q_a2)),E_a2),O_a2);"})
    with pytest.raises(he.InputError) as err:
        he.hybrid_event_main(gf, imap, "H", "P", "Q", "E", str(tmp_path / "out"), root_species="O", n_boot=100)
    text = str(err.value)
    assert "families skipped: " in text and "1 polytomy" in text and "1 copy number" in text


# ---------------------------------------------------------------- R3-39: --gdtype_mode dispatch

@pytest.mark.parametrize("mode, gd_type", [("relaxed", "AABB"), ("strict", "AXBB")])
def test_r3_39_gdtype_mode_selects_its_classifier(tmp_path, mode, gd_type):
    """Copy 2 reaches lineage A only through leaf A1, two levels below the lineage node: strict with
    --deepvar 1 marks that slot X (AXBB), relaxed ignores depth (AABB). Swapping the two branches of
    the dispatch in GD_Detector (line ~343) swaps the labels and fails this test."""
    import csv

    gene = "((((A1_1,A2_1),(A3_1,A4_1)),(B1_1,B2_1)),(A1_2,(B1_2,B2_2)));"
    (tmp_path / "t.nwk").write_text(gene + "\n")
    (tmp_path / "gf.txt").write_text(f"F\t{tmp_path / 't.nwk'}\n")
    genes = read_tree(gene).get_leaf_names()
    (tmp_path / "imap").write_text("".join(f"{g}\t{g.split('_')[0]}\n" for g in genes))
    (tmp_path / "sp.nwk").write_text("(((A1,A2),(A3,A4)),(B1,B2));\n")
    p = cli(tmp_path, "GD_Detector", "--input_GF_list", "gf.txt", "--input_imap", "imap", "--input_sps_tree",
            "sp.nwk", "--deepvar", "1", "--gdtype_mode", mode, "--output_dir", "out")
    assert p.returncode == 0, p.stderr[-1500:]
    with open(tmp_path / "out" / f"gd_result_{mode}.txt") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert rows and {r["gd_type"] for r in rows} == {gd_type}


# ---------------------------------------------------------------- R3-41: tests that lock earlier fixes

BOM = "﻿"


def test_r3_41_read_gff_strips_a_byte_order_mark(tmp_path):
    from phylotracer.HaploFinder import read_gff

    (tmp_path / "a.gff").write_text(BOM + "chr1\tg1\t1\t100\t+\t1\nchr1\tg2\t200\t300\t+\t2\n", encoding="utf-8")
    _, genes = read_gff(str(tmp_path / "a.gff"))
    assert genes["g1"][0] == "chr1"                          # WD2-03 reverted: "﻿chr1"


def test_r3_41_synteny_reader_strips_a_byte_order_mark(tmp_path):
    from phylotracer.Ortho_Retriever import _iter_synteny_pairs

    (tmp_path / "s.txt").write_text(BOM + "g1\tg2\t0.9\n", encoding="utf-8")
    assert list(_iter_synteny_pairs(str(tmp_path / "s.txt"))) == [("g1", "g2", 0.9)]


def test_r3_41_microsynteny_imap_strips_a_byte_order_mark(tmp_path):
    from phylotracer.haplofinder_microsynteny import species_in_imap

    (tmp_path / "imap").write_text(BOM + "# gene species\ng1\tA\ng2\tB\n", encoding="utf-8")
    assert species_in_imap(str(tmp_path / "imap")) == {"A", "B"}   # reverted: the comment line counts


def test_r3_41_ortho_retriever_tie_uses_input_names_not_renamed_ids(tmp_path):
    """M8 tie rule: the side with the alphabetically first INPUT gene name is kept. The map lists A_2 before
    A_1, so the internal IDs sort the other way; a rule on internal IDs keeps (A_2,B_2) and fails."""
    from _release_helpers import cli as run

    d = tmp_path
    (d / "t.nwk").write_text("(((A_1:1,B_1:1):1,(A_2:1,B_2:1):1):1,C_1:1);\n")
    (d / "gf.txt").write_text(f"f1\t{d / 't.nwk'}\n")
    (d / "imap.txt").write_text("A_2\tA\nA_1\tA\nB_2\tB\nB_1\tB\nC_1\tC\n")
    (d / "len.txt").write_text("".join(f"{g}\t100\n" for g in ("A_1", "B_1", "A_2", "B_2", "C_1")))
    p = run(d, "Ortho_Retriever", "--input_GF_list", "gf.txt", "--input_imap", "imap.txt",
            "--input_gene_length", "len.txt", "--output_dir", "out")
    assert p.returncode == 0, p.stderr[-1500:]
    summary = (d / "out" / "ortho_retriever_summary.txt").read_text()
    assert summary.splitlines()[1:] == ["f1_T1_3\t((A_1:1,B_1:1):2,C_1:1);", "f1_T2_2\t(A_2:1,B_2:1);"]


def test_r3_41_haplofinder_reads_fractional_supports_on_their_own_scale():
    """HaploFinder pair and duplication nodes on a 0-1 tree: 0.6 passes --gd_support / --pair_support 50,
    0.4 does not (a per-value or 0-100 reading would pass or fail both)."""
    from ete3 import PhyloTree

    from phylotracer import annotate_gene_tree, num_sptree
    from phylotracer.HaploFinder import collect_duplication_nodes_legacy, collect_speciation_pairs

    sp = PhyloTree("((A,B),O);")
    num_sptree(sp)

    def run(sup):
        t = PhyloTree(f"(((A_1:1,B_1:1){sup}:1,(A_2:1,B_2:1){sup}:1){sup}:1,O_1:1);",
                      sp_naming_function=lambda name: name.split("_")[0])
        annotate_gene_tree(t, sp)
        lines, written = [], set()
        collect_speciation_pairs(t, "A", "B", {g: g for g in t.get_leaf_names()}, lines, written, pair_support=50)
        return len(lines), len(collect_duplication_nodes_legacy(t, "A", "B", support_value=50))

    assert run("0.6") == (2, 1)
    assert run("0.4") == (0, 0)


# ---------------------------------------------------------------- R3-42: the sdist ships no partial test suite

def test_r3_42_sdist_has_no_tests(tmp_path, monkeypatch):
    import shutil
    import tarfile

    build_meta = pytest.importorskip("setuptools.build_meta")
    from _release_helpers import REPO

    src = tmp_path / "src"
    src.mkdir()
    for name in ("pyproject.toml", "MANIFEST.in", "README.md", "LICENSE"):
        if os.path.exists(os.path.join(REPO, name)):
            shutil.copy(os.path.join(REPO, name), src / name)
    shutil.copytree(os.path.join(REPO, "phylotracer"), src / "phylotracer",
                    ignore=shutil.ignore_patterns("__pycache__"))
    shutil.copytree(os.path.join(REPO, "tests"), src / "tests", ignore=shutil.ignore_patterns("__pycache__"))
    monkeypatch.chdir(src)
    name = build_meta.build_sdist(str(tmp_path / "dist"))
    with tarfile.open(tmp_path / "dist" / name) as tar:
        members = tar.getnames()
    assert any("/phylotracer/__init__.py" in m for m in members)
    # was: 111 tests/test_*.py without conftest.py, helpers or data (677 collected, 49 errors)
    assert not [m for m in members if "/tests/" in m]
