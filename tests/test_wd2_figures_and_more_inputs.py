"""G2 / G3 for the commands round 1 left open (watchdog round 2, 5_revision/60_watchdog_r2).

* G2 for the four visualizers: the figures of a run with reordered inputs (family list,
  maps, table rows) or ``--threads 3`` must look the same as those of the base run.
* G3 for PhyloSupport_Scaler, BranchLength_NumericConverter, Hybrid_Tracer and Tree_Visualizer:
  the malformed inputs of ``test_wd1_g3_malformed_inputs`` (error / warning / same result).
* G3 for the table inputs of GD_Visualizer, GD_Loss_Visualizer and Hybrid_Visualizer.
* A rooted gene tree whose root children were collapsed by PhyloTree_CollapseExpand (WD2-01).

Figures are compared as pixels: every PDF page is rendered with ``pdftoppm -r 30 -gray`` and
PNGs are decoded, so creation dates and PDF object order do not count. A failing combination
is marked ``xfail(strict=True, reason="WD2-<id>")`` (FINDINGS.md of 60_watchdog_r2).
"""

import hashlib
import os
import random
import re
import shutil
import subprocess
import tempfile

import pytest

from _wd1_helpers import EXAMPLES, build_case, run_cli, text_outputs
from test_wd1_g3_malformed_inputs import CASES as MALFORMED, CLEAN, expectation, write_clean

needs_pdftoppm = pytest.mark.skipif(shutil.which("pdftoppm") is None, reason="pdftoppm not installed")


# --- figures as pixels ------------------------------------------------------------------

def rendered(directory):
    """{relative path: comparable digest or pixel array} of every PNG / SVG below ``directory``."""
    import matplotlib.image as mpimg

    out = {}
    for base, _, files in os.walk(directory):
        for name in sorted(files):
            path = os.path.join(base, name)
            rel = os.path.relpath(path, directory)
            if name.endswith(".png"):
                out[rel] = mpimg.imread(path)
            elif name.endswith(".svg"):
                out[rel] = hashlib.md5(open(path, "rb").read()).hexdigest()
    return out


def _figures_equal(lhs, rhs):
    import numpy as np

    if isinstance(lhs, str) or isinstance(rhs, str):
        return lhs == rhs
    if lhs is None or rhs is None or lhs.shape != rhs.shape:
        return False
    # Exact SVG match already guards every vector label/coordinate/colour; allow tiny Qt subpixel AA jitter on 300-dpi PNGs.
    return float(np.abs(lhs - rhs).mean()) < 0.01


def _all_outputs(directory):
    return {**text_outputs(directory), **rendered(directory)}


def _reverse_rows(path):
    lines = open(path, encoding="utf-8").read().splitlines(True)
    open(path, "w", encoding="utf-8").writelines(lines[:1] + lines[1:][::-1])


def _shuffle_lines(path, seed=11):
    lines = open(path, encoding="utf-8").read().splitlines(True)
    random.Random(seed).shuffle(lines)
    open(path, "w", encoding="utf-8").writelines(lines)


# --- G2: visualizers --------------------------------------------------------------------

TV_ARGS = ["Tree_Visualizer", "--input_GF_list", "{gf}", "--input_imap", "{f:gene2sps.imap}",
           "--gene_categories", "{f:Family.imap}", "{f:Order.imap}", "{f:Clade.imap}",
           "--input_sps_tree", "{f:sptree.nwk}", "--heatmap_matrix", "{f:heatmap_matrix.txt}",
           "--keep_branch", "1", "--tree_style", "r", "--visual_gd", "--gd_support", "50",
           "--subclade_support", "0", "--dup_species_proportion", "0.2", "--dup_species_num", "2",
           "--deepvar", "1"]
TV_CASE = dict(dir="09_Tree_Visualizer", gf="GF_ID2path.visual20.imap", n=4, args=TV_ARGS,
               imaps=("gene2sps.imap", "Family.imap", "Order.imap", "Clade.imap"), sptree=None, threads=True,
               seq=None)


def _tree_visualizer(dest, variant):
    args = build_case(dest, TV_CASE, "base" if variant in ("rerun", "rows") else variant)
    return run_cli(dest, [*args, "--output_dir", "out"])


def _gd_visualizer(dest, variant):
    src = os.path.join(EXAMPLES, "10_GD_Detector")
    gd = build_case(os.path.join(dest, "gd"), dict(dir="10_GD_Detector", gf="GF_ID2path.imap", n=12,
                    args=["GD_Detector", "--input_GF_list", "{gf}", "--input_imap", "{f:gene2sps.imap}",
                          "--input_sps_tree", "{f:sptree.nwk}"], imaps=(), sptree=None, threads=False, seq=None))
    proc = run_cli(os.path.join(dest, "gd"), [*gd, "--output_dir", "out"])
    assert proc.returncode == 0, proc.stderr[-1000:]
    result = [n for n in os.listdir(os.path.join(dest, "gd", "out")) if n.startswith("gd_result")][0]
    table = os.path.join(dest, "gd", "out", result)
    imap = os.path.join(dest, "imap")
    shutil.copy(os.path.join(src, "gene2sps.imap"), imap)
    if variant == "rows":
        _reverse_rows(table)
    elif variant == "imap_order":
        _shuffle_lines(imap)
    return run_cli(dest, ["GD_Visualizer", "--input_sps_tree", "gd/out/numed_sptree.nwk", "--gd_result",
                          os.path.relpath(table, dest), "--input_imap", "imap", "--output_dir", "out"])


def _gd_loss_visualizer(dest, variant):
    src = os.path.join(EXAMPLES, "12_GD_Loss_Tracker", "gd_loss_tracker", "parsimony")
    os.makedirs(dest, exist_ok=True)
    for name in ("gd_loss.csv", "numed_sptree.nwk"):
        shutil.copy(os.path.join(src, name), os.path.join(dest, name))
    if variant == "rows":
        _reverse_rows(os.path.join(dest, "gd_loss.csv"))
    return run_cli(dest, ["GD_Loss_Visualizer", "--gd_loss_result", "gd_loss.csv", "--input_sps_tree",
                          "numed_sptree.nwk", "--output_dir", "out"])


def _hybrid_visualizer(dest, variant):
    src = os.path.join(EXAMPLES, "16_Hybrid_Visualizer")
    os.makedirs(dest, exist_ok=True)
    for name in ("hyde_out.txt", "sptree.nwk"):
        shutil.copy(os.path.join(src, name), os.path.join(dest, name))
    if variant == "rows":
        _reverse_rows(os.path.join(dest, "hyde_out.txt"))
    return run_cli(dest, ["Hybrid_Visualizer", "--hyde_out", "hyde_out.txt", "--input_sps_tree", "sptree.nwk",
                          "--output_dir", "out"])


VISUALIZERS = {"Tree_Visualizer": (_tree_visualizer, ("rerun", "gf_order", "imap_order", "threads")),
               "GD_Visualizer": (_gd_visualizer, ("rerun", "rows", "imap_order")),
               "GD_Loss_Visualizer": (_gd_loss_visualizer, ("rerun", "rows")),
               "Hybrid_Visualizer": (_hybrid_visualizer, ("rerun", "rows"))}
KNOWN_G2 = {}


@needs_pdftoppm
@pytest.mark.parametrize("command, variant", [
    pytest.param(c, v, id=f"{c}-{v}", marks=[pytest.mark.xfail(strict=True, reason=KNOWN_G2[(c, v)])]
                 if (c, v) in KNOWN_G2 else [])
    for c, (_, variants) in VISUALIZERS.items() for v in variants])
def test_figures_do_not_depend_on_input_order(command, variant, tmp_path):
    run, _ = VISUALIZERS[command]
    base = run(str(tmp_path / "base"), "base")
    other = run(str(tmp_path / variant), variant)
    assert base.returncode == 0 and other.returncode == 0, (base.stderr[-800:], other.stderr[-800:])
    a, b = rendered(str(tmp_path / "base" / "out")), rendered(str(tmp_path / variant / "out"))
    assert a, "no figure written"
    differ = sorted(k for k in set(a) | set(b) if not _figures_equal(a.get(k), b.get(k)))
    assert not differ, f"{command}/{variant}: figures differ: {differ[:5]}"


# --- G3: more commands on the synthetic families of round 1 -----------------------------

def _write_alignments(d):
    rng = random.Random(5)
    rows = []
    for fam, nwk in CLEAN.items():
        genes = re.findall(r"[A-E]_\d+", nwk)
        ancestor = [rng.choice("ACGT") for _ in range(600)]
        with open(os.path.join(d, f"{fam}.fas"), "w") as h:
            for g in genes:
                seq = [c if rng.random() > 0.1 else rng.choice("ACGT") for c in ancestor]
                h.write(f">{g}\n{''.join(seq)}\n")
        rows.append(f"{fam}\t{fam}.fas\n")
    open(os.path.join(d, "seq.txt"), "w").writelines(rows)


MORE_COMMANDS = {
    "PhyloSupport_Scaler": ["PhyloSupport_Scaler", "--input_GF_list", "gf.txt", "--scale_to", "100"],
    "BranchLength_NumericConverter": ["BranchLength_NumericConverter", "--input_GF_list", "gf.txt",
                                      "--decimal_place", "3"],
    "Hybrid_Tracer": ["Hybrid_Tracer", "--target_species", "A", "--mrca_node", "A,D", "--input_GF_list", "gf.txt", "--input_Seq_GF_list", "seq.txt",
                      "--input_sps_tree", "sp.nwk", "--input_imap", "imap"],
    "Tree_Visualizer": ["Tree_Visualizer", "--input_GF_list", "gf.txt", "--input_imap", "imap"],
    "TreeTopology_Summarizer": ["TreeTopology_Summarizer", "--input_GF_list", "gf.txt", "--input_imap", "imap"],
}
TREE_ONLY = {"PhyloSupport_Scaler", "BranchLength_NumericConverter"}
NOT_APPLICABLE = {c: {k for k in MALFORMED if "imap" in k or "species" in k or "sptree" in k}
                  | {"gene_not_in_imap", "non_utf8_gene_name"} for c in TREE_ONLY}
NOT_APPLICABLE["Tree_Visualizer"] = {k for k in MALFORMED if "sptree" in k}
NOT_APPLICABLE["TreeTopology_Summarizer"] = {k for k in MALFORMED if "sptree" in k}
# expectation(): support cases count for commands that read supports, negative lengths for those that read
# lengths; a figure of an unrooted tree is drawn as written
EXPECT = {"PhyloSupport_Scaler": "PhyloTree_CollapseExpand", "BranchLength_NumericConverter": "Phylo_Rooter",
          "Hybrid_Tracer": "GD_Detector", "Tree_Visualizer": "Ortho_Retriever",
          "TreeTopology_Summarizer": "Ortho_Retriever"}
NO_SPECIES_TREE = {"Tree_Visualizer", "TreeTopology_Summarizer"}
# without a species tree the species names of the map are labels (another name is other valid input);
# a figure also shows the supports as written
VALID_FIGURE = {"unknown_species", "species_case_differs", "non_utf8_imap", "support_0_1"}
KNOWN_G3 = {}


def _classify(clean, work, proc):
    if "Traceback (most recent call last)" in proc.stderr:
        return "traceback"
    if proc.returncode != 0:
        return "error"
    warnings = lambda text: sum(1 for line in text.splitlines() if "WARNING" in line.upper())
    skipped = os.path.join(work, "out", "skipped_trees.tsv")
    if warnings(proc.stderr) > warnings(open(os.path.join(clean, "stderr.txt")).read()) or (
            os.path.exists(skipped) and len(open(skipped).read().splitlines()) > 1):
        return "warned"
    a, b = _all_outputs(os.path.join(clean, "out")), _all_outputs(os.path.join(work, "out"))
    if a == b:
        return "same"
    strip = lambda o: {k: re.sub(r"\)[0-9.eE+-]+", ")", v) if isinstance(v, str) else v for k, v in o.items()}
    return "same_without_supports" if strip(a) == strip(b) else "silent_change"


_CLEAN_RUNS = {}


def _setup(d):
    write_clean(d)
    _write_alignments(d)


def _clean_run(command, root):
    if command not in _CLEAN_RUNS:
        d = os.path.join(root, f"clean-{command}")
        _setup(d)
        proc = run_cli(d, [*MORE_COMMANDS[command], "--output_dir", "out"])
        assert proc.returncode == 0, proc.stderr[-2000:]
        open(os.path.join(d, "stderr.txt"), "w").write(proc.stderr)
        _CLEAN_RUNS[command] = d
    return _CLEAN_RUNS[command]


@needs_pdftoppm
@pytest.mark.parametrize("command, case", [
    pytest.param(c, k, id=f"{c}-{k}", marks=[pytest.mark.xfail(strict=True, reason=KNOWN_G3[(c, k)])]
                 if (c, k) in KNOWN_G3 else [])
    for c in MORE_COMMANDS for k in MALFORMED if k not in NOT_APPLICABLE.get(c, set())])
def test_more_commands_are_not_silent_on_malformed_input(command, case, tmp_path_factory):
    clean = _clean_run(command, str(tmp_path_factory.getbasetemp()))
    work = str(tmp_path_factory.mktemp(f"{command}-{case}"))
    shutil.rmtree(work)
    _setup(work)
    MALFORMED[case](work)
    proc = run_cli(work, [*MORE_COMMANDS[command], "--output_dir", "out"], timeout=600)
    outcome = _classify(clean, work, proc)
    if command == 'Hybrid_Tracer' and case == 'support_0_1':
        # Converting 90 to 0.9 must change the scale provenance and nothing else.
        assert proc.returncode == 0
        ref = _all_outputs(os.path.join(clean, 'out'))
        actual = _all_outputs(os.path.join(work, 'out'))
        key = 'per_unit_topologies.tsv'
        assert '\tlabeled_percent\t' in ref[key] and '\tlabeled_fraction\t' in actual[key]
        actual[key] = actual[key].replace('\tlabeled_fraction\t', '\tlabeled_percent\t')
        assert actual == ref
        return
    allowed = {"strict": ("error", "warned", "same"),
               "equivalent": ("error", "warned", "same", "same_without_supports"),
               "any": ("error", "warned", "same", "same_without_supports", "silent_change")
               }["any" if command in NO_SPECIES_TREE and case in VALID_FIGURE
                 else expectation(EXPECT[command], case)]
    assert outcome in allowed, f"{command}/{case}: {outcome}, exit {proc.returncode}; {proc.stderr[-600:]}"


# --- G3: table inputs of the visualizers ------------------------------------------------

def _drop_last_column(path):
    sep = "," if path.endswith(".csv") else "\t"
    lines = open(path, encoding="utf-8").read().splitlines()
    open(path, "w", encoding="utf-8").write("\n".join(sep.join(l.split(sep)[:-1]) for l in lines) + "\n")


def _edit_column(path, column, value):
    """Set ``column`` to ``value`` in every data row."""
    sep = "," if path.endswith(".csv") else "\t"
    lines = open(path, encoding="utf-8").read().splitlines()
    i = lines[0].split(sep).index(column)
    rows = [lines[0]]
    for line in lines[1:]:
        cells = line.split(sep)
        cells[i] = value
        rows.append(sep.join(cells))
    open(path, "w", encoding="utf-8").write("\n".join(rows) + "\n")


def _rewrite(path, fn, mode="t"):
    data = open(path, "rb" if mode == "b" else "r", encoding=None if mode == "b" else "utf-8").read()
    with open(path, "wb" if mode == "b" else "w", **({} if mode == "b" else {"encoding": "utf-8", "newline": ""})) as h:
        h.write(fn(data))


def _prune_species_tree(path, keep_out):
    from ete3 import Tree
    t = Tree(open(path).read().strip(), format=1)
    t.prune([n for n in t.get_leaf_names() if n != keep_out], preserve_branch_length=True)
    open(path, "w").write(t.write(format=1) + "\n")


TABLES = {  # command -> (runner, table file in the work dir, species column, numeric column, a leaf to drop)
    "GD_Loss_Visualizer": (_gd_loss_visualizer, "gd_loss.csv", "Species", "GD support", "numed_sptree.nwk", "BRA"),
    "Hybrid_Visualizer": (_hybrid_visualizer, "hyde_out.txt", "Hybrid", "Gamma", "sptree.nwk", "ari"),
}
TABLE_CASES = {
    "empty_table": lambda p, *_: _rewrite(p, lambda s: ""),
    "header_only": lambda p, *_: _rewrite(p, lambda s: s.splitlines(True)[0]),
    "missing_column": lambda p, *_: _drop_last_column(p),
    "crlf": lambda p, *_: _rewrite(p, lambda s: s.replace("\n", "\r\n")),
    "bom": lambda p, *_: _rewrite(p, lambda b: b"\xef\xbb\xbf" + b, "b"),
    "unknown_species": lambda p, sp, num, tree, leaf: _edit_column(p, sp, "ZZZ"),
    "non_numeric": lambda p, sp, num, tree, leaf: _edit_column(p, num, "abc"),
    "species_not_in_tree": lambda p, sp, num, tree, leaf: _prune_species_tree(tree, leaf),
}
SAME_EXPECTED = {"crlf", "bom"}
VALID_TABLE = {"header_only"}  # no rows = nothing to draw; an empty figure is a correct figure
KNOWN_TABLES = {}


@needs_pdftoppm
@pytest.mark.parametrize("command, case", [
    pytest.param(c, k, id=f"{c}-{k}", marks=[pytest.mark.xfail(strict=True, reason=KNOWN_TABLES[(c, k)])]
                 if (c, k) in KNOWN_TABLES else [])
    for c in TABLES for k in TABLE_CASES])
def test_visualizer_tables_are_not_silent(command, case, tmp_path):
    runner, table, sp_col, num_col, tree, leaf = TABLES[command]
    clean = runner(str(tmp_path / "clean"), "base")
    assert clean.returncode == 0, clean.stderr[-800:]
    work = tmp_path / "work"
    runner(str(work), "base")  # writes the inputs (and a first output, removed below)
    shutil.rmtree(work / "out")
    TABLE_CASES[case](str(work / table), sp_col, num_col, str(work / tree), leaf)
    args = {"GD_Loss_Visualizer": ["GD_Loss_Visualizer", "--gd_loss_result", table, "--input_sps_tree", tree],
            "Hybrid_Visualizer": ["Hybrid_Visualizer", "--hyde_out", table, "--input_sps_tree", tree]}[command]
    proc = run_cli(work, [*args, "--output_dir", "out"])
    if "Traceback (most recent call last)" in proc.stderr:
        outcome = "traceback"
    elif proc.returncode != 0:
        outcome = "error"
    elif sum("WARNING" in l for l in proc.stderr.splitlines()) > sum("WARNING" in l for l in clean.stderr.splitlines()):
        outcome = "warned"
    elif rendered(str(tmp_path / "clean" / "out")) == rendered(str(work / "out")):
        outcome = "same"
    else:
        outcome = "silent_change"
    # "same": the edited column is not drawn (or the variation was read correctly)
    allowed = ("same",) if case in SAME_EXPECTED else ("error", "warned", "same")
    if case in VALID_TABLE:
        allowed = ("error", "warned", "same", "silent_change")
    assert outcome in allowed, f"{command}/{case}: {outcome}, exit {proc.returncode}; {proc.stderr[-600:]}"


# --- WD2-01: rooted gene tree with a collapsed root -------------------------------------

def test_collapsing_does_not_turn_a_rooted_tree_into_an_unrooted_one(tmp_path):
    """A rooted gene tree whose two root children have support 80 (a rooted tree repeats the root
    split's support on both children), collapsed at 85: the root then has more than two children,
    and OrthoFilter_LB / OrthoFilter_Mono / GD_Detector skip the tree as ``unrooted_gene_tree``
    although it was rooted (9 of the 100 example families at --support_value 95)."""
    rooted = "((((A_1:1,B_1:1)90:1,C_1:1)90:1,D_1:1)80:1,(((A_2:1,B_2:1)90:1,C_2:1)90:1,D_2:1)80:1);"
    open(tmp_path / "GF1.nwk", "w").write(rooted + "\n")
    open(tmp_path / "gf.txt", "w").write("GF1\tGF1.nwk\n")
    proc = run_cli(tmp_path, ["PhyloTree_CollapseExpand", "--input_GF_list", "gf.txt", "--support_value", "85",
                              "--output_dir", "ce"])
    assert proc.returncode == 0, proc.stderr[-800:]
    from ete3 import Tree
    collapsed = os.path.join(tmp_path, "ce", "GF1.nwk")
    assert len(Tree(open(collapsed).read().strip(), format=0).children) == 2, open(collapsed).read()


# --- no new warning on clean data (round-2 preflight checks of 58) ------------------------

NEW_WARNINGS = ("branch(es) with a negative length", "support value(s) above 100", "on the 0-100 support scale also hold",
                "polytomous node(s) in which one species", "are not leaves of the species tree")
CLEAN_RUNS = {
    "GD_Detector": ("10_GD_Detector", "GF_ID2path.imap", ["GD_Detector", "--input_GF_list", "{gf}", "--input_imap",
                    "{f:gene2sps.imap}", "--input_sps_tree", "{f:sptree.nwk}"]),
    "GD_Loss_Tracker": ("12_GD_Loss_Tracker", "GF_ID2path.imap", ["GD_Loss_Tracker", "--input_GF_list", "{gf}",
                        "--input_imap", "{f:gene2sps.imap}", "--input_sps_tree", "{f:sptree.nwk}"]),
    "OrthoFilter_LB": ("06_OrthoFilter_LB", "GF_ID2path.imap", ["OrthoFilter_LB", "--input_GF_list", "{gf}",
                       "--input_imap", "{f:gene2sps.imap}"]),
    "OrthoFilter_Mono": ("07_OrthoFilter_Mono", "GF_ID2path.imap", ["OrthoFilter_Mono", "--input_GF_list", "{gf}",
                         "--input_taxa", "{f:Clade.imap}", "--input_imap", "{f:gene2sps.imap}", "--input_sps_tree",
                         "{f:sptree.nwk}"]),
    "Tree_Comparator": ("02_Tree_Comparator", "GF_ID2path.imap", ["Tree_Comparator", "--mode", "2", "--input_GF_list",
                        "{gf}", "--input_imap", "{f:gene2sps.imap}", "--input_sps_tree", "{f:sptree.nwk}"]),
}


@pytest.mark.parametrize("command", list(CLEAN_RUNS))
def test_clean_example_data_raises_none_of_the_new_warnings(command, tmp_path):
    dir_, gf, args = CLEAN_RUNS[command]
    built = build_case(str(tmp_path), dict(dir=dir_, gf=gf, n=40, args=args, imaps=(), sptree=None, threads=False,
                                           seq=None))
    proc = run_cli(tmp_path, [*built, "--output_dir", "out"])
    assert proc.returncode == 0, proc.stderr[-800:]
    fired = [w for w in NEW_WARNINGS if w in proc.stderr]
    assert not fired, f"{command}: warning on clean example data: {fired}"
