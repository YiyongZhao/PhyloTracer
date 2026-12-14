"""Duet round-3 review fixes, second part (R3-02, 04, 08, 09, 11, 12, 13; folder 74_duet_r3_fixes).

Items reproduced in folder 77_duet_r3_repro. Each section names the review item; every test that checks
a changed behaviour failed on a3a84c94 before its fix.
"""

import os
import subprocess
import sys

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))


# --- R3-09: HaploFinder families without the other parent take no part in the exchange scan -------
# Allotetraploid hyb = dip2 (species_a) x dip1. dip2 chr1/chr2; hyb chr1/chr2 (dip2-derived) and
# chr3/chr4 (dip1-derived, chr3 ~ chr1, chr4 ~ chr2); 40 genes per chromosome. Families:
#   normal                  ((dip2, hybA), (dip1, hybB)), out
#   chr1 genes 16-23  F     hybA lost (fractionation)          (dip2, (dip1, hybB)), out
#   chr2 genes  8-15  AB    hybB replaced by a dip2-like copy  ((dip2, (hybA, hybB*)), dip1), out   (dip2 -> dip1)
#   chr2 genes 24-31  BA    hybA replaced by a dip1-like copy  (dip2, (dip1, (hybB, hybA*))), out   (dip1 -> dip2)
# Without dip1 in the trees, F gives a false zone and BA a zone with the reversed direction
# (folder 77, r309_toy.py).

N_GENES = 40


def _kind(c, i):
    if c == 1 and 16 <= i <= 23:
        return "F"
    if c == 2 and 8 <= i <= 15:
        return "AB"
    if c == 2 and 24 <= i <= 31:
        return "BA"
    return "N"


def _family(c, i, with_dip1):
    a, ha, hb, b, o = (f"dip2_c{c}g{i:02d}", f"hyb_c{c}g{i:02d}", f"hyb_c{c + 2}g{i:02d}",
                       f"dip1_c{c}g{i:02d}", f"out_c{c}g{i:02d}")
    k = _kind(c, i)
    if with_dip1:
        s = {"N": f"(({a}:0.1,{ha}:0.1)100:0.1,({b}:0.1,{hb}:0.1)100:0.1)100:0.2",
             "F": f"({a}:0.2,({b}:0.1,{hb}:0.1)100:0.1)100:0.2",
             "AB": f"(({a}:0.1,({ha}:0.05,{hb}:0.05)100:0.05)100:0.1,{b}:0.2)100:0.2",
             "BA": f"({a}:0.2,({b}:0.1,({hb}:0.05,{ha}:0.05)100:0.05)100:0.1)100:0.2"}[k]
    else:
        s = {"N": f"(({a}:0.1,{ha}:0.1)100:0.1,{hb}:0.2)100:0.2",
             "F": f"({a}:0.2,{hb}:0.2)100:0.2",
             "AB": f"({a}:0.1,({ha}:0.05,{hb}:0.05)100:0.05)100:0.2",
             "BA": f"({a}:0.2,({hb}:0.05,{ha}:0.05)100:0.15)100:0.2"}[k]
    return f"({s},{o}:0.5);"


def _allotetraploid_toy(d, with_dip1):
    d.mkdir()
    genes = {"dip2": [], "hyb": [], "dip1": [], "out": []}
    for c in (1, 2):
        for i in range(1, N_GENES + 1):
            for sp, cc in (("dip2", c), ("hyb", c), ("hyb", c + 2), ("dip1", c), ("out", c)):
                genes[sp].append((cc, f"{sp}_c{cc}g{i:02d}", i))
    (d / "imap").write_text("".join(f"{g}\t{sp}\n" for sp, rows in genes.items() for _, g, _ in rows))
    for sp in ("dip2", "hyb"):
        rows = sorted(genes[sp])
        (d / f"{sp}.gff").write_text("".join(f"chr{c}\t{g}\t{i * 1000}\t{i * 1000 + 500}\t+\t{i}\n"
                                             for c, g, i in rows))
        (d / f"{sp}.lens").write_text("".join(f"chr{c}\t{N_GENES}\n" for c in sorted({r[0] for r in rows})))
    (d / "sptree.nwk").write_text("(((dip1,dip2),hyb),out);\n")
    with open(d / "gf.txt", "w") as gf:
        for c in (1, 2):
            for i in range(1, N_GENES + 1):
                p = d / f"fam_c{c}g{i:02d}.nwk"
                p.write_text(_family(c, i, with_dip1) + "\n")
                gf.write(f"fam_c{c}g{i:02d}\t{p}\n")
    return d


def _haplofinder(d, *extra):
    p = subprocess.run(
        [sys.executable, "-m", "phylotracer.Phylo_Tracer", "HaploFinder", "--input_GF_list", "gf.txt",
         "--input_imap", "imap", "--input_sps_tree", "sptree.nwk", "--species_a", "dip2", "--species_b", "hyb",
         "--species_a_gff", "dip2.gff", "--species_b_gff", "hyb.gff", "--species_a_lens", "dip2.lens",
         "--species_b_lens", "hyb.lens", "--gd_support", "50", "--pair_support", "50", "--output_dir", "out",
         *extra],
        cwd=d, env=dict(os.environ, PYTHONPATH=REPO, PYTHONHASHSEED="0", QT_QPA_PLATFORM="offscreen",
                        MPLBACKEND="Agg"),
        capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    lines = [ln.rstrip("\n").split("\t") for ln in open(d / "out" / "haplofinder_output.tsv")
             if not ln.startswith("#")]
    head, rows = lines[0], [dict(zip(lines[0], r)) for r in lines[1:]]
    del head
    zones = sorted({(r["Gene_conversion_zone"], r["Gene_conversion_chr_pair"]) for r in rows
                    if r["Gene_conversion_zone"] != "."})
    directions = sorted((r["hyb_gene"], r["Homeologous_exchange_direction"]) for r in rows
                        if r["Homeologous_exchange_direction"] != ".")
    return rows, zones, directions, p.stdout + p.stderr


PARENTS = ("--hyb_sps", "hyb", "--parental_sps", "dip1 dip2")
DIP2_TO_DIP1 = "dip2_to_dip1"    # value of Homeologous_exchange_direction for a dip2 (species_a) -> dip1 exchange


def test_haplofinder_with_both_parents_finds_the_one_true_exchange(tmp_path):
    rows, zones, directions, _ = _haplofinder(_allotetraploid_toy(tmp_path / "with", True), *PARENTS)
    assert len(rows) == 128
    assert zones == [("1", "chr2&chr4")]
    assert directions == [(f"hyb_c4g{i:02d}", DIP2_TO_DIP1) for i in range(8, 16)]


def test_haplofinder_families_without_the_other_parent_are_drawn_but_not_scanned(tmp_path):
    # before the fix: 3 zones, all dip2 -> dip1 (one from fractionation, one with the direction reversed)
    rows, zones, directions, log = _haplofinder(_allotetraploid_toy(tmp_path / "no_dip1", False), *PARENTS)
    assert len(rows) == 152                      # every pair is still written (and drawn)
    assert zones == [] and directions == []
    assert "not scanned" in log


def test_haplofinder_without_parental_sps_warns_that_directions_assume_both_parents(tmp_path):
    _, zones, _, log = _haplofinder(_allotetraploid_toy(tmp_path / "no_dip1", False))
    assert len(zones) == 3                       # unchanged without --parental_sps: no way to tell
    assert "WARNING" in log and "--parental_sps" in log and "both parental species" in log


# --- R3-12: HaploFinder subgenome label does not depend on how a polytomy was resolved -------------
# Polytomy (H_1, A_1, A_2) inside the A clade. ete3 resolves it in input order; before the fix the
# original polytomy node counted as a duplication when H_1 was resolved next to an A gene, so the walk
# went on to the B clade (label B) or found no call (folder 77, r77_toys.py).

import itertools  # noqa: E402

import pytest  # noqa: E402

from phylotracer.HaploFinder import process_gd_result  # noqa: E402

POLYTOMY_SHAPES = {
    "poly_then_BH": "((({p})100:0.1,(B_1:0.1,H_2:0.1)100:0.1)100:0.1,O_1:0.3);",
    "poly_B_then_H": "(((({p})100:0.1,B_1:0.1)100:0.1,H_2:0.2)100:0.1,O_1:0.3);",
}


def _h1_label(d, newick):
    (d / "t.nwk").write_text(newick + "\n")
    (d / "gf.txt").write_text(f"t\t{d / 't.nwk'}\n")
    (d / "imap").write_text("".join(f"{g}\t{g[0]}\n" for g in ("A_1", "A_2", "H_1", "H_2", "B_1", "O_1")))
    (d / "sp.nwk").write_text("(((A,B),H),O);\n")
    _, _, sub = process_gd_result(str(d / "gf.txt"), str(d / "imap"), str(d / "sp.nwk"), "A", "H", 50, 50,
                                  parental_sps=["A", "B"], hyb_sps="H")
    return sub.get("H_1", ".")


@pytest.mark.parametrize("shape", sorted(POLYTOMY_SHAPES))
def test_subgenome_label_is_the_same_for_every_polytomy_child_order(tmp_path, shape):
    labels = {}
    for k, order in enumerate(itertools.permutations(["H_1:0.1", "A_1:0.1", "A_2:0.1"])):
        d = tmp_path / str(k)
        d.mkdir()
        labels[order] = _h1_label(d, POLYTOMY_SHAPES[shape].format(p=",".join(order)))
    assert set(labels.values()) == {"A"}, labels


# --- R3-13: HaploFinder shared chromosome suffixes do not override clearly contrary density -------
# donor 1A-5A, target 1A-5A / 1B-5B. Red (speciation) anchors say donor nA ~ target nB (20 per
# chromosome); target nA gets only blue anchors. Before the fix ONE red pair on 1A x 1A made the
# suffix path confident (nA x nA primary) and recoloured 200 of 201 pairs (folder 77, r77_toys.py).

import logging  # noqa: E402

from phylotracer.HaploFinder import infer_projection_color_map  # noqa: E402


def _suffix_conflict_toy(n_red_same):
    lens_1 = [[f"{c}A", 100] for c in range(1, 6)]
    lens_2 = [[f"{c}{s}", 100] for s in "AB" for c in range(1, 6)]
    raw, g1, g2, k = {}, {}, {}, 0
    for c in range(1, 6):
        for _ in range(20):
            for tgt, col in ((f"{c}B", "red"), (f"{c}A", "blue")):
                k += 1
                g1[f"a{k}"], g2[f"b{k}"] = [f"{c}A", k, k], [tgt, k, k]
                raw[f"a{k}:b{k}"] = col
    for _ in range(n_red_same):
        k += 1
        g1[f"a{k}"], g2[f"b{k}"] = ["1A", k, k], ["1A", k, k]
        raw[f"a{k}:b{k}"] = "red"
    return raw, g1, g2, lens_1, lens_2


@pytest.mark.parametrize("n_red_same", [0, 1, 5])
def test_suffix_projection_is_ambiguous_when_density_contradicts_it(caplog, n_red_same):
    raw, g1, g2, lens_1, lens_2 = _suffix_conflict_toy(n_red_same)
    caplog.set_level(logging.WARNING)
    colours, projection = infer_projection_color_map(raw, g1, g2, lens_1, lens_2)
    assert set(projection.values()) == {"ambiguous"}
    assert sum(colours[key] != c for key, c in raw.items()) == 0
    if n_red_same:
        assert any("suffix" in r.getMessage() and "ambiguous" in r.getMessage() for r in caplog.records)


def test_suffix_projection_counts_only_donors_with_speciation_anchors():
    # same-suffix pairs that carry only blue anchors do not count towards the 60 % donor coverage:
    # 1 of 5 donors has red anchors on its same-suffix target -> not confident
    raw, g1, g2, lens_1, lens_2 = {}, {}, {}, [[f"{c}A", 100] for c in range(1, 6)], \
        [[f"{c}{s}", 100] for s in "AB" for c in range(1, 6)]
    k = 0
    for c in range(1, 6):
        for _ in range(10):
            k += 1
            g1[f"a{k}"], g2[f"b{k}"] = [f"{c}A", k, k], [f"{c}A", k, k]
            raw[f"a{k}:b{k}"] = "red" if c == 1 else "blue"
    _, projection = infer_projection_color_map(raw, g1, g2, lens_1, lens_2)
    assert set(projection.values()) == {"ambiguous"}


# --- R3-04: OrthoFilter_LB / OrthoFilter_Mono results do not depend on the polytomy child order -----
# LB: A1 (root-to-tip 0.40) in the polytomy (A1, A2, A3); its sisters are A2 (0.10) and A3 (0.25).
# Before the fix ete3 resolved the polytomy in input order and SRBR compared A1 with A2 alone in 2 of
# 6 orders (SRBR 3.0, removed). Now the sister set is all other children (mean 0.175, SRBR 1.29).
# Mono (nested): B0 in the polytomy (B0, T1, T2) inside the T lineage: removed in 2 of 6 orders.

import re  # noqa: E402

from ete3 import Tree  # noqa: E402


def _filter_runs(tmp_path, command, trees, *extra):
    genes = sorted({g.split(":")[0] for nwk in trees for g in re.findall(r"[A-Z]\d*_g:[\d.]+", nwk)})
    (tmp_path / "imap").write_text("".join(f"{g}\t{g.split('_')[0]}\n" for g in genes))
    (tmp_path / "taxa").write_text("".join(f"{g}\t{g[0]}\n" for g in genes))
    with open(tmp_path / "gf.txt", "w") as gf:
        for k, nwk in enumerate(trees):
            (tmp_path / f"t{k}.nwk").write_text(nwk + "\n")
            gf.write(f"t{k}\t{tmp_path / f't{k}.nwk'}\n")
    p = subprocess.run([sys.executable, "-m", "phylotracer.Phylo_Tracer", command, "--input_GF_list", "gf.txt",
                        "--input_imap", "imap", "--output_dir", "out", *extra],
                       cwd=tmp_path, env=dict(os.environ, PYTHONPATH=REPO, PYTHONHASHSEED="0",
                                              QT_QPA_PLATFORM="offscreen"),
                       capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    deleted = []
    for k in range(len(trees)):
        rows = [ln.split("\t") for ln in open(tmp_path / "out" / "delete_gene" / f"t{k}.delete_gene.tsv")]
        if command == "OrthoFilter_LB":
            deleted.append(sorted(r[1] for r in rows if r[0] != "tre_ID"))
        else:
            deleted.append(sorted(r[9].strip() for r in rows[1:] if r[8] == "1"))
    return deleted


LB_POLYTOMY = "(({p})50:0.05,((B1_g:0.1,B2_g:0.1)100:0.05,(C1_g:0.1,C2_g:0.1)100:0.05)100:0.05);"
MONO_POLYTOMY = ("((((({p})100:0.1,T3_g:0.1)100:0.1,T4_g:0.1)100:0.1,(B1_g:0.1,B2_g:0.1)100:0.1)100:0.1,"
                 "O_g:0.1);")


def test_lb_delete_set_is_the_same_for_every_polytomy_child_order(tmp_path):
    trees = [LB_POLYTOMY.format(p=",".join(order))
             for order in itertools.permutations(["A1_g:0.35", "A2_g:0.05", "A3_g:0.20"])]
    assert _filter_runs(tmp_path, "OrthoFilter_LB", trees) == [[]] * 6


def test_mono_delete_set_is_the_same_for_every_polytomy_child_order(tmp_path):
    trees = [MONO_POLYTOMY.format(p=",".join(order))
             for order in itertools.permutations(["B0_g:0.1", "T1_g:0.1", "T2_g:0.1"])]
    (tmp_path / "sptree.nwk").write_text("(((((T1,T2),T3),T4),((B0,B1),B2)),O);\n")
    deleted = _filter_runs(tmp_path, "OrthoFilter_Mono", trees, "--input_taxa", "taxa",
                           "--input_sps_tree", "sptree.nwk")
    assert len({tuple(d) for d in deleted}) == 1, deleted



def test_lb_writes_a_polytomy_as_a_polytomy(tmp_path):
    # R3-36: the resolved polytomy was written as 0-length bifurcations; it is no longer resolved
    _filter_runs(tmp_path, "OrthoFilter_LB", [LB_POLYTOMY.format(p="A1_g:0.35,A2_g:0.05,A3_g:0.20")])
    out = Tree(open(tmp_path / "out" / "pruned_tree" / "t0.nwk").read().strip())
    assert sorted(len(n.children) for n in out.traverse() if not n.is_leaf()) == [2, 2, 2, 2, 3]


# --- R3-11: Homeologous_exchange_direction names the subgenomes by their parents -------------------
# Before: B_to_A / A_to_B with A = the species_a-derived subgenome, while the A/B letters of
# <species_b>_subgenome follow the sorted parental names (here dip1 = A, dip2 = B): the same row read
# "A_to_B" for a dip2-derived copy whose subgenome label was B.


def test_direction_names_species_a_and_the_other_parent(tmp_path):
    rows, _, directions, _ = _haplofinder(_allotetraploid_toy(tmp_path / "with", True), *PARENTS)
    assert {d for _, d in directions} == {"dip2_to_dip1"}
    assert {r["hyb_subgenome"] for r in rows if r["Homeologous_exchange_direction"] != "."} == {"B"}
    header = [ln for ln in open(tmp_path / "with" / "out" / "haplofinder_output.tsv") if ln.startswith("#")]
    assert any("dip1_to_dip2" in ln and "dip2_to_dip1" in ln for ln in header)


def test_direction_without_parental_sps_calls_the_other_subgenome_other(tmp_path):
    _, _, directions, _ = _haplofinder(_allotetraploid_toy(tmp_path / "with", True))
    assert {d for _, d in directions} == {"dip2_to_other"}

# --- R3-02: OrthoFilter_LB SRBR denominator has a floor of 0.1 x the tree's mean root-to-tip distance ----
# A sister at (almost) zero distance from the root made SRBR explode (25,000 for an ordinary tip), and
# a sister at exactly zero skipped the tip altogether, RRBR included.

import io  # noqa: E402

from phylotracer import read_tree  # noqa: E402
from phylotracer.OrthoFilter_LB import remove_long_branches  # noqa: E402

LB_REST = "((B1:0.05,B2:0.05)100:0.05,(C1:0.05,C2:0.05)100:0.05)100:0.05"


def _lb_rows(newick):
    buf = io.StringIO()
    remove_long_branches(read_tree(newick), 5, 2.5, "or", buf, "t", {})
    return {r.split("\t")[1]: (float(r.split("\t")[2]), float(r.split("\t")[3])) for r in buf.getvalue().splitlines()}


def test_srbr_of_a_tip_next_to_a_zero_length_sister_uses_the_floor():
    # folder 77 toy with A2 twice the mean root-to-tip distance; its sister A1 sits at the root.
    # (With A2:0.05, below the mean, A2 is kept since Duet R4-03: SRBR needs RRBR >= 0.25.)
    rows = _lb_rows(f"((A1:0.000001,A2:0.3)100:0.000001,{LB_REST});")
    mean = (2e-6 + 0.300001 + 4 * 0.15) / 6
    assert set(rows) == {"A2"}          # RRBR 1.0 < 5: removed by SRBR, (2.0 - 0.1) / 0.1 = 19 >= 2.5
    assert abs(rows["A2"][1] - (0.300001 - 0.1 * mean) / (0.1 * mean)) < 1e-9


def test_short_tip_next_to_a_zero_length_sister_is_kept():
    assert _lb_rows(f"((A1:0.000001,A2:0.02)100:0.000001,{LB_REST});") == {}


def test_long_tip_next_to_a_sister_at_the_root_is_evaluated():
    # sister root-to-tip exactly 0: the tip was skipped before (neither RRBR nor SRBR computed)
    assert set(_lb_rows(f"((A1:0,A2:10)100:0,{LB_REST});")) == {"A2"}


# --- R3-08: Phylo_Rooter warns when an EBc run mixes trees with and without branch lengths -------
# ete3 reads a missing length as 1.0, so in a tree without lengths the EBc clock term measures node
# depth; the weights are learned from the whole run. Accuracy without lengths is in the docs.

from test_rooter_ebc import SSD, SSD_NO_O, _families, _run  # noqa: E402

MIXED_WARNING = "without branch lengths"


def _strip_lengths(families, names):
    return {k: (Tree(v).write(format=9) if k in names else v) for k, v in families.items()}


def test_ebc_run_mixing_trees_with_and_without_lengths_warns(tmp_path):
    fams = _families(SSD, SSD_NO_O)
    _out, basis, p = _run(tmp_path, _strip_lengths(fams, [k for k in fams if k.startswith("X")]))
    assert "ebc" in basis.values()
    assert "WARNING" in p.stderr and MIXED_WARNING in p.stderr and "6 of 36" in p.stderr


def test_ebc_run_with_all_lengths_or_none_does_not_warn(tmp_path):
    fams = _families(SSD, SSD_NO_O)
    (tmp_path / "a").mkdir()
    (tmp_path / "b").mkdir()
    _out, _basis, p = _run(tmp_path / "a", fams)
    assert MIXED_WARNING not in p.stderr
    _out, _basis, p = _run(tmp_path / "b", _strip_lengths(fams, list(fams)))
    assert MIXED_WARNING not in p.stderr


# --- R3-21: OrthoFilter_LB --rrbr_cutoff help states the bound RRBR <= n_leaves - 1 -----------------
# RRBR = (tip root-to-tip - mean) / mean <= n - 1 (all of the tree's root-to-tip length on one tip), so
# the default 5 never removes a tip by RRBR in a tree with 6 or fewer leaves. Documented, no method change.


def test_rrbr_cannot_exceed_n_leaves_minus_one():
    buf = io.StringIO()
    # 6 leaves, one tip carries almost all root-to-tip length: RRBR just below 5, never >= 5
    remove_long_branches(read_tree("((A:100,B:1e-9):1e-9,((C:1e-9,D:1e-9):1e-9,(E:1e-9,F:1e-9):1e-9):1e-9);"),
                         5, 1e12, "or", buf, "t", {})
    assert buf.getvalue() == ""


def test_rrbr_help_states_the_bound():
    from phylotracer.Phylo_Tracer import OrthoFilter_LB_parser
    text = next(a.help for a in OrthoFilter_LB_parser._actions if "--rrbr_cutoff" in a.option_strings)
    assert "n_leaves - 1" in text



# --- R3-24: HaploFinder numeric chromosome names that are not N -> N + k*n fall back to density matching -----
# donor chr1-chr5, target chr1-chr10 with the subgenomes interleaved (donor c ~ target 2c-1, its
# homeolog 2c). Before: the numeric-offset rule was not confident and every pair stayed ambiguous.


def test_numeric_names_without_offset_structure_use_density_matching():
    lens_1 = [[f"chr{c}", 100] for c in range(1, 6)]
    lens_2 = [[f"chr{c}", 100] for c in range(1, 11)]
    raw, g1, g2, k = {}, {}, {}, 0
    for c in range(1, 6):
        for _ in range(20):
            for tgt, col in ((f"chr{2 * c - 1}", "red"), (f"chr{2 * c}", "blue")):
                k += 1
                g1[f"a{k}"], g2[f"b{k}"] = [f"chr{c}", k, k], [tgt, k, k]
                raw[f"a{k}:b{k}"] = col
    _, projection = infer_projection_color_map(raw, g1, g2, lens_1, lens_2)
    for c in range(1, 6):
        assert projection[(f"chr{c}", f"chr{2 * c - 1}")] == "primary"
        assert projection[(f"chr{c}", f"chr{2 * c}")] == "homeologous"


def test_numeric_offset_system_still_uses_offsets():
    # chr1-5 -> chr1-10 with B = chr6-10 (offset 5): unchanged
    lens_1 = [[f"chr{c}", 100] for c in range(1, 6)]
    lens_2 = [[f"chr{c}", 100] for c in range(1, 11)]
    raw, g1, g2, k = {}, {}, {}, 0
    for c in range(1, 6):
        for _ in range(20):
            for tgt, col in ((f"chr{c}", "red"), (f"chr{c + 5}", "blue")):
                k += 1
                g1[f"a{k}"], g2[f"b{k}"] = [f"chr{c}", k, k], [tgt, k, k]
                raw[f"a{k}:b{k}"] = col
    _, projection = infer_projection_color_map(raw, g1, g2, lens_1, lens_2)
    assert projection[("chr2", "chr2")] == "primary" and projection[("chr2", "chr7")] == "homeologous"



# --- R3-25: HaploFinder gene tree with a node of one child -----------------------------------------
# ete3's event detection indexed the second child of every internal node: one such tree stopped the
# whole run (IndexError). The tree is now skipped and recorded (category unary_node_in_gene_tree).

from phylotracer.input_checks import reset_skipped_trees, skipped_trees  # noqa: E402

UNARY_OK = "((((ARD_1:1,ARH_1:1)100:1,(ARI_1:1,ARH_2:1)100:1)100:1,MED_1:1)100:1,GLY_1:1);"
UNARY = "(((((ARD_5:1,ARH_5:1)100:1)100:1,(ARI_5:1,ARH_6:1)100:1)100:1,MED_5:1)100:1,GLY_5:1);"


def test_haplofinder_reads_a_tree_with_a_unary_node(tmp_path):
    # R3-25 made HaploFinder skip such trees instead of crashing; since R3-18 the shared readers
    # remove unary nodes, so the tree is used and the skip (kept as a guard) no longer triggers
    lines = []
    for k, nwk in enumerate((UNARY_OK, UNARY)):
        (tmp_path / f"t{k}.nwk").write_text(nwk + "\n")
        lines.append(f"t{k}\t{tmp_path / f't{k}.nwk'}\n")
    (tmp_path / "gf.txt").write_text("".join(lines))
    genes = sorted(set(re.findall(r"[A-Z]{3}_\d+", UNARY_OK + UNARY)))
    (tmp_path / "imap").write_text("".join(f"{g}\t{g[:3]}\n" for g in genes))
    (tmp_path / "sp.nwk").write_text("((((ARH,ARI),ARD),MED),GLY);\n")
    reset_skipped_trees()
    pairs, _, _ = process_gd_result(str(tmp_path / "gf.txt"), str(tmp_path / "imap"), str(tmp_path / "sp.nwk"),
                                    "ARD", "ARH", 50, 50, parental_sps=["ARD", "ARI"], hyb_sps="ARH")
    assert any(line.startswith("ARD_1\tARH_1\t") for line in pairs)
    assert any("ARD_5" in line for line in pairs)
    assert [r for r in skipped_trees() if r[3] == "unary_node_in_gene_tree"] == []


# --- R3-28: split_summary.txt has no always-0 subgenome_unknown line ------------------------------

from phylotracer.HaploFinder import split_sequences  # noqa: E402


def test_split_summary_has_no_unknown_line(tmp_path):
    (tmp_path / "h.fa").write_text(">g1\nACGT\n>g2\nACGT\n>g3\nACGT\n")
    (tmp_path / "h.gff").write_text("chr1\tg1\t1\t4\t+\t1\nchr1\tg2\t5\t8\t+\t2\nchr1\tg3\t9\t12\t+\t3\n")
    split_sequences(str(tmp_path / "h.fa"), "unused.tsv", str(tmp_path / "h.gff"), str(tmp_path / "o"),
                    subgenome_assignments={"g1": "A", "g2": "B", "g3": "unknown"})
    summary = dict(ln.strip().split("=") for ln in open(tmp_path / "o" / "split_summary.txt"))
    assert summary == {"input_fasta_total": "3", "assigned_total": "2", "skipped_unassigned": "1",
                       "subgenome_A": "1", "subgenome_B": "1"}


# --- watchdog folder 81 M1: HaploFinder support cutoff 0 accepts unknown supports -------------------
# A child clade without a support label in a tree with supports (e.g. the old root after re-rooting
# by another tool) has an unknown support; NaN >= 0 is False, so even --gd_support 0 dropped the GD.

M1_LABELLED = ("(((((ARD_1:1,ARH_1:1)100:1,MED_1:1)100:1,((ARD_2:1,ARH_2:1)100:1,MED_2:1)100:1)95:1,"
               "GLY_1:1)100:1,OUT_1:1);")
M1_UNKNOWN = M1_LABELLED.replace("MED_1:1)100:1", "MED_1:1):1")


def _hf_pairs(tmp_path, nwk, cutoff):
    (tmp_path / "t.nwk").write_text(nwk + "\n")
    (tmp_path / "gf.txt").write_text(f"t\t{tmp_path / 't.nwk'}\n")
    genes = sorted(set(re.findall(r"[A-Z]{3}_\d+", nwk)))
    (tmp_path / "imap").write_text("".join(f"{g}\t{g[:3]}\n" for g in genes))
    (tmp_path / "sp.nwk").write_text("((((ARH,ARD),MED),GLY),OUT);\n")
    pairs, _, _ = process_gd_result(str(tmp_path / "gf.txt"), str(tmp_path / "imap"), str(tmp_path / "sp.nwk"),
                                    "ARD", "ARH", cutoff, cutoff)
    return sorted(pairs)


@pytest.mark.parametrize("cutoff", [0, 50])
def test_haplofinder_unknown_support_passes_only_cutoff_zero(tmp_path, cutoff):
    (tmp_path / "a").mkdir()
    (tmp_path / "b").mkdir()
    labelled = _hf_pairs(tmp_path / "a", M1_LABELLED, cutoff)
    unknown = _hf_pairs(tmp_path / "b", M1_UNKNOWN, cutoff)
    assert sum("blue" in p for p in labelled) == 2
    if cutoff == 0:
        assert unknown == labelled
    else:  # a positive cutoff still rejects an unknown support
        assert not any("blue" in p for p in unknown)
