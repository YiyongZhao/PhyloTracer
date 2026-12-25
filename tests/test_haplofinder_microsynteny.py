"""HaploFinder microsynteny plot (--micro_region and related options).

Synthetic data from ``_simhaplo``: diploids ARD and ARI (chr01-chr02, 20 genes each, gene i at
i*1000..i*1000+500), allotetraploid ARH with the A subgenome on chr01-chr02 and the B subgenome
on chr03-chr04. A normal locus is (((ARD,ARHa),(ARI,ARHb)),MED): its ingroup root is a GD node whose
two children both hold ARH, so ARD-ARHa is a GD ortholog (red: LCA = speciation node inside the GD)
and ARD-ARHb a GD paralog (blue: LCA = the GD); ARI the other way round. lossB and noparB loci have no such GD
node: their ARD-ARHa speciation pair is red in the raw pair table but gets no red/blue link here.
"""

import os

import pytest

import phylotracer.haplofinder_microsynteny as hm
from phylotracer.haplofinder_microsynteny import choose_parent_region, gd_link_pairs, parse_region
from _cov_helpers import run
from _simhaplo import build

CLASSES = {(1, 3): "swap", (1, 16): "swap", (1, 8): "lossB", (1, 12): "noparB", (2, 6): "lossA"}


@pytest.fixture
def sim(tmp_path):
    d = tmp_path / "data"
    build(str(d), classes=CLASSES)
    return d


def _haplo(monkeypatch, d, out, *extra, species_a="ARD"):
    return run(monkeypatch, d, "HaploFinder", "--input_GF_list", "gf.txt", "--input_imap", "gene2sps.imap",
               "--input_sps_tree", "sptree.nwk", "--species_a", species_a, "--species_b", "ARH",
               "--species_a_gff", f"{species_a}.gff", "--species_b_gff", "ARH.gff",
               "--species_a_lens", f"{species_a}.lens", "--species_b_lens", "ARH.lens",
               "--min_shared_pairs", "3", "--min_conv_pairs", "5", "--output_dir", out, *extra)


def _rows(path):
    lines = [line.rstrip("\n").split("\t") for line in open(path) if not line.startswith("#")]
    return [dict(zip(lines[0], row)) for row in lines[1:]]


def _summary(path):
    lines = [line.rstrip("\n").split("\t") for line in open(path) if line.startswith("# summary")]
    return {f[1]: dict(zip(lines[0][2:], map(int, f[2:]))) for f in lines[1:]}


def _write_synteny(d):
    """MCScanX .collinearity for ARD (parent first) and a JCVI-style .anchors for ARI (hybrid first),
    both pairing gene i of ARH chr01 with gene i of the parent's chr01 (i = 1..20)."""
    rows = [f"{k:3d}-{k:3d}:\tARD_c1g{i:02d}\tARH_c1g{i:02d}\t  1e-30" for k, i in enumerate(range(1, 21))]
    (d / "ard.collinearity").write_text("## Alignment 0: score=999.0 e_value=0 N=20 chr01&chr01 plus\n"
                                        + "\n".join(rows) + "\n")
    (d / "ari.anchors").write_text("###\n" + "".join(f"ARH_c1g{i:02d}\tARI_c1g{i:02d}\t500\n" for i in range(1, 21)))


def _regions(path):
    return {f[1]: f for f in (line.rstrip("\n").split("\t") for line in open(path))
            if f[0] == "# region" and f[1] != "track"}


def _spy(monkeypatch):
    figures = []
    original = hm.build_figure

    def wrapper(tracks, links, scale="bp"):
        fig = original(tracks, links, scale)
        figures.append(fig)
        return fig

    monkeypatch.setattr(hm, "build_figure", wrapper)
    return figures


def _artists(fig):
    ax = fig.axes[0]
    texts = {t.get_gid(): t for t in ax.texts}
    links = {c.get_gid(): len(c.get_paths()) for c in ax.collections if (c.get_gid() or "").startswith("links_")}
    genes = {c.get_gid(): len(c.get_paths()) for c in ax.collections if (c.get_gid() or "").startswith("genes_")}
    return texts, links, genes


# ---------------------------------------------------------------- region parsing

@pytest.mark.parametrize("text, expected", [
    ("chr05:540000-1200000", ("chr05", 540000, 1200000)),
    ("chr05:540,000-1,200,000", ("chr05", 540000, 1200000)),
    ("chr05:540k-1.2M", ("chr05", 540000, 1200000)),
    ("chr05:540kb-1.2Mb", ("chr05", 540000, 1200000)),
    ("chr05:0.54-1.2Mb", ("chr05", 540000, 1200000)),
    ("chr05:0.54-1.2mb", ("chr05", 540000, 1200000)),
    ("Chr5:10-20k", ("Chr5", 10000, 20000)),
    ("scaf:1:100-200", ("scaf:1", 100, 200)),
])
def test_parse_region(text, expected):
    assert parse_region(text) == expected


@pytest.mark.parametrize("text, message", [
    ("chr05", "is not CHR:START-END"),
    ("chr05:100", "is not CHR:START-END"),
    ("chr05:200-100", "must be smaller"),
    ("chr05:540000-1.2Mb", "must be smaller"),  # a unit after END only applies to both numbers
    ("chr05:1-2Gb", "unknown unit"),
])
def test_parse_region_errors(text, message):
    with pytest.raises(ValueError, match=message):
        parse_region(text)


# ---------------------------------------------------------------- automatic parent region

def test_auto_parent_region_known_answer_with_decoys():
    """Region genes H10-H20 pair collinearly with P40-P50 on chrA; decoys: chrB (scattered,
    fewer partner genes) and far, scattered partners on chrA itself (not in the chain)."""
    hyb = {f"H{i}": ["chrH", str(i * 1000), str(i * 1000 + 500), "+", str(i)] for i in range(1, 101)}
    par = {f"P{i}": ["chrA", str(i * 1000), str(i * 1000 + 500), "+", str(i)] for i in range(1, 501)}
    par.update({f"Q{i}": ["chrB", str(i * 1000), str(i * 1000 + 500), "+", str(i)] for i in range(1, 501)})
    pairs = {(f"P{30 + i}", f"H{i}"): ("red" if i % 4 else "blue") for i in range(10, 21)}
    # decoy chromosome: 6 partner genes far apart from each other
    pairs.update({(f"Q{q}", f"H{h}"): "blue" for q, h in ((5, 10), (120, 12), (250, 14), (380, 16), (470, 18), (60, 20))})
    # scattered partners on the chosen chromosome, far from the chain
    pairs.update({(f"P{p}", f"H{h}"): "blue" for p, h in ((200, 11), (300, 13), (450, 15))})
    # a pair of a gene outside the region does not count
    pairs[("Q7", "H50")] = "red"
    region_genes = [f"H{i}" for i in range(10, 21)]
    chrom, start, end, how = choose_parent_region(region_genes, pairs, par, hyb)
    assert (chrom, start, end) == ("chrA", 40000, 50500)
    assert how.startswith("auto from partner pairs: chrA has 14 of 20 partner genes; longest collinear chain 11 genes")


def test_auto_parent_region_reversed_chain_and_none():
    hyb = {f"H{i}": ["c1", str(i * 100), str(i * 100 + 50), "+", str(i)] for i in range(1, 31)}
    par = {f"P{i}": ["c9", str(i * 100), str(i * 100 + 50), "+", str(i)] for i in range(1, 31)}
    pairs = {(f"P{31 - i}", f"H{i}"): "red" for i in range(5, 16)}  # inverted block P26..P16
    chrom, start, end, _ = choose_parent_region([f"H{i}" for i in range(5, 16)], pairs, par, hyb)
    assert (chrom, start, end) == ("c9", 1600, 2650)
    assert choose_parent_region(["H1"], pairs, par, hyb) is None


def _gd(tmp_path, *newicks, parent="ARD", gd_support=50, hybrid_genes=None, with_conflicts=False,
        target_parents=("ARD", "ARI"), eligible_tree_ids=None):
    """gd_link_pairs on hand-written gene trees (species = leaf prefix)."""
    leaves = set()
    with open(tmp_path / "gf.txt", "w") as gf:
        for k, nwk in enumerate(newicks):
            (tmp_path / f"t{k}.nwk").write_text(nwk + "\n")
            gf.write(f"t{k}\t{tmp_path / f't{k}.nwk'}\n")
            leaves |= set(hm._LEAF_NAME.findall(nwk))
    (tmp_path / "imap").write_text("".join(f"{g}\t{g.split('_')[0]}\n" for g in sorted(leaves)))
    (tmp_path / "sp.nwk").write_text("(((ARH,ARI),ARD),MED);\n")
    pairs, conflicts = gd_link_pairs(str(tmp_path / "gf.txt"), str(tmp_path / "imap"), str(tmp_path / "sp.nwk"),
                                     parent, "ARH", gd_support, 50, hybrid_genes=hybrid_genes,
                                     target_parents=target_parents, eligible_tree_ids=eligible_tree_ids)
    return (pairs, conflicts) if with_conflicts else pairs


GD_TREE = "(((ARD_1:0.1,ARH_1:0.1)100:0.1,(ARI_1:0.1,ARH_2:0.1)100:0.1)100:0.1,MED_1:0.5);"


def test_speciation_pairs_outside_a_gd_are_not_red(tmp_path):
    """1:1 family and a family whose only duplication has ARH in one child: no red, no blue."""
    assert _gd(tmp_path, "((ARD_1:0.1,ARH_1:0.1)100:0.1,MED_1:0.5);",
               "(((ARD_2:0.1,ARH_2:0.1)100:0.1,ARI_2:0.2)100:0.1,MED_2:0.5);",
               "((ARD_3:0.1,(ARI_3:0.1,ARH_3:0.1)100:0.1)100:0.1,MED_3:0.5);") == {}


def test_gd_pairs_red_within_child_clades_blue_across(tmp_path):
    assert _gd(tmp_path, GD_TREE) == {("ARD_1", "ARH_1"): "red", ("ARD_1", "ARH_2"): "blue"}
    assert _gd(tmp_path, GD_TREE, parent="ARI") == {("ARI_1", "ARH_2"): "red", ("ARI_1", "ARH_1"): "blue"}
    # a GD child below --gd_support: no GD node, no link (the GD node itself sits on the outgroup's
    # terminal edge, so its support is 100 %); hybrid_genes keeps only pairs of these hybrid genes
    weak = GD_TREE.replace("ARH_2:0.1)100", "ARH_2:0.1)30")
    assert _gd(tmp_path, weak) == {}
    assert _gd(tmp_path, GD_TREE, hybrid_genes=["ARH_2"]) == {("ARD_1", "ARH_2"): "blue"}
    assert _gd(tmp_path, GD_TREE, hybrid_genes=["ARH_9"]) == {}


def test_nested_gds_each_pair_decided_at_its_lca(tmp_path):
    """Two GDs inside an outer GD: a pair meeting at the outer GD is blue too (its LCA is a GD)."""
    inner1 = "((ARD_1:0.1,ARH_1:0.1)100:0.1,(ARI_1:0.1,ARH_2:0.1)100:0.1)100:0.1"
    inner2 = "((ARD_2:0.1,ARH_3:0.1)100:0.1,(ARI_2:0.1,ARH_4:0.1)100:0.1)100:0.1"
    assert _gd(tmp_path, f"(({inner1},{inner2})100:0.1,MED_1:0.5);") == {
        ("ARD_1", "ARH_1"): "red", ("ARD_1", "ARH_2"): "blue", ("ARD_1", "ARH_3"): "blue", ("ARD_1", "ARH_4"): "blue",
        ("ARD_2", "ARH_3"): "red", ("ARD_2", "ARH_4"): "blue", ("ARD_2", "ARH_1"): "blue", ("ARD_2", "ARH_2"): "blue",
    }
    # a parent duplication with the hybrid in one child only: a pair whose LCA is that duplication gets no
    # colour; pairs whose LCA is the speciation node inside the GD are red, across the GD blue
    assert _gd(tmp_path, "((((ARD_1:0.1,ARH_1:0.1)100:0.1,(ARD_2:0.1,ARI_2:0.1)100:0.1)100:0.1,"
                         "(ARI_1:0.1,ARH_2:0.1)100:0.1)100:0.1,MED_1:0.5);") == {
        ("ARD_1", "ARH_1"): "red", ("ARD_1", "ARH_2"): "blue", ("ARD_2", "ARH_2"): "blue",
    }
    # parent-only duplication inside the GD: both parent copies are red to the hybrid copy of their clade
    assert _gd(tmp_path, "((((ARD_1:0.1,ARD_2:0.1)100:0.1,ARH_1:0.1)100:0.1,(ARI_1:0.1,ARH_2:0.1)100:0.1)100:0.1,"
                         "MED_1:0.5);") == {
        ("ARD_1", "ARH_1"): "red", ("ARD_2", "ARH_1"): "red", ("ARD_1", "ARH_2"): "blue", ("ARD_2", "ARH_2"): "blue",
    }


def test_lineage_duplication_inside_the_subgenome_gd_keeps_the_subgenome_links(tmp_path):
    """Review 47 case c02: parent ARI (sister of ARH) duplicated inside the ARI/ARD subgenome GD. The B-type
    copy ARH_2 stays blue to both ARI copies; ARD (the other parent) is red to ARH_2 and blue to the others."""
    tree = ("((((ARI_1:1,ARH_1:1)100:1,(ARI_2:1,ARH_3:1)100:1)100:1,(ARD_1:1,ARH_2:1)100:1)100:1,MED_1:1);")
    assert _gd(tmp_path, tree, parent="ARI") == {
        ("ARI_1", "ARH_1"): "red", ("ARI_2", "ARH_3"): "red",
        ("ARI_1", "ARH_3"): "blue", ("ARI_2", "ARH_1"): "blue",
        ("ARI_1", "ARH_2"): "blue", ("ARI_2", "ARH_2"): "blue",
    }
    assert _gd(tmp_path, tree, parent="ARD") == {
        ("ARD_1", "ARH_2"): "red", ("ARD_1", "ARH_1"): "blue", ("ARD_1", "ARH_3"): "blue",
    }


def test_older_gd_outside_the_parents_clade_gives_no_colour(tmp_path):
    """An old duplication shared with the outgroup MED, nested above two polyploidy GDs: pairs that meet
    only at the old GD get no colour; pairs inside each polyploidy GD are red / blue as usual."""
    copy1 = "(((ARD_1:0.1,ARH_1:0.1)100:0.1,(ARI_1:0.1,ARH_2:0.1)100:0.1)100:0.1,MED_1:0.5)100:0.1"
    copy2 = "(((ARD_2:0.1,ARH_3:0.1)100:0.1,(ARI_2:0.1,ARH_4:0.1)100:0.1)100:0.1,MED_2:0.5)100:0.1"
    assert _gd(tmp_path, f"({copy1},{copy2});") == {
        ("ARD_1", "ARH_1"): "red", ("ARD_1", "ARH_2"): "blue",
        ("ARD_2", "ARH_3"): "red", ("ARD_2", "ARH_4"): "blue",
    }
    # the clade is the LCA of the hybrid and the target parents: with ARI alone it is (ARH, ARI), so the
    # polyploidy GD (it also holds ARD) does not qualify
    assert _gd(tmp_path, GD_TREE, parent="ARI", target_parents=("ARI",)) == {}


def test_conflicts_across_trees_majority_and_order_independent(tmp_path):
    """The same pair red in one tree and blue in another: tie -> uncoloured; 2:1 -> majority colour;
    the result does not depend on the order of the gene-tree list."""
    flipped = "(((ARD_1:0.1,ARH_2:0.1)100:0.1,(ARI_1:0.1,ARH_1:0.1)100:0.1)100:0.1,MED_1:0.5);"
    assert _gd(tmp_path, GD_TREE, flipped, with_conflicts=True) == (
        {}, {("ARD_1", "ARH_1"): "tie", ("ARD_1", "ARH_2"): "tie"})
    expected = ({("ARD_1", "ARH_1"): "red", ("ARD_1", "ARH_2"): "blue"},
                {("ARD_1", "ARH_1"): "majority", ("ARD_1", "ARH_2"): "majority"})
    for order in ((GD_TREE, flipped, GD_TREE), (flipped, GD_TREE, GD_TREE), (GD_TREE, GD_TREE, flipped)):
        assert _gd(tmp_path, *order, with_conflicts=True) == expected


def test_synteny_reader_formats_and_errors(tmp_path):
    (tmp_path / "a.collinearity").write_text("## Alignment 0: score=9 e_value=0 N=2 a&b plus\n"
                                             "  0-  0:\tg1\th1\t      0\n  0-  1:\tg2\th2\t  1e-89\n")
    (tmp_path / "b.anchors").write_text("###\ng3\th3\t300\n")
    (tmp_path / "c.txt").write_text("g4 h4\n")
    (tmp_path / "d.wgdi").write_text("g5\t1\th5\t2\t-1\n")
    files = [str(tmp_path / n) for n in ("a.collinearity", "b.anchors", "c.txt", "d.wgdi")]
    assert hm.read_synteny(files) == {("g1", "h1"), ("g2", "h2"), ("g3", "h3"), ("g4", "h4"), ("g5", "h5")}
    (tmp_path / "bad").write_text("g1 h1\nlonely\n")
    with pytest.raises(hm.InputError, match=r"--micro_synteny: .*bad, line 2: expected a gene pair"):
        hm.read_synteny([str(tmp_path / "bad")])
    with pytest.raises(hm.InputError, match="--micro_synteny: file not found"):
        hm.read_synteny([str(tmp_path / "missing")])


# ---------------------------------------------------------------- command line

def test_one_parent_gd_colours_without_synteny(sim, monkeypatch, caplog):
    caplog.set_level("INFO", logger="phylotracer.haplofinder_microsynteny")
    figures = _spy(monkeypatch)
    assert _haplo(monkeypatch, sim, "out", "--micro_region", "chr01:1k-20.5k") == 0
    assert "no --micro_synteny file, so no grey (syntenic) links" in caplog.text
    out = sim / "out"
    tsv = out / "microsynteny_chr01_1000_20500.tsv"
    assert (out / "microsynteny_chr01_1000_20500.png").read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"
    assert b"<svg" in (out / "microsynteny_chr01_1000_20500.svg").read_bytes()
    assert not (out / "microsynteny_chr01_1000_20500.pdf").exists()
    links = {(r["parent_gene"], r["hybrid_gene"]): r["colour"] for r in _rows(tsv)}
    regions = _regions(tsv)
    assert regions["hybrid"][2:7] == ["ARH", "chr01", "1000", "20500", "20"]
    assert regions["hybrid"][8] == "user"
    assert regions["parent1"][3:6] == ["chr01", "1000", "20500"]
    assert regions["parent1"][8].startswith("auto from GD pairs: chr01 has 18 of 18 partner genes")
    expected = {(f"ARD_c1g{i:02d}", f"ARH_c1g{i:02d}"): "red" for i in range(1, 21) if i not in (3, 8, 12, 16)}
    expected.update({("ARD_c1g03", "ARH_c1g03"): "blue", ("ARD_c1g16", "ARH_c1g16"): "blue"})
    assert links == expected
    # the lossB / noparB speciation pairs are red in the raw pair table but are not GD pairs
    raw = {(r["ARD_gene"], r["ARH_gene"]): r["Raw_pair_color"] for r in _rows(out / "haplofinder_output.tsv")}
    assert raw[("ARD_c1g08", "ARH_c1g08")] == raw[("ARD_c1g12", "ARH_c1g12")] == "red"
    assert _summary(tsv) == {"ARD": dict(red=16, blue=2, grey=0, red_syntenic=0, blue_syntenic=0,
                                         red_partner_outside_region=0, blue_partner_outside_region=0,
                                         conflicts_majority=0, conflicts_tie_uncoloured=0)}
    assert "Microsynteny ARD region chr01:1000-20500" in caplog.text and "links red=16 blue=2 grey=0" in caplog.text
    (fig,) = figures
    texts, drawn, genes = _artists(fig)
    assert drawn == {"links_0_1_red": 16, "links_0_1_blue": 2}
    assert genes == {"genes_0": 20, "genes_1": 20}
    assert [texts[f"label_name_{i}"].get_text() for i in (0, 1)] == ["ARD", "ARH"]
    assert texts["label_name_0"].get_style() == "italic"
    assert texts["label_region_1"].get_text() == f"chr01: {1000 / 1e6:.3f}-{20500 / 1e6:.3f} Mb"
    assert texts["label_name_0"].get_position()[1] > texts["label_name_1"].get_position()[1]


def test_two_parents_with_synteny_grey_links_and_counts(sim, monkeypatch, caplog):
    figures = _spy(monkeypatch)
    _write_synteny(sim)
    assert _haplo(monkeypatch, sim, "out", "--micro_region", "chr01:1000-20500", "--micro_parent2", "ARI",
                  "--micro_parent2_gff", "ARI.gff", "--micro_synteny", "ard.collinearity", "ari.anchors") == 0
    tsv = sim / "out" / "microsynteny_chr01_1000_20500.tsv"
    rows = _rows(tsv)
    by_parent = {p: {(r["parent_gene"], r["hybrid_gene"]): (r["colour"], r["syntenic"]) for r in rows
                     if r["parent"] == p} for p in ("ARD", "ARI")}
    for p, gd_colour, swap_colour in (("ARD", "red", "blue"), ("ARI", "blue", "red")):
        for i in range(1, 21):
            colour = swap_colour if i in (3, 16) else "grey" if i in (8, 12) else gd_colour
            assert by_parent[p][(f"{p}_c1g{i:02d}", f"ARH_c1g{i:02d}")] == (colour, "yes")
        assert len(by_parent[p]) == 20
    assert _summary(tsv) == {
        "ARD": dict(red=16, blue=2, grey=2, red_syntenic=16, blue_syntenic=2,
                    red_partner_outside_region=0, blue_partner_outside_region=0,
                    conflicts_majority=0, conflicts_tie_uncoloured=0),
        "ARI": dict(red=2, blue=16, grey=2, red_syntenic=2, blue_syntenic=16,
                    red_partner_outside_region=0, blue_partner_outside_region=0,
                    conflicts_majority=0, conflicts_tie_uncoloured=0),
    }
    regions = _regions(tsv)
    assert [regions[k][2] for k in ("parent1", "hybrid", "parent2")] == ["ARD", "ARH", "ARI"]
    assert regions["parent1"][8].startswith("auto from synteny pairs: chr01 has 20 of 20 partner genes")
    assert regions["parent2"][8].startswith("auto from synteny pairs: chr01 has 20 of 20 partner genes")
    (fig,) = figures
    texts, drawn, genes = _artists(fig)
    assert drawn == {"links_0_1_red": 16, "links_0_1_blue": 2, "links_0_1_grey": 2,
                     "links_1_2_red": 2, "links_1_2_blue": 16, "links_1_2_grey": 2}
    zorder = {c.get_gid(): c.get_zorder() for c in fig.axes[0].collections}
    assert zorder["links_0_1_grey"] < zorder["links_0_1_red"]  # grey underneath
    assert [texts[f"label_name_{i}"].get_text() for i in range(3)] == ["ARD", "ARH", "ARI"]
    ys = [texts[f"label_name_{i}"].get_position()[1] for i in range(3)]
    assert ys[0] > ys[1] > ys[2]
    legend = [t.get_text() for t in fig.axes[0].get_legend().get_texts()]
    # first row: links; second row: gene strands (the legend fills column by column)
    assert legend == ["syntenic pair", hm.STRAND_LABELS["+"], "GD ortholog (same child clade)", "",
                      "GD paralog (opposite child clades)", ""]


def test_synteny_without_partners_falls_back_to_gd_pairs(sim, monkeypatch, caplog):
    _write_synteny(sim)
    assert _haplo(monkeypatch, sim, "out", "--micro_region", "chr01:1000-20500",
                  "--micro_synteny", "ari.anchors") == 0
    assert "Microsynteny ARD: no syntenic partner of the region in the --micro_synteny file(s)" in caplog.text
    regions = _regions(sim / "out" / "microsynteny_chr01_1000_20500.tsv")
    assert regions["parent1"][8].startswith("auto from GD pairs: chr01 has 18 of 18")


def test_user_parent_region_and_reversed_orientation(sim, monkeypatch):
    assert _haplo(monkeypatch, sim, "out", "--micro_region", "chr01:1000-10500",
                  "--micro_parent_region", "chr01:5k-15.5k") == 0
    tsv = sim / "out" / "microsynteny_chr01_1000_10500.tsv"
    regions = _regions(tsv)
    assert regions["parent1"][3:9] == ["chr01", "5000", "15500", "11", "forward", "user"]
    assert {r["parent_gene"] for r in _rows(tsv)} == {f"ARD_c1g{i:02d}" for i in range(5, 11) if i != 8}
    # an inverted parent track is drawn right to left so that links do not cross
    tracks = [dict(name="P", chrom="c", start=0, end=100, reverse=True, genes=[("p1", 10, 20), ("p2", 80, 90)]),
              dict(name="H", chrom="c", start=0, end=100, reverse=False, genes=[("h1", 10, 20), ("h2", 80, 90)])]
    fig = hm.build_figure(tracks, [dict(top=0, bottom=1, top_gene="p1", bottom_gene="h2", colour="red")])
    (path,) = [c for c in fig.axes[0].collections if c.get_gid() == "links_0_1_red"][0].get_paths()
    assert sorted({round(x, 6) for x, _ in path.vertices}) == [0.8, 0.9]  # p1 drawn at 0.8-0.9, as h2
    region_label = [t for t in fig.axes[0].texts if t.get_gid() == "label_region_0"][0]
    assert region_label.get_text() == "c: 0.0001-0.0000 Mb"  # reversed track: end first


def test_shuffled_gene_tree_list_gives_identical_plot_and_table(sim, monkeypatch):
    _write_synteny(sim)
    lines = (sim / "gf.txt").read_text().splitlines()
    (sim / "gf_shuffled.txt").write_text("\n".join(lines[::-1][1::2] + lines[::-1][::2]) + "\n")
    extra = ("--micro_region", "chr01:1000-20500", "--micro_parent2", "ARI", "--micro_parent2_gff", "ARI.gff",
             "--micro_synteny", "ard.collinearity", "ari.anchors")
    assert _haplo(monkeypatch, sim, "a", *extra) == 0
    gf = (sim / "gf.txt").read_text()
    (sim / "gf.txt").write_text((sim / "gf_shuffled.txt").read_text())
    assert _haplo(monkeypatch, sim, "b", *extra) == 0
    assert (sim / "gf.txt").read_text() != gf
    for name in ("microsynteny_chr01_1000_20500.tsv", "microsynteny_chr01_1000_20500.png", "microsynteny_chr01_1000_20500.svg"):
        assert (sim / "a" / name).read_bytes() == (sim / "b" / name).read_bytes()


def test_outputs_without_the_options_are_unchanged(sim, monkeypatch):
    _write_synteny(sim)
    assert _haplo(monkeypatch, sim, "plain") == 0
    assert _haplo(monkeypatch, sim, "micro", "--micro_region", "chr01:1000-20500", "--micro_parent2", "ARI",
                  "--micro_parent2_gff", "ARI.gff", "--micro_synteny", "ard.collinearity", "ari.anchors") == 0
    plain, micro = sim / "plain", sim / "micro"
    assert not [p for p in os.listdir(plain) if p.startswith("microsynteny")]
    for name in ("haplofinder_output.tsv", "haplofinder_pairs_dotplot.png"):
        assert (plain / name).read_bytes() == (micro / name).read_bytes()


@pytest.mark.parametrize("extra, message", [
    (["--micro_region", "chr99:1-100"], "chromosome 'chr99' is not in the ARH gene table"),
    (["--micro_region", "chr01:100-200"], "no ARH gene lies entirely inside the region"),
    (["--micro_region", "chr04:6000-6500"], "has a syntenic or GD partner in ARD"),
    (["--micro_region", "chr01:1000-2000", "--micro_synteny", "sptree.nwk"], "--micro_synteny: "),
    (["--micro_region", "chr01:1000-2000", "--micro_synteny", "nofile"], "--micro_synteny: file not found"),
    (["--micro_region", "chr01:1000-2000", "--micro_parent_region", "chrX:1-5"], "chromosome 'chrX' is not in the ARD"),
    (["--micro_region", "chr01:1000-2000", "--micro_parent2", "XYZ", "--micro_parent2_gff", "ARI.gff"],
     "--micro_parent2 XYZ: no gene of this species"),
])
def test_clear_input_errors(sim, monkeypatch, caplog, extra, message):
    assert _haplo(monkeypatch, sim, "out", *extra) == 2
    assert message in caplog.text
    assert not (sim / "out" / "haplofinder_output.tsv").exists() or "chr04" in extra[1]


@pytest.mark.parametrize("extra, message", [
    (["--micro_parent2", "ARI", "--micro_parent2_gff", "ARI.gff"], "requires --micro_region"),
    (["--micro_synteny", "ARD.gff"], "--micro_synteny requires --micro_region"),
    (["--micro_region", "chr01:1-2", "--micro_parent2", "ARI"], "go together"),
    (["--micro_region", "chr01:1-2", "--micro_parent2_region", "chr01:1-2"], "requires --micro_parent2"),
    (["--micro_region", "chr01:1-2", "--micro_parent2", "ARD", "--micro_parent2_gff", "ARD.gff"], "must differ"),
    (["--micro_region", "chr01:5-2"], "must be smaller"),
    (["--micro_scale", "gene"], "--micro_scale requires --micro_region"),
])
def test_option_errors_stop_before_the_run(sim, monkeypatch, capsys, extra, message):
    assert _haplo(monkeypatch, sim, "out", *extra) == 2
    assert message in capsys.readouterr().err


# ---------------------------------------------------------------- style: ribbons, gene scale, strands, JCVI files

def _track(name, genes, reverse=False, start=0, end=100):
    return dict(name=name, chrom="c", start=start, end=end, reverse=reverse, genes=genes)


def test_ribbon_spans_both_gene_boxes():
    tracks = [_track("P", [("p1", 10, 20), ("p2", 60, 70)]), _track("H", [("h1", 30, 40), ("h2", 80, 90)])]
    links = [dict(top=0, bottom=1, top_gene="p1", bottom_gene="h2", colour="red"),
             dict(top=0, bottom=1, top_gene="p2", bottom_gene="h1", colour="grey")]
    ax = hm.build_figure(tracks, links).axes[0]
    coll = {c.get_gid(): c for c in ax.collections}
    (red,) = coll["links_0_1_red"].get_paths()
    # lower edge of the top box (track y 1, box height 0.14) to the upper edge of the bottom box (track y 0)
    expected = [(0.1, 0.93), (0.2, 0.93), (0.9, 0.07), (0.8, 0.07)]
    assert [tuple(v) for v in red.vertices[:4]] == [pytest.approx(v) for v in expected]
    assert hm.ribbon((0.1, 0.2), (0.8, 0.9), 0.93, 0.07) == expected
    assert coll["links_0_1_grey"].get_zorder() < coll["links_0_1_red"].get_zorder() < coll["genes_0"].get_zorder()
    assert coll["links_0_1_grey"].get_alpha() == hm.LINK_ALPHA["grey"]


def test_gene_scale_equal_slots_in_position_order_and_reversed():
    genes = [("g1", 0, 5), ("g2", 10, 90), ("g3", 91, 92), ("g4", 95, 100)]
    fwd = hm.gene_extents(_track("P", genes), "gene")
    rev = hm.gene_extents(_track("P", genes, reverse=True), "gene")
    half = hm.SLOT_FILL / 8
    for k, g in enumerate(("g1", "g2", "g3", "g4")):
        assert fwd[g] == pytest.approx(((k + 0.5) / 4 - half, (k + 0.5) / 4 + half))
        assert rev[g] == pytest.approx(((3 - k + 0.5) / 4 - half, (3 - k + 0.5) / 4 + half))
    # bp scale: physical positions, narrow genes widened to MIN_BOX_WIDTH around their centre
    bp = hm.gene_extents(_track("P", genes, start=0, end=1000), "bp")
    assert bp["g2"] == pytest.approx((0.01, 0.09))
    assert bp["g3"] == pytest.approx((0.0915 - hm.MIN_BOX_WIDTH / 2, 0.0915 + hm.MIN_BOX_WIDTH / 2))
    assert hm.gene_extents(_track("P", genes, reverse=True, start=0, end=1000), "bp")["g2"] == pytest.approx((0.91, 0.99))
    # links follow the slots; the tracks share one set of columns (gene_columns): drawn order g4 g3 g2 g1,
    # g1-h2 chained, so h2 moves to g1's column 3 of 4 and g3, g2 sit in new columns before it
    tracks = [_track("P", genes, reverse=True), _track("H", [("h1", 0, 1), ("h2", 50, 51)])]
    fig = hm.build_figure(tracks, [dict(top=0, bottom=1, top_gene="g1", bottom_gene="h2", colour="blue")], "gene")
    (path,) = [c for c in fig.axes[0].collections if c.get_gid() == "links_0_1_blue"][0].get_paths()
    xs = [x for x, _ in path.vertices[:4]]
    assert xs == pytest.approx([0.875 - half, 0.875 + half, 0.875 + half, 0.875 - half])


def test_gene_boxes_coloured_by_strand():
    from matplotlib.colors import to_hex
    tracks = [_track("P", [("p1", 10, 20, "+"), ("p2", 30, 40, "-"), ("p3", 50, 60, ".")]),
              _track("H", [("h1", 10, 20), ("h2", 30, 40)])]
    ax = hm.build_figure(tracks, []).axes[0]
    coll = {c.get_gid(): c for c in ax.collections}
    assert [to_hex(c) for c in coll["genes_0"].get_facecolors()] == [
        hm.STRAND_COLOURS["+"], hm.STRAND_COLOURS["-"], hm.GENE_COLOUR]
    assert {to_hex(c) for c in coll["genes_1"].get_facecolors()} == {hm.GENE_COLOUR}
    legend = [t.get_text() for t in ax.get_legend().get_texts()]
    assert legend == [hm.LINK_LABELS["red"], hm.STRAND_LABELS["+"], hm.LINK_LABELS["blue"], hm.STRAND_LABELS["-"]]
    # no strand in the tables: no strand legend entries
    ax = hm.build_figure([_track("P", [("p1", 10, 20)]), _track("H", [("h1", 10, 20)])], []).axes[0]
    assert [t.get_text() for t in ax.get_legend().get_texts()] == [hm.LINK_LABELS["red"], hm.LINK_LABELS["blue"]]


def _read_jcvi(stem):
    """Minimal readers of the JCVI formats (jcvi.compara.synteny.BlockFile, jcvi.formats.bed.Bed,
    jcvi.graphics.synteny.Layout): ``colour*`` prefix, tab-separated columns, ``.`` = no gene;
    BED seqid, 0-based start, end, name, score, strand; layout track lines and ``e, i, j`` edges."""
    blocks = []
    for line in open(stem + ".blocks"):
        colour = None
        if "*" in line:
            colour, line = line.split("*", 1)
        blocks.append((colour, [None if c == "." else c for c in line.rstrip("\n").split("\t")]))
    bed = [line.rstrip("\n").split("\t") for line in open(stem + ".bed")]
    tracks, edges = [], []
    for line in open(stem + ".layout"):
        if line.startswith("#"):
            continue
        fields = [x.strip() for x in line.split(",")]
        if fields[0] == "e":
            edges.append((int(fields[1]), int(fields[2])))
        else:
            tracks.append(fields)
    return blocks, bed, tracks, edges


def test_jcvi_files_and_gene_scale_keep_the_table(sim, monkeypatch):
    _write_synteny(sim)
    extra = ("--micro_region", "chr01:1000-20500", "--micro_parent2", "ARI", "--micro_parent2_gff", "ARI.gff",
             "--micro_synteny", "ard.collinearity", "ari.anchors")
    assert _haplo(monkeypatch, sim, "bp", *extra) == 0
    assert _haplo(monkeypatch, sim, "gene", *extra, "--micro_scale", "gene") == 0
    name = "microsynteny_chr01_1000_20500"
    for suffix in (".tsv", ".blocks", ".bed", ".layout"):  # the scale changes the drawing only
        assert (sim / "bp" / (name + suffix)).read_bytes() == (sim / "gene" / (name + suffix)).read_bytes()
    assert (sim / "bp" / (name + ".png")).read_bytes() != (sim / "gene" / (name + ".png")).read_bytes()
    assert (sim / "bp" / (name + ".svg")).read_bytes() != (sim / "gene" / (name + ".svg")).read_bytes()

    blocks, bed, tracks, edges = _read_jcvi(str(sim / "bp" / name))
    rows = _rows(sim / "bp" / (name + ".tsv"))
    prefix = {"red": hm.LINK_COLOURS["red"], "blue": hm.LINK_COLOURS["blue"], "grey": None}
    assert all(len(cells) == 3 and cells[0] and (cells[1] is None) != (cells[2] is None) for _, cells in blocks)
    from_blocks = {(cells[1] or cells[2], cells[0]): colour for colour, cells in blocks}
    assert from_blocks == {(r["parent_gene"], r["hybrid_gene"]): prefix[r["colour"]] for r in rows}
    assert len(blocks) == len(rows) == 40
    first = [cells[1] is not None for _, cells in blocks]
    assert first == sorted(first, reverse=True)  # species_a rows, then parent2 rows
    assert [cells[0] for _, cells in blocks[:20]] == [f"ARH_c1g{i:02d}" for i in range(1, 21)]  # hybrid order

    gff = {line.split("\t")[1]: line.split("\t") for sp in ("ARD", "ARH", "ARI")
           for line in (sim / f"{sp}.gff").read_text().splitlines()}
    assert len({row[3] for row in bed}) == len(bed) == 60
    for seqid, start, end, gene, score, strand in bed:
        assert (seqid, int(start) + 1, int(end), strand) == (
            f"{gene.split('_')[0]}_{gff[gene][0]}", int(gff[gene][2]), int(gff[gene][3]), gff[gene][4])
    assert {g for _, cells in blocks for g in cells if g} <= {row[3] for row in bed}

    assert [t[7] for t in tracks] == ["ARH chr01", "ARD chr01", "ARI chr01"]
    assert all(len(t) == 8 and 0 <= float(t[0]) <= 1 and t[2] == "0" for t in tracks)
    assert float(tracks[1][1]) > float(tracks[0][1]) > float(tracks[2][1])  # ARD above ARH above ARI
    assert edges == [(0, 1), (0, 2)]


# ---------------------------------------------------------------- gene scale: cross-track alignment


def test_anchor_chain_longest_one_to_one_noncrossing_and_deterministic():
    pairs = [(0, 0), (1, 2), (2, 1), (3, 3), (3, 4), (4, 4)]
    chain = hm.anchor_chain(pairs)
    assert chain == [(0, 0), (2, 1), (3, 3), (4, 4)]  # pinned tie choice
    assert hm.anchor_chain(pairs[::-1]) == hm.anchor_chain(set(pairs)) == chain
    assert hm.anchor_chain([]) == []
    assert hm.anchor_chain([(5, 1), (5, 2), (6, 0)]) in ([(5, 1)], [(5, 2)], [(6, 0)])


def _cols(tracks, links, reference=1):
    columns, n = hm.gene_columns(tracks, links, reference)
    return columns, n


def _link(top, bottom, top_gene, bottom_gene, colour="red"):
    return dict(top=top, bottom=bottom, top_gene=top_gene, bottom_gene=bottom_gene, colour=colour)


def _genes(prefix, n, strand=None):
    return [(f"{prefix}{k}", 10 * k, 10 * k + 5) + ((strand,) if strand else ()) for k in range(n)]


H4 = _genes("h", 4)
P6 = _genes("p", 6)


def test_gene_columns_chain_gaps_and_crossing_link():
    """Chain h0-p0, h1-p3, h3-p4 (the crossing h3-p1 is left out); p1, p2 do not fit between h0 and h1
    and get new columns before h1, p5 one after h3."""
    links = [_link(0, 1, "p0", "h0"), _link(0, 1, "p3", "h1"), _link(0, 1, "p4", "h3"),
             _link(0, 1, "p1", "h3", "grey")]
    (p, h), n = _cols([_track("P", P6), _track("H", H4)], links)
    assert n == 7
    assert h == {"h0": 0, "h1": 3, "h2": 4, "h3": 5}
    assert p == {"p0": 0, "p1": 1, "p2": 2, "p3": 3, "p4": 5, "p5": 6}


def test_gene_columns_two_parents_share_new_columns():
    links = [_link(0, 1, "p0", "h0"), _link(0, 1, "p3", "h1"), _link(0, 1, "p4", "h3"),
             _link(1, 2, "h0", "q0"), _link(1, 2, "h1", "q2")]
    tracks = [_track("P", P6), _track("H", H4), _track("Q", _genes("q", 3))]
    (p, h, q), n = _cols(tracks, links)
    assert n == 7  # q1's new column before h1 is p1's, not an extra one
    assert h == {"h0": 0, "h1": 3, "h2": 4, "h3": 5}
    assert q == {"q0": 0, "q1": 1, "q2": 3}
    assert p == {"p0": 0, "p1": 1, "p2": 2, "p3": 3, "p4": 5, "p5": 6}


def test_gene_columns_reversed_track_uses_drawn_order():
    """Inverted parent r0..r4 drawn right to left (r4 first); r2 fits under h2, r1 gets a new column."""
    links = [_link(0, 1, "r4", "h0"), _link(0, 1, "r3", "h1"), _link(0, 1, "r0", "h3")]
    (r, h), n = _cols([_track("R", _genes("r", 5), reverse=True), _track("H", H4)], links)
    assert n == 5
    assert h == {"h0": 0, "h1": 1, "h2": 2, "h3": 4}
    assert r == {"r4": 0, "r3": 1, "r2": 2, "r1": 3, "r0": 4}


def test_gene_columns_parent_without_links():
    (p, h), n = _cols([_track("P", _genes("p", 3)), _track("H", H4)], [])
    assert (n, p, h) == (4, {"p0": 0, "p1": 1, "p2": 2}, {"h0": 0, "h1": 1, "h2": 2, "h3": 3})
    (p, h), n = _cols([_track("P", P6), _track("H", H4)], [])
    assert (n, list(p.values()), list(h.values())) == (6, list(range(6)), list(range(4)))
    fig = hm.build_figure([_track("P", P6), _track("H", H4), _track("Q", _genes("q", 2))],
                          [_link(0, 1, "p0", "h0")], "gene")
    assert {c.get_gid(): len(c.get_paths()) for c in fig.axes[0].collections
            if c.get_gid().startswith("genes_")} == {"genes_0": 6, "genes_1": 4, "genes_2": 2}


def test_gene_columns_random_tracks_keep_every_gene_in_order():
    import random
    rng = random.Random(83)
    for _ in range(200):
        tracks = [_track("P", _genes("p", rng.randint(1, 12)), reverse=rng.random() < 0.5),
                  _track("H", _genes("h", rng.randint(1, 12))),
                  _track("Q", _genes("q", rng.randint(1, 12)), reverse=rng.random() < 0.5)]
        links = [_link(0, 1, rng.choice(tracks[0]["genes"])[0], rng.choice(tracks[1]["genes"])[0])
                 for _ in range(rng.randint(0, 15))]
        links += [_link(1, 2, rng.choice(tracks[1]["genes"])[0], rng.choice(tracks[2]["genes"])[0])
                  for _ in range(rng.randint(0, 15))]
        columns, n = hm.gene_columns(tracks, links)
        used = set()
        for tr, cols in zip(tracks, columns):
            drawn = [g for g, *_ in tr["genes"]][::-1 if tr["reverse"] else 1]
            assert sorted(cols) == sorted(drawn)
            seq = [cols[g] for g in drawn]
            assert seq == sorted(set(seq)) and 0 <= seq[0] and seq[-1] < n  # all genes, in drawn order
            used |= set(seq)
        assert used == set(range(n))  # no empty column
        for t in (0, 2):  # chained links are vertical
            cols_h = [g for g, *_ in tracks[1]["genes"]]
            rank_h = {g: k for k, g in enumerate(cols_h)}
            drawn = [g for g, *_ in tracks[t]["genes"]][::-1 if tracks[t]["reverse"] else 1]
            rank_p = {g: k for k, g in enumerate(drawn)}
            pairs = {(rank_h[lk["bottom_gene" if t == 0 else "top_gene"]],
                      rank_p[lk["top_gene" if t == 0 else "bottom_gene"]])
                     for lk in links if t in (lk["top"], lk["bottom"])}
            for a, b in hm.anchor_chain(pairs):
                assert columns[1][cols_h[a]] == columns[t][drawn[b]]


def _ribbon_centres(fig, gid):
    coll = [c for c in fig.axes[0].collections if c.get_gid() == gid]
    out = []
    for path in (coll[0].get_paths() if coll else []):
        v = path.vertices
        out.append(((v[0][0] + v[1][0]) / 2, (v[2][0] + v[3][0]) / 2))
    return out


def test_gene_scale_chained_ribbons_vertical_unchained_slanted():
    links = [_link(0, 1, "p0", "h0"), _link(0, 1, "p3", "h1"), _link(0, 1, "p4", "h3"),
             _link(0, 1, "p1", "h3", "grey")]
    fig = hm.build_figure([_track("P", P6), _track("H", H4)], links, "gene")
    for top, bottom in _ribbon_centres(fig, "links_0_1_red"):
        assert top == pytest.approx(bottom)
    ((top, bottom),) = _ribbon_centres(fig, "links_0_1_grey")
    assert (top, bottom) == pytest.approx((1.5 / 7, 5.5 / 7))
    # bp scale keeps the physical layout
    fig = hm.build_figure([_track("P", P6), _track("H", H4)], links, "bp")
    assert sorted(t for t, _ in _ribbon_centres(fig, "links_0_1_red")) == pytest.approx([0.025, 0.325, 0.425])


def test_gene_scale_cli_aligns_a_longer_parent_region(sim, monkeypatch):
    """10 hybrid genes, 15 parent genes (user region): the 9 GD links are chained and vertical, the
    five extra parent genes get new columns after the hybrid's last gene."""
    figures = _spy(monkeypatch)
    extra = ("--micro_region", "chr01:1000-10500", "--micro_parent_region", "chr01:1k-15.5k", "--micro_scale", "gene")
    assert _haplo(monkeypatch, sim, "a", *extra) == 0
    assert _haplo(monkeypatch, sim, "b", *extra) == 0
    fig = figures[0]
    centres = _ribbon_centres(fig, "links_0_1_red") + _ribbon_centres(fig, "links_0_1_blue")
    assert len(centres) == 9
    for top, bottom in centres:
        assert top == pytest.approx(bottom)
    assert max(t for t, _ in centres) == pytest.approx(9.5 / 15)  # h10 in column 9 of 15
    for name in ("microsynteny_chr01_1000_10500.png", "microsynteny_chr01_1000_10500.svg"):
        assert (sim / "a" / name).read_bytes() == (sim / "b" / name).read_bytes()  # deterministic


# ---------------------------------------------------------------- strand colour as drawn, box outline


def test_reversed_track_strand_colours_follow_the_drawn_direction():
    from matplotlib.colors import to_hex
    genes = [("g1", 10, 20, "+"), ("g2", 30, 40, "-"), ("g3", 50, 60, ".")]
    for scale in ("bp", "gene"):
        hybrid = [(g.replace("g", "h"),) + tuple(rest) for g, *rest in genes]
        tracks = [_track("P", genes, reverse=True), _track("H", hybrid)]
        coll = {c.get_gid(): c for c in hm.build_figure(tracks, [], scale).axes[0].collections}
        assert [to_hex(c) for c in coll["genes_0"].get_facecolors()] == [
            hm.STRAND_COLOURS["-"], hm.STRAND_COLOURS["+"], hm.GENE_COLOUR]  # reversed: + drawn as -
        assert [to_hex(c) for c in coll["genes_1"].get_facecolors()] == [
            hm.STRAND_COLOURS["+"], hm.STRAND_COLOURS["-"], hm.GENE_COLOUR]  # forward: unchanged
    # a reversed track with only + genes shows the - legend entry; the labels name the drawn direction
    ax = hm.build_figure([_track("P", [("p1", 1, 5, "+")], reverse=True), _track("H", [("h1", 1, 5)])], []).axes[0]
    assert [t.get_text() for t in ax.get_legend().get_texts()] == [
        hm.LINK_LABELS["red"], hm.STRAND_LABELS_REVERSED["-"], hm.LINK_LABELS["blue"], ""]
    assert hm.STRAND_LABELS_REVERSED == {"+": "gene \u2192 (+ strand; \u2212 on reversed track)",
                                         "-": "gene \u2190 (\u2212 strand; + on reversed track)"}
    # no reversed track: the plain strand labels
    ax = hm.build_figure([_track("P", [("p1", 1, 5, "+")]), _track("H", [("h1", 1, 5)])], []).axes[0]
    assert [t.get_text() for t in ax.get_legend().get_texts()][1] == hm.STRAND_LABELS["+"] == "gene, + strand"


@pytest.mark.parametrize("scale", ["bp", "gene"])
def test_gene_boxes_have_a_thin_dark_outline(scale):
    from matplotlib.colors import to_rgba
    tracks = [_track("P", [("p1", 10, 20, "+"), ("p2", 30, 40, "-")]), _track("H", [("h1", 10, 20)])]
    coll = {c.get_gid(): c for c in hm.build_figure(tracks, [], scale).axes[0].collections}
    for gid in ("genes_0", "genes_1"):
        edges = coll[gid].get_edgecolors()
        assert len(edges) >= 1
        for r, g, b, a in edges:
            assert r == g == b and r < 0.4 and a == 1  # dark grey
        assert list(coll[gid].get_linewidths()) == [pytest.approx(0.3)] * len(coll[gid].get_paths())
        assert all(to_rgba(f) != to_rgba(e) for f, e in zip(coll[gid].get_facecolors(), edges))
    # boxes narrower than 1 pt (here 600 genes on one track) get no outline, so they keep their colour
    dense = [_track("P", _genes("p", 600, "+"), end=6000), _track("H", _genes("h", 600, "-"), end=6000)]
    coll = {c.get_gid(): c for c in hm.build_figure(dense, [], scale).axes[0].collections}
    assert set(coll["genes_0"].get_linewidths()) == {0.0}


def test_microsynteny_tree_structure(tmp_path):
    assert _gd(tmp_path, GD_TREE.replace("MED_1:0.5", "MED_1:0.5,MED_2:0.5")) == {}
    # The standard reader collapses unary nodes before either analysis.
    assert _gd(tmp_path, GD_TREE.replace("MED_1:0.5", "(MED_1:0.5):0.1")) == _gd(tmp_path, GD_TREE)
    assert _gd(tmp_path, GD_TREE, eligible_tree_ids=set()) == {}


def test_only_structurally_eligible_families_vote(monkeypatch, sim):
    _write_synteny(sim)
    gf = sim / "gf.txt"
    family = sim / "trees" / "F001.nwk"
    original = family.read_text().strip()
    # Only the second parent is present in this valid family.
    family.write_text("((ARI_c1g02:0.1,ARH_c1g02:0.1)100:0.1,ARH_c3g02:0.1)100;\n")
    args = ("--micro_region", "chr01:1000-20500", "--micro_parent2", "ARI",
            "--micro_parent2_gff", "ARI.gff", "--micro_synteny", "ard.collinearity", "ari.anchors")
    assert _haplo(monkeypatch, sim, "base", *args) == 0
    bad = sim / "trees" / "unrooted.nwk"
    bad.write_text(original[:-2] + ",MED_c2g01:0.5);\n")
    gf.write_text(gf.read_text() + f"bad\t{bad}\n")
    assert _haplo(monkeypatch, sim, "mixed", *args) == 0
    stem = "microsynteny_chr01_1000_20500"
    for name in ["haplofinder_output.tsv"] + [stem + ext for ext in (".tsv", ".blocks", ".bed", ".layout")]:
        assert (sim / "base" / name).read_bytes() == (sim / "mixed" / name).read_bytes()
    rows = _rows(sim / "mixed" / (stem + ".tsv"))
    assert any(r["parent_gene"] == "ARI_c1g02" and r["colour"] == "red" for r in rows)
    assert any(r["parent_gene"] == "ARD_c1g02" and r["colour"] == "grey" for r in rows)
    skipped = (sim / "mixed" / "skipped_trees.tsv").read_text().splitlines()
    assert len([line for line in skipped if "bad" in line.split("\t")]) == 1
