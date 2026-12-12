"""HaploFinder microsynteny plot (--micro_region and related options).

Synthetic data from ``_simhaplo``: diploids ARD and ARI (chr01-chr02, 20 genes each, gene i at
i*1000..i*1000+500), allotetraploid ARH with the A subgenome on chr01-chr02 and the B subgenome
on chr03-chr04. In a normal locus ARD pairs with the A copy by speciation (red) and with the B copy
across the duplication (blue); ARI the other way round.
"""

import os

import pytest

import phylotracer.haplofinder_microsynteny as hm
from phylotracer.haplofinder_microsynteny import choose_parent_region, link_pairs, parse_region
from _cov_helpers import run
from _simhaplo import build

CLASSES = {(1, 3): "swap", (1, 16): "swap", (2, 6): "lossA"}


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


def _regions(path):
    return {f[1]: f for f in (line.rstrip("\n").split("\t") for line in open(path))
            if f[0] == "# region" and f[1] != "track"}


def _spy(monkeypatch):
    figures = []
    original = hm.build_figure

    def wrapper(tracks, links):
        fig = original(tracks, links)
        figures.append(fig)
        return fig

    monkeypatch.setattr(hm, "build_figure", wrapper)
    return figures


def _artists(fig):
    ax = fig.axes[0]
    texts = {t.get_gid(): t for t in ax.texts}
    links = {c.get_gid(): len(c.get_segments()) for c in ax.collections if (c.get_gid() or "").startswith("links_")}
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
    assert how.startswith("auto: chrA has 14 of 20 partner genes; longest collinear chain 11 genes")


def test_auto_parent_region_reversed_chain_and_none():
    hyb = {f"H{i}": ["c1", str(i * 100), str(i * 100 + 50), "+", str(i)] for i in range(1, 31)}
    par = {f"P{i}": ["c9", str(i * 100), str(i * 100 + 50), "+", str(i)] for i in range(1, 31)}
    pairs = {(f"P{31 - i}", f"H{i}"): "red" for i in range(5, 16)}  # inverted block P26..P16
    chrom, start, end, _ = choose_parent_region([f"H{i}" for i in range(5, 16)], pairs, par, hyb)
    assert (chrom, start, end) == ("c9", 1600, 2650)
    assert choose_parent_region(["H1"], pairs, par, hyb) is None


def test_link_pairs_take_the_dotplot_colour_and_drop_other_colours():
    lines = ["p1\th1\tred\n", "p2\th2\tblue\t.\n", "p3\th3\tgreen\n", "p4\tx\tred\n", "p1\th1\tblue\t.\n"]
    table_p = {"p1": 1, "p2": 1, "p3": 1, "p4": 1}
    table_h = {"h1": 1, "h2": 1, "h3": 1}
    # the last line of a repeated pair wins, as in read_haplofinder_pairs (the dotplot input)
    assert link_pairs(lines, table_p, table_h) == {("p1", "h1"): "blue", ("p2", "h2"): "blue"}


# ---------------------------------------------------------------- command line

def test_one_parent_layout_and_link_colours_match_the_pair_table(sim, monkeypatch):
    figures = _spy(monkeypatch)
    assert _haplo(monkeypatch, sim, "out", "--micro_region", "chr01:1k-20.5k") == 0
    out = sim / "out"
    tsv = out / "microsynteny_chr01_1000_20500.tsv"
    assert (out / "microsynteny_chr01_1000_20500.pdf").read_bytes()[:5] == b"%PDF-"
    links = _rows(tsv)
    pair_table = {(r["ARD_gene"], r["ARH_gene"]): r for r in _rows(out / "haplofinder_output.tsv")}
    regions = _regions(tsv)
    assert regions["hybrid"][2:7] == ["ARH", "chr01", "1000", "20500", "20"]
    assert regions["hybrid"][8] == "user"
    p_chr, p_start, p_end = regions["parent1"][3], int(regions["parent1"][4]), int(regions["parent1"][5])
    assert (p_chr, p_start, p_end) == ("chr01", 1000, 20500)
    assert regions["parent1"][8].startswith("auto: chr01 has 20 of 20 partner genes")
    # every drawn link is a pair of the table with its Raw_pair_color ...
    for row in links:
        assert row["parent"] == "ARD"
        assert pair_table[(row["parent_gene"], row["hybrid_gene"])]["Raw_pair_color"] == row["colour"]
    # ... and every red/blue pair of the table between the two regions is drawn
    expected = {(g_a, g_b) for (g_a, g_b), r in pair_table.items()
                if r["ARH_chr"] == "chr01" and r["ARD_chr"] == p_chr and r["Raw_pair_color"] in ("red", "blue")
                and p_start <= int(r["ARD_start"]) and int(r["ARD_end"]) <= p_end
                and 1000 <= int(r["ARH_start"]) and int(r["ARH_end"]) <= 20500}
    assert {(r["parent_gene"], r["hybrid_gene"]) for r in links} == expected
    colours = [r["colour"] for r in links]
    # 18 normal loci: red ARD-ARHa; the two swapped loci: ARD is sister of the B-located copy
    assert colours.count("red") == 18 and colours.count("blue") == 2
    (fig,) = figures
    texts, drawn, genes = _artists(fig)
    assert drawn == {"links_0_1_red": 18, "links_0_1_blue": 2}
    assert genes == {"genes_0": 20, "genes_1": 20}
    assert [texts[f"label_name_{i}"].get_text() for i in (0, 1)] == ["ARD", "ARH"]
    assert texts["label_name_0"].get_style() == "italic"
    assert texts["label_region_1"].get_text() == f"chr01: {1000 / 1e6:.3f}-{20500 / 1e6:.3f} Mb"
    assert texts["label_name_0"].get_position()[1] > texts["label_name_1"].get_position()[1]


def test_two_parent_layout_matches_a_run_with_the_second_parent_as_species_a(sim, monkeypatch):
    figures = _spy(monkeypatch)
    assert _haplo(monkeypatch, sim, "out", "--micro_region", "chr01:1000-20500", "--micro_parent2", "ARI",
                  "--micro_parent2_gff", "ARI.gff") == 0
    assert _haplo(monkeypatch, sim, "ari", species_a="ARI") == 0
    links = _rows(sim / "out" / "microsynteny_chr01_1000_20500.tsv")
    ari_table = {(r["ARI_gene"], r["ARH_gene"]): r["Raw_pair_color"] for r in _rows(sim / "ari" / "haplofinder_output.tsv")}
    ari_links = [r for r in links if r["parent"] == "ARI"]
    assert len(ari_links) == 20
    for row in ari_links:
        assert ari_table[(row["parent_gene"], row["hybrid_gene"])] == row["colour"]
    # ARI pairs with the A copy across the duplication (blue), except at the two swapped loci
    assert sorted(r["colour"] for r in ari_links).count("blue") == 18
    regions = _regions(sim / "out" / "microsynteny_chr01_1000_20500.tsv")
    assert [regions[k][2] for k in ("parent1", "hybrid", "parent2")] == ["ARD", "ARH", "ARI"]
    (fig,) = figures
    texts, drawn, genes = _artists(fig)
    assert drawn == {"links_0_1_red": 18, "links_0_1_blue": 2, "links_1_2_red": 2, "links_1_2_blue": 18}
    assert [texts[f"label_name_{i}"].get_text() for i in range(3)] == ["ARD", "ARH", "ARI"]
    ys = [texts[f"label_name_{i}"].get_position()[1] for i in range(3)]
    assert ys[0] > ys[1] > ys[2]


def test_user_parent_region_and_reversed_orientation(sim, monkeypatch):
    figures = _spy(monkeypatch)
    assert _haplo(monkeypatch, sim, "out", "--micro_region", "chr01:1000-10500",
                  "--micro_parent_region", "chr01:5k-15.5k") == 0
    tsv = sim / "out" / "microsynteny_chr01_1000_10500.tsv"
    regions = _regions(tsv)
    assert regions["parent1"][3:9] == ["chr01", "5000", "15500", "11", "forward", "user"]
    assert {r["parent_gene"] for r in _rows(tsv)} == {f"ARD_c1g{i:02d}" for i in range(5, 11)}
    # an inverted parent track is drawn right to left so that links do not cross
    tracks = [dict(name="P", chrom="c", start=0, end=100, reverse=True, genes=[("p1", 10, 20), ("p2", 80, 90)]),
              dict(name="H", chrom="c", start=0, end=100, reverse=False, genes=[("h1", 10, 20), ("h2", 80, 90)])]
    fig = hm.build_figure(tracks, [dict(top=0, bottom=1, top_gene="p1", bottom_gene="h2", colour="red")])
    (seg,) = [c for c in fig.axes[0].collections if c.get_gid() == "links_0_1_red"][0].get_segments()
    assert seg[0][0] == pytest.approx(0.85) and seg[1][0] == pytest.approx(0.85)
    region_label = [t for t in fig.axes[0].texts if t.get_gid() == "label_region_0"][0]
    assert region_label.get_text() == "c: 0.0001-0.0000 Mb"  # reversed track: end first


def test_outputs_without_the_options_are_unchanged(sim, monkeypatch):
    assert _haplo(monkeypatch, sim, "plain") == 0
    assert _haplo(monkeypatch, sim, "micro", "--micro_region", "chr01:1000-20500") == 0
    plain, micro = sim / "plain", sim / "micro"
    assert not [p for p in os.listdir(plain) if p.startswith("microsynteny")]
    for name in ("haplofinder_output.tsv", "haplofinder_pairs_dotplot.png"):
        assert (plain / name).read_bytes() == (micro / name).read_bytes()


@pytest.mark.parametrize("extra, message", [
    (["--micro_region", "chr99:1-100"], "chromosome 'chr99' is not in the ARH gene table"),
    (["--micro_region", "chr01:100-200"], "no ARH gene lies entirely inside the region"),
    (["--micro_region", "chr04:6000-6500"], "has a red or blue pair with ARD"),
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
    (["--micro_region", "chr01:1-2", "--micro_parent2", "ARI"], "go together"),
    (["--micro_region", "chr01:1-2", "--micro_parent2_region", "chr01:1-2"], "requires --micro_parent2"),
    (["--micro_region", "chr01:1-2", "--micro_parent2", "ARD", "--micro_parent2_gff", "ARD.gff"], "must differ"),
    (["--micro_region", "chr01:5-2"], "must be smaller"),
])
def test_option_errors_stop_before_the_run(sim, monkeypatch, capsys, extra, message):
    assert _haplo(monkeypatch, sim, "out", *extra) == 2
    assert message in capsys.readouterr().err
