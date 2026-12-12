"""HaploFinder in process on the synthetic allotetraploid of ``_simhaplo``: table, dotplot, subgenomes, FASTA split.

Data (``_simhaplo.build``): diploids ARD (A parent) and ARI (B parent) with chr01-chr02 of
20 genes; tetraploid ARH with the A subgenome on chr01-chr02 and the B subgenome on
chr03-chr04; MED outgroup; one gene tree per locus. Every gene's GFF order is its locus
number and every lens entry is 20, so a gene's position on the dotplot is known by hand:

    step_a = 0.92 / 40 (ARD), step_b = 0.92 / 80 (ARH)
    dot centre = (0.05 + (offset_b + order_b) * step_b, 0.95 - (offset_a + order_a) * step_a)

with offset = 20 * (chromosome index). Loci classes (truth from ``build``): ARH chr03
genes 8-12 are A-derived (homoeologous exchange), loci 3 and 16 of chr01 are swapped,
and chr02 loci 5-8 are auto / lossA / lossB / no-ARI trees.

The options removed on the release branch (--cluster_file, --n_permutations,
--p_threshold and the p-value helpers) are not used here.
"""

import os

import pytest

import phylotracer.HaploFinder as hf
from phylotracer.HaploFinder import (
    _detect_mode,
    _normalize_chr_num,
    assign_colors_by_alignment,
    assign_hybrid_subgenome,
    calculate_he_direction,
    find_gene_pair_info,
    get_chromosome_subgenome,
    infer_homolog_pairs_from_collinearity,
    read_fasta,
    read_haplofinder_pairs,
    read_homolog_pair_map,
    split_sequences,
    write_fasta,
)
from _cov_helpers import pdf_text, png_shape, run
from _simhaplo import build

CLASSES = {(1, i): "he" for i in (8, 9, 10, 11, 12)}
CLASSES.update({(1, 3): "swap", (1, 16): "swap", (2, 5): "auto", (2, 6): "lossA", (2, 7): "lossB",
                (2, 8): "noparB"})
STEP_A, STEP_B = 0.92 / 40, 0.92 / 80


@pytest.fixture
def sim(tmp_path):
    d = tmp_path / "data"
    truth = build(str(d), classes=CLASSES)
    return d, truth


def _haplo(monkeypatch, d, out, *extra):
    return run(monkeypatch, d, "HaploFinder", "--input_GF_list", "gf.txt", "--input_imap", "gene2sps.imap",
               "--input_sps_tree", "sptree.nwk", "--species_a", "ARD", "--species_b", "ARH",
               "--species_a_gff", "ARD.gff", "--species_b_gff", "ARH.gff", "--species_a_lens", "ARD.lens",
               "--species_b_lens", "ARH.lens", "--min_shared_pairs", "3", "--min_conv_pairs", "5",
               "--output_dir", out, *extra)


def _table(path):
    lines = [line.rstrip("\n").split("\t") for line in open(path) if not line.startswith("#")]
    header = lines[0]
    return [dict(zip(header, row)) for row in lines[1:]]


def _order(gene):
    """ARH_c3g09 -> (chromosome index 2, order 9)."""
    chrom, order = gene.split("_c")[1].split("g")
    return int(chrom) - 1, int(order)


def _spy_dots(monkeypatch):
    dots, texts = [], []
    original_circle, original_save = hf.DrawCircle, hf.plt.savefig

    def circle(ax, loc, radius, color, alpha):
        dots.append((round(loc[0], 9), round(loc[1], 9), color, alpha))
        return original_circle(ax, loc, radius, color, alpha)

    def savefig(name, *args, **kwargs):
        if str(name).endswith(".png"):
            texts[:] = [t.get_text() for ax in hf.plt.gcf().axes for t in ax.texts]
        return original_save(name, *args, **kwargs)

    monkeypatch.setattr(hf, "DrawCircle", circle)
    monkeypatch.setattr(hf.plt, "savefig", savefig)
    return dots, texts


def test_table_projection_and_exchange_zone(sim, monkeypatch):
    d, _ = sim
    assert _haplo(monkeypatch, d, "out") == 0
    rows = _table(d / "out" / "haplofinder_output.tsv")
    by_pair = {(r["ARD_gene"], r["ARH_gene"]): r for r in rows}
    # one row per ARD-ARH pair of the trees: 20 + 20 on chr01, 18 + 16 on chr02 (auto, lossA, lossB, noparB)
    assert len(rows) == 74
    projection = {(r["ARD_chr"], r["ARH_chr"]): r["Projection_type"] for r in rows}
    assert projection == {("chr01", "chr01"): "primary", ("chr01", "chr03"): "homeologous",
                          ("chr02", "chr02"): "primary", ("chr02", "chr04"): "homeologous"}
    # Pair_color is the projection colour, Raw_pair_color the gene-tree colour
    for r in rows:
        assert r["Pair_color"] == ("red" if r["Projection_type"] == "primary" else "blue")
    # exchanged loci: ARD is sister of both ARH copies -> two speciation (red) pairs
    for i in range(8, 13):
        r = by_pair[(f"ARD_c1g{i:02d}", f"ARH_c3g{i:02d}")]
        assert (r["Raw_pair_color"], r["Pair_type"], r["Homeologous_exchange_direction"]) == (
            "red", "Orthologs", "A_to_B")
    # swapped locus 3: ARD is sister of the B-located copy
    assert by_pair[("ARD_c1g03", "ARH_c1g03")]["Homeologous_exchange_direction"] == "B_to_A"
    # one conversion zone on chr01 & chr03 around the exchanged block
    zone = {_order(r["ARH_gene"])[1] for r in rows if r["Gene_conversion_zone"] != "."}
    assert {8, 9, 10, 11, 12} <= zone <= set(range(6, 15))
    assert {r["Gene_conversion_chr_pair"] for r in rows if r["Gene_conversion_zone"] != "."} == {"chr01&chr03"}
    # no subgenome assignment without --hyb_sps
    assert {r["ARH_subgenome"] for r in rows} == {"."}


def test_dotplot_draws_one_dot_per_pair_at_its_genes_in_its_pair_colour(sim, monkeypatch):
    d, _ = sim
    dots, texts = _spy_dots(monkeypatch)
    assert _haplo(monkeypatch, d, "out") == 0
    out = d / "out"
    png_shape(out / "haplofinder_pairs_dotplot.png")
    pdf_text(out / "haplofinder_pairs_dotplot.pdf")
    expected = []
    for r in _table(out / "haplofinder_output.tsv"):
        ca, oa = _order(r["ARD_gene"])
        cb, ob = _order(r["ARH_gene"])
        x = 0.05 + (20 * cb + ob) * STEP_B
        y = 0.95 - (20 * ca + oa) * STEP_A
        # the projection colour is the signal colour of a confident pair: drawn opaque
        expected.append((round(x, 9), round(y, 9), r["Pair_color"], 0.85))
    assert sorted(dots) == sorted(expected)
    # axis labels: the chromosomes of both lens files and the two species
    assert sorted(texts) == sorted(["chr01", "chr02", "ARD", "chr01", "chr02", "chr03", "chr04", "ARH"])


def test_dotplot_chromosome_subset_draws_only_the_listed_chromosomes(sim, monkeypatch):
    d, _ = sim
    (d / "ca.txt").write_text("chr01\n")
    (d / "cb.txt").write_text("chr01\nchr03\n")
    dots, texts = _spy_dots(monkeypatch)
    assert _haplo(monkeypatch, d, "out", "--visual_chr_a", "ca.txt", "--visual_chr_b", "cb.txt") == 0
    # 20 pairs on chr01 & chr01 and 20 on chr01 & chr03; the subset axes have 20 and 40 genes
    assert len(dots) == 40
    xs = {x for x, _, _, _ in dots}
    assert all(0.05 < x <= 0.05 + 0.92 for x in xs)
    assert sorted(texts) == sorted(["chr01", "ARD", "chr01", "chr03", "ARH"])


# Fixed 2026-12-12 (was a strict xfail): the --visual_chr_* subsets were also used for mode detection,
# projection inference and zone scanning, so chr01 & chr03 turned 'ambiguous' and the zone disappeared.
def test_visual_chromosome_subset_does_not_change_the_table(sim, monkeypatch):
    d, _ = sim
    (d / "ca.txt").write_text("chr01\n")
    (d / "cb.txt").write_text("chr01\nchr03\n")
    assert _haplo(monkeypatch, d, "full") == 0
    assert _haplo(monkeypatch, d, "subset", "--visual_chr_a", "ca.txt", "--visual_chr_b", "cb.txt") == 0
    assert _table(d / "subset" / "haplofinder_output.tsv") == _table(d / "full" / "haplofinder_output.tsv")


# Fixed 2026-12-12 (was a strict xfail): --visual_chr_a without --visual_chr_b (or the reverse) was ignored
# without a message. A one-sided subset is now applied to that species; the other shows all chromosomes.
def test_one_sided_chromosome_subset_is_applied_or_reported(sim, monkeypatch, caplog):
    d, _ = sim
    (d / "ca.txt").write_text("chr01\n")
    dots, texts = _spy_dots(monkeypatch)
    code = _haplo(monkeypatch, d, "out", "--visual_chr_a", "ca.txt")
    reported = code != 0 or "visual_chr" in caplog.text
    applied = "chr02" not in texts[:2] and len(dots) == 40
    assert reported or applied


def _analysis_files(folder):
    """Every output except the two dotplot images and run_info.json (provenance: options, times), as bytes."""
    return {p.name: p.read_bytes() for p in sorted(folder.iterdir())
            if p.is_file() and not p.name.endswith(("_dotplot.pdf", "_dotplot.png", "run_info.json"))}


@pytest.mark.parametrize("subset", [("a", "b"), ("a",), ("b",)])
def test_analysis_outputs_are_byte_identical_with_and_without_visual_chr(sim, monkeypatch, subset):
    d, _ = sim
    (d / "ca.txt").write_text("chr01\n")
    (d / "cb.txt").write_text("chr03\n")
    arh = [f"ARH_c{c}g{i:02d}" for c in (1, 2, 3, 4) for i in range(1, 21)]
    write_fasta({g: "ACGT" * 3 for g in arh}, str(d / "arh.fa"))
    common = ("--hyb_sps", "ARH", "--parental_sps", "ARD ARI", "--input_fasta", "arh.fa")
    extra = []
    for side in subset:
        extra += [f"--visual_chr_{side}", f"c{side}.txt"]
    assert _haplo(monkeypatch, d, "full", *common) == 0
    assert _haplo(monkeypatch, d, "subset", *common, *extra) == 0
    full, sub = _analysis_files(d / "full"), _analysis_files(d / "subset")
    assert "haplofinder_output.tsv" in full and "split_assignment.tsv" in full
    assert sorted(sub) == sorted(full)
    for name in full:
        assert sub[name] == full[name], name


def test_one_sided_subset_draws_the_listed_chromosomes_against_all_of_the_other_species(sim, monkeypatch, caplog):
    d, _ = sim
    caplog.set_level("INFO")
    (d / "cb.txt").write_text("chr03\n")
    dots, texts = _spy_dots(monkeypatch)
    assert _haplo(monkeypatch, d, "out", "--visual_chr_b", "cb.txt") == 0
    # species A axis: both chromosomes; species B axis: chr03 only
    assert sorted(texts) == sorted(["chr01", "chr02", "ARD", "chr03", "ARH"])
    # 20 pairs ARD chr01 & ARH chr03, all drawn across the full width of the one-chromosome B axis
    assert len(dots) == 20
    assert {x for x, _, _, _ in dots} == {round(0.05 + i * 0.92 / 20, 9) for i in range(1, 21)}
    assert "Only --visual_chr_b was given" in caplog.text


def test_visual_chr_list_without_any_lens_chromosome_is_reported(sim, monkeypatch, caplog):
    d, _ = sim
    (d / "ca.txt").write_text("chrZZ\n")
    assert _haplo(monkeypatch, d, "out", "--visual_chr_a", "ca.txt") == 0
    assert "none of the listed chromosomes is in the lens file" in caplog.text


@pytest.mark.parametrize("parents", ["ARD ARI", "ARI ARD"])
def test_subgenome_assignment_and_fasta_split(sim, monkeypatch, parents):
    """A = ARD, B = ARI (labels follow the sorted parent names, whatever the order given).

    One more tree puts ARH_c1g01 next to ARI, while its own locus tree puts it next to
    ARD: conflicting assignments make it 'unknown', and it is left out of the split.
    """
    d, truth = sim
    extra = "(((ARI_x1:0.1,ARH_c1g01:0.1)100:0.1,ARD_x1:0.2)100:0.1,MED_x1:0.5);"
    (d / "trees" / "X.nwk").write_text(extra + "\n")
    with open(d / "gf.txt", "a") as fh:
        fh.write(f"X\t{d / 'trees' / 'X.nwk'}\n")
    with open(d / "gene2sps.imap", "a") as fh:
        fh.write("ARI_x1\tARI\nARD_x1\tARD\nMED_x1\tMED\n")
    arh = [f"ARH_c{c}g{i:02d}" for c in (1, 2, 3, 4) for i in range(1, 21)]
    write_fasta({g: "ACGT" * 3 for g in arh + ["ARH_not_in_any_tree"]}, str(d / "arh.fa"))

    assert _haplo(monkeypatch, d, "out", "--hyb_sps", "ARH", "--parental_sps", parents,
                  "--input_fasta", "arh.fa") == 0
    out = d / "out"
    expected = {g: lab for g, (lab, _) in truth.items() if lab in ("A", "B") and g != "ARH_c1g01"}
    rows = [line.rstrip("\n").split("\t") for line in open(out / "split_assignment.tsv")]
    assert rows[0] == ["gene_id", "subgenome", "chromosome"]
    assert {g: lab for g, lab, _ in rows[1:]} == expected
    assert all(chrom == f"chr0{_order(g)[0] + 1}" for g, _, chrom in rows[1:])
    # classes by hand: exchanged chr03 genes 8-12 are A, swapped locus 3 is B on chr01 and A on chr03
    assert expected["ARH_c3g09"] == "A" and expected["ARH_c1g03"] == "B" and expected["ARH_c3g03"] == "A"
    assert "ARH_c2g05" not in expected and "ARH_c2g08" not in expected   # auto, no ARI in the tree
    for label in ("A", "B"):
        fasta = read_fasta(str(out / f"split_subgenome_{label}.fasta"))
        assert set(fasta) == {g for g, lab in expected.items() if lab == label}
    summary = dict(line.strip().split("=") for line in open(out / "split_summary.txt"))
    n_a = sum(lab == "A" for lab in expected.values())
    assert summary == {"input_fasta_total": "81", "assigned_total": str(len(expected)),
                       "skipped_unassigned": str(81 - len(expected)),
                       "subgenome_A": str(n_a), "subgenome_B": str(len(expected) - n_a), "subgenome_unknown": "0"}
    # the table carries the same labels, and 'unknown' for the conflicting gene
    table = {r["ARH_gene"]: r["ARH_subgenome"] for r in _table(out / "haplofinder_output.tsv")}
    assert table["ARH_c1g01"] == "unknown"
    for gene, label in table.items():
        if gene != "ARH_c1g01":
            assert label == expected.get(gene, ".")


@pytest.mark.parametrize("extra, message", [
    (("--hyb_sps", "ARH"), "--hyb_sps and --parental_sps together"),
    (("--input_fasta", "x.fa"), "--input_fasta requires both"),
    (("--gd_support", "101"), "--gd_support"),
])
def test_option_errors(sim, monkeypatch, capsys, extra, message):
    d, _ = sim
    assert _haplo(monkeypatch, d, "out", *extra) == 2
    assert message in capsys.readouterr().err
    assert not (d / "out" / "haplofinder_output.tsv").exists()


# ---------------------------------------------------------------- zoom mode (API)

def test_zoom_mode_draws_only_the_chromosome_pair(sim, monkeypatch):
    d, _ = sim
    dots, _ = _spy_dots(monkeypatch)
    pairs, sources, _ = hf.process_gd_result(str(d / "gf.txt"), str(d / "gene2sps.imap"), str(d / "sptree.nwk"),
                                             "ARD", "ARH", 50, 50)
    hf.generate_dotplot(str(d / "ARD.gff"), str(d / "ARH.gff"), str(d / "ARD.lens"), str(d / "ARH.lens"), pairs,
                        "ARD", "ARH", "zoom", size=0.001, min_pairs=5, min_shared_pairs=3,
                        pair_source_dict=sources, output_dir=str(d), chr_pair="chr01,chr03")
    assert len(dots) == 20
    # zoomed axes: one chromosome of 20 genes each
    step = 0.92 / 20
    assert {round(x, 6) for x, _, _, _ in dots} == {round(0.05 + i * step, 6) for i in range(1, 21)}
    png_shape(d / "zoom_dotplot.png")


# Fixed 2026-12-12 (was a strict xfail; API only): the zoom-mode zone rectangle was placed at the raw gene
# offsets (x from species A, y from species B), not at the dot coordinates (0.05 + offset_B, 0.95 - offset_A).
def test_zoom_mode_rectangle_encloses_the_zone_dots(sim, monkeypatch):
    d, _ = sim
    rects = []
    original_save = hf.plt.savefig

    def savefig(name, *args, **kwargs):
        if str(name).endswith(".png"):
            for ax in hf.plt.gcf().axes:
                for patch in ax.patches:
                    if isinstance(patch, hf.mpatches.Rectangle):
                        x, y = patch.get_xy()
                        rects.append((x, y, x + patch.get_width(), y + patch.get_height()))
        return original_save(name, *args, **kwargs)

    monkeypatch.setattr(hf.plt, "savefig", savefig)
    pairs, sources, _ = hf.process_gd_result(str(d / "gf.txt"), str(d / "gene2sps.imap"), str(d / "sptree.nwk"),
                                             "ARD", "ARH", 50, 50)
    hf.generate_dotplot(str(d / "ARD.gff"), str(d / "ARH.gff"), str(d / "ARD.lens"), str(d / "ARH.lens"), pairs,
                        "ARD", "ARH", "zoom", size=0.001, min_pairs=5, min_shared_pairs=3,
                        pair_source_dict=sources, output_dir=str(d), chr_pair="chr01,chr03")
    (rect,) = rects
    # the rectangle should be the bounding box of the zone's dots
    step = 0.92 / 20
    zone = [r for r in _table(d / "haplofinder_output.tsv") if r["Gene_conversion_zone"] != "."]
    xs = [0.05 + _order(r["ARH_gene"])[1] * step for r in zone]
    ys = [0.95 - _order(r["ARD_gene"])[1] * step for r in zone]
    assert rect == pytest.approx((min(xs), min(ys), max(xs), max(ys)))


def test_zoom_mode_rectangle_matches_the_drawn_zone_dots_and_the_table_is_unchanged(sim, monkeypatch):
    """The rectangle is the bounding box of the zone's drawn dot centres; zoom does not change the table."""
    d, _ = sim
    dots, _ = _spy_dots(monkeypatch)
    rects = []
    original_add_patch = hf.plt.Axes.add_patch

    def add_patch(ax, patch):
        if isinstance(patch, hf.mpatches.Rectangle):
            x, y = patch.get_xy()
            rects.append((x, y, x + patch.get_width(), y + patch.get_height(), patch.get_edgecolor()))
        return original_add_patch(ax, patch)

    monkeypatch.setattr(hf.plt.Axes, "add_patch", add_patch)
    pairs, sources, _ = hf.process_gd_result(str(d / "gf.txt"), str(d / "gene2sps.imap"), str(d / "sptree.nwk"),
                                             "ARD", "ARH", 50, 50)
    kwargs = dict(size=0.001, min_pairs=5, min_shared_pairs=3, pair_source_dict=sources)
    (d / "zoom").mkdir()
    (d / "full").mkdir()
    hf.generate_dotplot(str(d / "ARD.gff"), str(d / "ARH.gff"), str(d / "ARD.lens"), str(d / "ARH.lens"), pairs,
                        "ARD", "ARH", "zoom", output_dir=str(d / "zoom"), chr_pair="chr01,chr03", **kwargs)
    zone_dots = []
    zone = {(r["ARD_gene"], r["ARH_gene"]) for r in _table(d / "zoom" / "haplofinder_output.tsv")
            if r["Gene_conversion_zone"] != "."}
    step = 0.92 / 20
    for a, b in zone:
        centre = (round(0.05 + _order(b)[1] * step, 9), round(0.95 - _order(a)[1] * step, 9))
        assert centre in {(x, y) for x, y, _, _ in dots}   # every zone pair is drawn at this centre
        zone_dots.append(centre)
    (rect,) = rects
    xs, ys = [x for x, _ in zone_dots], [y for _, y in zone_dots]
    assert rect[:4] == pytest.approx((min(xs), min(ys), max(xs), max(ys)))
    assert all(0.05 <= v <= 0.97 for v in rect[:4])
    # zoom is display only: the table equals the one written without zoom
    hf.generate_dotplot(str(d / "ARD.gff"), str(d / "ARH.gff"), str(d / "ARD.lens"), str(d / "ARH.lens"), pairs,
                        "ARD", "ARH", "full", output_dir=str(d / "full"), **kwargs)
    assert (d / "zoom" / "haplofinder_output.tsv").read_bytes() == (d / "full" / "haplofinder_output.tsv").read_bytes()


# ---------------------------------------------------------------- helpers by hand

def test_chromosome_numbers_and_mode():
    assert [_normalize_chr_num(c) for c in ("chr01", "Chr1", "1A", "A01", "LG12", "scaffold_3", "chrX")] == [
        1, 1, 1, 1, 12, 3, None]
    lens2 = [[f"chr{i:02d}", 1] for i in range(1, 11)]
    assert _detect_mode(lens2[:5], lens2) == ("intra", 5)
    assert _detect_mode(lens2[:5], lens2[:6]) == ("inter", 5)
    assert _detect_mode([["chrX", 1]], lens2) == ("inter", 10)
    assert [get_chromosome_subgenome(c, 5) for c in ("chr03", "chr08", "chr11", "chrX")] == ["A", "B", None, None]


@pytest.mark.parametrize("chr_a, chr_b, color, mode, expected", [
    ("chr01", "chr01", "blue", "intra", "B_to_A"),
    ("chr01", "chr01", "red", "intra", "."),
    ("chr01", "chr11", "red", "intra", "A_to_B"),
    ("chr01", "chr11", "blue", "intra", "."),
    ("chr12", "chr12", "blue", "intra", "."),     # donor chromosome outside 1..10
    ("chr01", "chr05", "red", "inter", "A_to_B"),
    ("chr01", "chr05", "blue", "inter", "."),
    ("chrX", "chr01", "red", "inter", "."),
])
def test_exchange_direction_by_chromosome_numbers(chr_a, chr_b, color, mode, expected):
    assert calculate_he_direction(chr_a, chr_b, color, mode=mode, chrs_per_subgenome=10) == expected


def test_pairs_and_chromosome_pair_support():
    pairs = read_haplofinder_pairs(["a1\tb1\tred\n", "a2\tb2\tblue\t.\n", "short\n"])
    assert pairs == {"a1:b1": "red", "b1:a1": "red", "a2:b2": "blue", "b2:a2": "blue"}
    gff1 = {"a1": ["c1", "10"], "a2": ["c1", "20"], "a3": ["c2", "5"]}
    gff2 = {"b1": ["d1", "1"], "b2": ["d1", "2"], "b3": ["d2", "3"]}
    gd = {"a1:b1": "red", "a2:b2": "blue", "a3:b3": "red", "a3:zz": "red"}
    assert infer_homolog_pairs_from_collinearity(gd, gff1, gff2, [["c1", 1], ["c2", 1]], [["d1", 1], ["d2", 1]],
                                                 min_shared_pairs=2) == [("c1", "d1")]
    assert infer_homolog_pairs_from_collinearity(gd, gff1, gff2, [["c1", 1]], [["d1", 1]], min_shared_pairs=3) == []
    blocks = [{"chr_a": "c1", "chr_b": "d1"}]
    assert find_gene_pair_info(blocks, gd, gff1, gff2, "x") == [
        ("a1", "b1", "red", "c1", 10, "d1", 1), ("a2", "b2", "blue", "c1", 20, "d1", 2)]


def test_colours_by_alignment_score():
    alignments = {"aln1": [("a", "x"), ("b", "y")], "aln2": [("a", "z")]}
    assert assign_colors_by_alignment(alignments, {"aln1": 5.0, "aln2": 9.0}) == [
        "a\tx\tblue", "a\tz\tred", "b\ty\tred"]


def test_homolog_pair_map(tmp_path):
    path = tmp_path / "map.tsv"
    path.write_text("# comment\nchr_a\tchr_b\nA01\tB01\nA02 B12\n\n")
    assert read_homolog_pair_map(str(path)) == [("A01", "B01"), ("A02", "B12")]
    assert read_homolog_pair_map(str(path), [["A01", 1], ["A02", 1]], [["B01", 1], ["B12", 1]]) == [
        ("A01", "B01"), ("A02", "B12")]
    with pytest.raises(ValueError, match="not present in donor lens"):
        read_homolog_pair_map(str(path), [["A01", 1]], None)
    with pytest.raises(ValueError, match="not present in target lens"):
        read_homolog_pair_map(str(path), None, [["B01", 1]])
    (tmp_path / "bad.tsv").write_text("A01\n")
    with pytest.raises(ValueError, match="Invalid chromosome-pair line 1"):
        read_homolog_pair_map(str(tmp_path / "bad.tsv"))
    (tmp_path / "empty.tsv").write_text("# nothing\n")
    with pytest.raises(ValueError, match="No chromosome pairs"):
        read_homolog_pair_map(str(tmp_path / "empty.tsv"))


# Fixed 2026-12-12 (was a strict xfail; API only): a pair line 'chr1<TAB>chr2' was taken for a header and dropped.
def test_homolog_pair_map_keeps_a_chr1_chr2_pair(tmp_path):
    path = tmp_path / "map.tsv"
    path.write_text("chr1\tchr2\nchr3\tchr4\n")
    assert read_homolog_pair_map(str(path)) == [("chr1", "chr2"), ("chr3", "chr4")]


def test_homolog_pair_map_header_rule(tmp_path):
    path = tmp_path / "map.tsv"
    # a header is recognised only on the first non-comment line, and only with a known header text
    path.write_text("# comment\nChrom_A\tChrom_B\nA01\tB01\n")
    assert read_homolog_pair_map(str(path)) == [("A01", "B01")]
    path.write_text("A01\tB01\nchr_a\tchr_b\n")       # not first: a pair (and not in the lens -> error)
    assert read_homolog_pair_map(str(path)) == [("A01", "B01"), ("chr_a", "chr_b")]
    with pytest.raises(ValueError, match="chr_a .*not present in donor lens"):
        read_homolog_pair_map(str(path), [["A01", 1]], [["B01", 1]])
    for first in ("chr1\tchr2", "chrom1\tchrom2", "chrA\tchrB"):
        path.write_text(first + "\n")
        assert read_homolog_pair_map(str(path)) == [tuple(first.split("\t"))]
    # header-like names that are real chromosomes of the lens lists are data
    path.write_text("chr_a\tchr_b\n")
    assert read_homolog_pair_map(str(path), [["chr_a", 1]], [["chr_b", 1]]) == [("chr_a", "chr_b")]


def test_hybrid_subgenome_by_nearest_parent():
    from ete3 import Tree
    t = Tree("(((Pa_1,Hy_1),(Pb_1,Hy_2)),((Pa_2,Pb_2),Hy_3));")
    assert assign_hybrid_subgenome(t, "Hy", ["Pa", "Pb"]) == {"Hy_1": "A", "Hy_2": "B", "Hy_3": "unknown"}


def test_split_from_the_table_when_no_assignments_are_given(tmp_path):
    (tmp_path / "t.tsv").write_text(
        "# HaploFinder unified output\n# Columns:\nARD_gene\tARH_gene\tx\tARH_subgenome\n"
        "a1\th1\t.\tA\na2\th2\t.\tB\na3\th3\t.\tunknown\na4\th4\t.\t.\n")
    (tmp_path / "h.gff").write_text("chr01\th1\t1\t2\t+\t1\nchr03\th2\t1\t2\t+\t1\n")
    write_fasta({f"h{i}": "AC" for i in range(1, 6)}, str(tmp_path / "h.fa"))
    split_sequences(str(tmp_path / "h.fa"), str(tmp_path / "t.tsv"), str(tmp_path / "h.gff"), str(tmp_path / "o"))
    rows = (tmp_path / "o" / "split_assignment.tsv").read_text().splitlines()
    assert rows == ["gene_id\tsubgenome\tchromosome", "h1\tA\tchr01", "h2\tB\tchr03"]
    assert set(read_fasta(str(tmp_path / "o" / "split_subgenome_A.fasta"))) == {"h1"}
    assert os.path.getsize(tmp_path / "o" / "split_subgenome_unknown.fasta") == 0


def test_label_rule_is_stated_as_sorted_names_in_help_and_readme():
    """A/B labels follow the sorted parental names (see the parametrized split test); the texts must say so."""
    import argparse

    from phylotracer.Phylo_Tracer import _parser

    sub = next(a for a in _parser._actions if isinstance(a, argparse._SubParsersAction)).choices["HaploFinder"]
    help_text = next(a.help for a in sub._actions if "--parental_sps" in a.option_strings)
    assert "sorted as text, not the order given" in help_text
    readme = open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "README.md")).read()
    assert "not the order in which they are given in `--parental_sps`" in readme
    assert "the first parental species maps to" not in readme
