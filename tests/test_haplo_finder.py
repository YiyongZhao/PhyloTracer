"""
Tests for phylotracer.HaploFinder module.
"""

import os
import sys
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from phylotracer.input_checks import InputError
from phylotracer.HaploFinder import (
    confident_projection_pairs,
    find_conversion_zones_with_ids_to_file,
    infer_projection_color_map,
    read_gff,
    read_lens,
    split_sequences,
)


def _projection_fixture(donor_chrs, target_chrs, pair_counts, background_genes=100):
    """Build compact chromosome projection data with fixed chromosome sizes."""
    dict_gff1 = {}
    dict_gff2 = {}
    for chromosome in donor_chrs:
        for idx in range(background_genes):
            dict_gff1[f"a_{chromosome}_{idx}"] = [
                chromosome, str(idx + 1), str(idx + 1), "+", ".",
            ]
    for chromosome in target_chrs:
        for idx in range(background_genes):
            dict_gff2[f"b_{chromosome}_{idx}"] = [
                chromosome, str(idx + 1), str(idx + 1), "+", ".",
            ]

    raw_colors = {}
    for (chr_a, chr_b), count in pair_counts.items():
        for idx in range(count):
            raw_colors[f"a_{chr_a}_{idx}:b_{chr_b}_{idx}"] = (
                "red" if idx % 2 == 0 else "blue"
            )
    lens_a = [[chromosome, str(background_genes)] for chromosome in donor_chrs]
    lens_b = [[chromosome, str(background_genes)] for chromosome in target_chrs]
    return raw_colors, dict_gff1, dict_gff2, lens_a, lens_b


# =============================================
# read_gff tests
# =============================================

class TestReadGff:
    def test_reads_valid_gff(self, tmp_path):
        content = (
            "chr1\tgene1\t100\t200\t+\t1\n"
            "chr2\tgene2\t300\t400\t-\t1\n"
        )
        fpath = tmp_path / "test.gff"
        fpath.write_text(content)
        data, data_dict = read_gff(str(fpath))
        assert len(data) == 2
        assert "gene1" in data_dict
        assert "gene2" in data_dict

    def test_gff_data_list_structure(self, tmp_path):
        content = "chr1\tgene1\t100\t200\t+\t1\n"
        fpath = tmp_path / "test.gff"
        fpath.write_text(content)
        data, _ = read_gff(str(fpath))
        assert data[0][0] == "chr1"
        assert data[0][1] == "gene1"

    def test_gff_dict_values(self, tmp_path):
        content = "chr1\tgene1\t100\t200\t+\t1\n"
        fpath = tmp_path / "test.gff"
        fpath.write_text(content)
        _, data_dict = read_gff(str(fpath))
        assert data_dict["gene1"] == ["chr1", "100", "200", "+", "1"]

    def test_empty_gff(self, tmp_path):
        fpath = tmp_path / "empty.gff"
        fpath.write_text("# no genes\n")
        with pytest.raises(InputError, match="lists no genes"):
            read_gff(str(fpath))

    def test_multiple_genes_same_chr(self, tmp_path):
        content = (
            "chr1\tgeneA\t100\t200\t+\t1\n"
            "chr1\tgeneB\t300\t400\t+\t2\n"
            "chr1\tgeneC\t500\t600\t-\t3\n"
        )
        fpath = tmp_path / "test.gff"
        fpath.write_text(content)
        data, data_dict = read_gff(str(fpath))
        assert len(data) == 3
        assert len(data_dict) == 3

    def test_file_not_found(self):
        with pytest.raises(FileNotFoundError):
            read_gff("/nonexistent/file.gff")


    @pytest.mark.parametrize("line, message", [
        ("chr1\tgene1\t100\t200\t+\n", "expected six non-empty tab-separated columns"),
        ("chr1\tgene1\t\t200\t+\t1\n", "expected six non-empty tab-separated columns"),
        ("chr1\t.\tgene\t100\t200\t.\t+\t.\tID=g1\n", "start and end (columns 3 and 4) must be integers"),
        ("chr1\tgene1\t100\t2e2\t+\t1\n", "must be integers"),
        ("chr1\tgene1\t100\t200\t+\tattr\n", "the gene order (column 6) must be a number"),
        ("chr2\tgeneA\t100\t200\t+\t1\n", "gene 'geneA' has other positions on line 1 and on line 2"),
    ])
    def test_malformed_line_names_file_and_line(self, tmp_path, line, message):
        """Before: short rows were skipped with a warning, other rows read as they came (last gene wins)."""
        fpath = tmp_path / "a.gff"
        fpath.write_text("chr1\tgeneA\t100\t200\t+\t1\n" + line)
        with pytest.raises(InputError) as info:
            read_gff(str(fpath), "--species_a_gff")
        assert message in str(info.value) and f"--species_a_gff: {fpath}" in str(info.value)
        if "other positions" not in message:
            assert ", line 2:" in str(info.value)

    def test_repeated_identical_line_is_accepted(self, tmp_path):
        fpath = tmp_path / "a.gff"
        fpath.write_text("chr1\tgeneA\t100\t200\t+\t1\t\n" * 2)
        data, data_dict = read_gff(str(fpath))
        assert len(data) == 2 and data_dict == {"geneA": ["chr1", "100", "200", "+", "1"]}


# =============================================
# read_lens tests
# =============================================

class TestReadLens:
    def test_reads_valid_lens(self, tmp_path):
        content = "chr1\t1000\nchr2\t2000\nchr3\t3000\n"
        fpath = tmp_path / "test.lens"
        fpath.write_text(content)
        data = read_lens(str(fpath))
        assert len(data) == 3
        assert data[0] == ["chr1", "1000"]
        assert data[1] == ["chr2", "2000"]

    def test_lens_with_chr_filter(self, tmp_path):
        lens_content = "chr1\t1000\nchr2\t2000\nchr3\t3000\n"
        fpath = tmp_path / "test.lens"
        fpath.write_text(lens_content)

        chrs_content = "chr1\nchr3\n"
        chrs_path = tmp_path / "chrs.txt"
        chrs_path.write_text(chrs_content)

        data = read_lens(str(fpath), chrs=str(chrs_path))
        assert len(data) == 2
        chr_names = [d[0] for d in data]
        assert "chr1" in chr_names
        assert "chr3" in chr_names
        assert "chr2" not in chr_names

    def test_lens_no_filter(self, tmp_path):
        content = "chrA\t500\nchrB\t700\n"
        fpath = tmp_path / "test.lens"
        fpath.write_text(content)
        data = read_lens(str(fpath))
        assert len(data) == 2

    def test_lens_all_filtered(self, tmp_path):
        lens_content = "chr1\t1000\nchr2\t2000\n"
        fpath = tmp_path / "test.lens"
        fpath.write_text(lens_content)

        chrs_content = "chrX\n"
        chrs_path = tmp_path / "chrs.txt"
        chrs_path.write_text(chrs_content)

        data = read_lens(str(fpath), chrs=str(chrs_path))
        assert len(data) == 0

    def test_single_chromosome(self, tmp_path):
        content = "chr1\t12345\n"
        fpath = tmp_path / "test.lens"
        fpath.write_text(content)
        data = read_lens(str(fpath))
        assert len(data) == 1
        assert data[0] == ["chr1", "12345"]

    def test_reads_wgdi_three_column_lens_using_gene_count(self, tmp_path):
        content = "Chr01\t56582756\t5037\nChr02\t50202994\t3867\n"
        fpath = tmp_path / "wgdi.lens"
        fpath.write_text(content)
        data = read_lens(str(fpath))
        assert data == [["Chr01", "5037"], ["Chr02", "3867"]]


    @pytest.mark.parametrize("line, message", [
        ("chr2\n", "expected two non-empty tab-separated columns"),
        ("chr2\t\n", "expected two non-empty tab-separated columns"),
        ("chr2\tlong\n", "the length must be a positive number"),
        ("chr2\t0\n", "the length must be a positive number"),
        ("chr2\tnan\n", "the length must be a positive number"),
        ("chr1\t1000\n", "chromosome 'chr1' is listed on line 1 and again on line 2"),
    ])
    def test_malformed_line_names_file_and_line(self, tmp_path, line, message):
        """Before: short rows were skipped with a warning; lengths and repeats were not checked."""
        fpath = tmp_path / "a.lens"
        fpath.write_text("chr1\t1000\n" + line)
        with pytest.raises(InputError) as info:
            read_lens(str(fpath), option="--species_a_lens")
        assert message in str(info.value) and f"--species_a_lens: {fpath}" in str(info.value)

    def test_lens_without_chromosomes_and_empty_chromosome_list(self, tmp_path):
        fpath = tmp_path / "a.lens"
        fpath.write_text("# header only\n")
        with pytest.raises(InputError, match="lists no chromosomes"):
            read_lens(str(fpath))
        fpath.write_text("chr1\t1000\n")
        chrs = tmp_path / "chrs.txt"
        chrs.write_text("\n  \n")
        with pytest.raises(InputError, match="--visual_chr_a: no chromosome listed"):
            read_lens(str(fpath), str(chrs), "--species_a_lens", "--visual_chr_a")
        chrs.write_text("chr1\tchr2\n")
        with pytest.raises(InputError, match="line 1: expected one chromosome per line"):
            read_lens(str(fpath), str(chrs), "--species_a_lens", "--visual_chr_a")


def test_cli_refuses_a_malformed_position_file_before_the_gene_tree_step(tmp_path):
    from _release_helpers import cli, no_traceback
    from _simhaplo import build

    d = tmp_path / "data"
    build(str(d))
    gff = d / "ARD.gff"
    lines = gff.read_text().splitlines(True)
    lines[2] = lines[2].rsplit("\t", 1)[0] + "\n"  # drop the order column of line 3
    gff.write_text("".join(lines))
    p = cli(d, "HaploFinder", "--input_GF_list", "gf.txt", "--input_imap", "gene2sps.imap", "--input_sps_tree",
            "sptree.nwk", "--species_a", "ARD", "--species_b", "ARH", "--species_a_gff", "ARD.gff",
            "--species_b_gff", "ARH.gff", "--species_a_lens", "ARD.lens", "--species_b_lens", "ARH.lens",
            "--output_dir", "out")
    assert p.returncode == 2, p.stderr[-1500:]
    assert no_traceback(p) and "Input error" in p.stderr
    assert f"--species_a_gff: {gff}, line 3: expected six non-empty" in p.stderr
    assert not (d / "out").exists()


class TestProjectionInference:
    def test_brap_global_offset_prevents_local_chr4_flip(self):
        donors = [f"Chr{i}" for i in range(1, 5)]
        targets = [f"Chr{i}" for i in range(1, 9)]
        counts = {}
        for idx in range(1, 5):
            counts[(f"Chr{idx}", f"Chr{idx}")] = 20 if idx < 4 else 10
            counts[(f"Chr{idx}", f"Chr{idx + 4}")] = 10 if idx < 4 else 11
        raw, gff_a, gff_b, lens_a, lens_b = _projection_fixture(
            donors, targets, counts
        )

        interpreted, projection = infer_projection_color_map(
            raw, gff_a, gff_b, lens_a, lens_b, min_shared_pairs=5
        )

        assert projection[("Chr4", "Chr4")] == "primary"
        assert projection[("Chr4", "Chr8")] == "homeologous"
        assert interpreted["a_Chr4_1:b_Chr4_1"] == "red"
        assert interpreted["a_Chr4_1:b_Chr8_1"] == "blue"

    def test_bolr_global_second_offset_wins(self):
        donors = [f"Chr{i}" for i in range(1, 5)]
        targets = [f"Chr{i}" for i in range(1, 9)]
        counts = {}
        for idx in range(1, 5):
            counts[(f"Chr{idx}", f"Chr{idx}")] = 8
            counts[(f"Chr{idx}", f"Chr{idx + 4}")] = 20
        raw, gff_a, gff_b, lens_a, lens_b = _projection_fixture(
            donors, targets, counts
        )

        _, projection = infer_projection_color_map(
            raw, gff_a, gff_b, lens_a, lens_b, min_shared_pairs=5
        )

        assert projection[("Chr2", "Chr2")] == "homeologous"
        assert projection[("Chr2", "Chr6")] == "primary"

    @pytest.mark.parametrize(
        ("donor_suffix", "expected_primary"),
        [("A", "A"), ("D", "D")],
    )
    def test_wheat_diploid_suffix_mapping(self, donor_suffix, expected_primary):
        donors = [f"{idx}{donor_suffix}" for idx in range(1, 4)]
        targets = [f"{idx}{suffix}" for idx in range(1, 4) for suffix in "ABD"]
        counts = {}
        for idx in range(1, 4):
            for suffix in "ABD":
                counts[(f"{idx}{donor_suffix}", f"{idx}{suffix}")] = (
                    20 if suffix == donor_suffix else 8
                )
        raw, gff_a, gff_b, lens_a, lens_b = _projection_fixture(
            donors, targets, counts
        )

        _, projection = infer_projection_color_map(
            raw, gff_a, gff_b, lens_a, lens_b, min_shared_pairs=5
        )

        assert projection[(f"2{donor_suffix}", f"2{expected_primary}")] == "primary"
        other_suffix = "B" if donor_suffix != "B" else "D"
        assert projection[(f"2{donor_suffix}", f"2{other_suffix}")] == "homeologous"

    def test_wheat_ttur_preserves_a_and_b_suffixes(self):
        donors = [f"{idx}{suffix}" for idx in range(1, 3) for suffix in "AB"]
        targets = [f"{idx}{suffix}" for idx in range(1, 3) for suffix in "ABD"]
        counts = {}
        for idx in range(1, 3):
            for donor_suffix in "AB":
                for target_suffix in "ABD":
                    counts[(f"{idx}{donor_suffix}", f"{idx}{target_suffix}")] = (
                        20 if donor_suffix == target_suffix else 7
                    )
        raw, gff_a, gff_b, lens_a, lens_b = _projection_fixture(
            donors, targets, counts
        )

        _, projection = infer_projection_color_map(
            raw, gff_a, gff_b, lens_a, lens_b, min_shared_pairs=5
        )

        assert projection[("1A", "1A")] == "primary"
        assert projection[("1B", "1B")] == "primary"
        assert projection[("1A", "1D")] == "homeologous"
        assert projection[("1B", "1D")] == "homeologous"

    def test_close_offset_scores_are_ambiguous_and_keep_raw_color(self):
        donors = ["Chr1", "Chr2"]
        targets = ["Chr1", "Chr2", "Chr3", "Chr4"]
        counts = {
            ("Chr1", "Chr1"): 10, ("Chr2", "Chr2"): 10,
            ("Chr1", "Chr3"): 10, ("Chr2", "Chr4"): 10,
        }
        raw, gff_a, gff_b, lens_a, lens_b = _projection_fixture(
            donors, targets, counts
        )

        interpreted, projection = infer_projection_color_map(
            raw, gff_a, gff_b, lens_a, lens_b, min_shared_pairs=5
        )

        assert set(projection.values()) == {"ambiguous"}
        pair = "a_Chr1_1:b_Chr1_1"
        assert interpreted[pair] == raw[pair]
        assert confident_projection_pairs(projection) == []

    def test_one_to_many_pairs_do_not_overturn_unique_anchor_support(self):
        donors = ["Chr1", "Chr2"]
        targets = ["Chr1", "Chr2", "Chr3", "Chr4"]
        counts = {
            ("Chr1", "Chr1"): 20, ("Chr2", "Chr2"): 20,
            ("Chr1", "Chr3"): 8, ("Chr2", "Chr4"): 8,
        }
        raw, gff_a, gff_b, lens_a, lens_b = _projection_fixture(
            donors, targets, counts
        )
        for idx in range(20, 80):
            raw[f"a_Chr1_0:b_Chr3_{idx}"] = "blue"

        _, projection = infer_projection_color_map(
            raw, gff_a, gff_b, lens_a, lens_b, min_shared_pairs=5
        )

        assert projection[("Chr1", "Chr1")] == "primary"
        assert projection[("Chr1", "Chr3")] == "homeologous"

    def test_unstructured_and_missing_chromosomes_do_not_crash(self):
        raw, gff_a, gff_b, lens_a, lens_b = _projection_fixture(
            ["linkage_alpha", "linkage_beta"],
            ["group_x", "group_y", "group_unused"],
            {
                ("linkage_alpha", "group_x"): 20,
                ("linkage_beta", "group_y"): 20,
            },
        )
        raw["missing_donor:missing_target"] = "red"

        interpreted, projection = infer_projection_color_map(
            raw, gff_a, gff_b, lens_a, lens_b, min_shared_pairs=5
        )

        assert projection[("linkage_alpha", "group_x")] == "primary"
        assert projection[("linkage_beta", "group_y")] == "primary"
        assert interpreted["missing_donor:missing_target"] == "red"


class TestConversionZoneIndexing:
    def test_interleaved_chromosome_pairs_do_not_cross_contaminate_zones(self):
        data = []
        gff_a = {}
        gff_b = {}
        colors = ["red", "blue", "blue", "blue", "red"]
        for idx, color in enumerate(colors):
            for target_chr in ("Chr1", "Chr2"):
                gene_a = f"a_{target_chr}_{idx}"
                gene_b = f"b_{target_chr}_{idx}"
                data.append((gene_a, gene_b, color))
                gff_a[gene_a] = ["Chr1", str(idx + 1), str(idx + 1), "+", "."]
                gff_b[gene_b] = [target_chr, str(idx + 1), str(idx + 1), "+", "."]

        records = find_conversion_zones_with_ids_to_file(
            data, gff_a, gff_b, mode="intra", chrs_per_subgenome=10, min_run=3
        )

        by_zone = {}
        for record in records:
            by_zone.setdefault(record["zone_id"], []).append(record)
        assert len(by_zone) == 2
        assert all(len(zone_records) == 5 for zone_records in by_zone.values())
        for zone_records in by_zone.values():
            chromosome_pairs = {
                (record["contig1"], record["contig2"])
                for record in zone_records
            }
            assert len(chromosome_pairs) == 1


class TestSequenceSplitting:
    def test_complete_in_memory_assignments_are_not_limited_to_pair_tsv(self, tmp_path):
        fasta = tmp_path / "hybrid.fasta"
        fasta.write_text(">gene_a\nAAAA\n>gene_b\nCCCC\n>gene_c\nGGGG\n")
        gff = tmp_path / "hybrid.gff"
        gff.write_text(
            "Chr1\tgene_a\t1\t4\t+\t1\n"
            "Chr2\tgene_b\t1\t4\t+\t1\n"
            "Chr3\tgene_c\t1\t4\t+\t1\n"
        )

        split_sequences(
            str(fasta), str(tmp_path / "not_needed.tsv"), str(gff), str(tmp_path),
            subgenome_assignments={"gene_a": "A", "gene_b": "B", "gene_c": "unknown"},
        )

        summary = (tmp_path / "split_summary.txt").read_text()
        assert "assigned_total=2" in summary
        assert "skipped_unassigned=1" in summary
        assert ">gene_a" in (tmp_path / "split_subgenome_A.fasta").read_text()
        assert ">gene_b" in (tmp_path / "split_subgenome_B.fasta").read_text()


@pytest.mark.parametrize("extra, named", [
    (("--hyb_sps", "POL", "--parental_sps", "PA PX"), "--parental_sps PX"),
    (("--hyb_sps", "PY", "--parental_sps", "PA PB"), "--hyb_sps PY"),
])
def test_unknown_parental_or_hybrid_species_is_input_error(tmp_path, extra, named):
    """Unknown parental or hybrid species is input error."""
    from _release_helpers import cli, no_traceback

    (tmp_path / "t.nwk").write_text("(((POL_g1,PA_g1),(POL_g2,PB_g1)),OUT_g1);\n")
    (tmp_path / "gf.txt").write_text(f"T0\t{tmp_path / 't.nwk'}\n")
    (tmp_path / "imap.txt").write_text("".join(f"{g}\t{g.split('_')[0]}\n" for g in
                                               ("POL_g1", "POL_g2", "PA_g1", "PB_g1", "OUT_g1")))
    (tmp_path / "sp.nwk").write_text("(((POL,PB),PA),OUT);\n")
    for sp, rows in (("PA", ["Chr1\tPA_g1\t1\t100\t+\t1"]),
                     ("POL", ["chr1\tPOL_g1\t1\t100\t+\t1", "chr2\tPOL_g2\t1\t100\t+\t1"])):
        (tmp_path / f"{sp}.gff").write_text("\n".join(rows) + "\n")
        (tmp_path / f"{sp}.lens").write_text("".join(f"{r.split()[0]}\t1\n" for r in rows))
    p = cli(tmp_path, "HaploFinder", "--input_GF_list", "gf.txt", "--input_imap", "imap.txt",
            "--input_sps_tree", "sp.nwk", "--species_a", "PA", "--species_b", "POL", "--species_a_gff", "PA.gff",
            "--species_b_gff", "POL.gff", "--species_a_lens", "PA.lens", "--species_b_lens", "POL.lens",
            *extra, "--output_dir", "out")
    assert p.returncode == 2, (p.returncode, p.stderr[-800:])
    assert no_traceback(p) and "species not in --input_imap" in p.stderr and named in p.stderr
    assert not (tmp_path / "out").exists()


def test_projection_rejects_predominantly_blue_primary_pairs():
    """Putative primary chromosome pairs with <25% red anchors must remain ambiguous."""
    donors = ["Chr1", "Chr2"]
    targets = ["Chr1", "Chr2", "Chr3", "Chr4"]
    raw, gff_a, gff_b, lens_a, lens_b = {}, {}, {}, [[c, "200"] for c in donors], [[c, "200"] for c in targets]
    # Primary offset has 10% red / 90% blue; secondary offset has 5% red / 95% blue
    # (score ratio 2.0 >= 1.15, but red fraction is only 10% < 25%).
    k = 0
    for ca, cb_p, cb_h in (("Chr1", "Chr1", "Chr3"), ("Chr2", "Chr2", "Chr4")):
        for i in range(100):
            k += 1
            ga, gb = f"a{k}", f"bp{k}"
            gff_a[ga], gff_b[gb] = [ca, str(i + 1), str(i + 1), "+", str(i + 1)], [cb_p, str(i + 1), str(i + 1), "+", str(i + 1)]
            raw[f"{ga}:{gb}"] = "red" if i < 10 else "blue"
            gb2 = f"bh{k}"
            gff_b[gb2] = [cb_h, str(i + 1), str(i + 1), "+", str(i + 1)]
            raw[f"{ga}:{gb2}"] = "red" if i < 5 else "blue"
    interpreted, projection = infer_projection_color_map(raw, gff_a, gff_b, lens_a, lens_b, min_shared_pairs=5)
    assert set(projection.values()) == {"ambiguous"}
    assert interpreted == raw

def test_projection_rejects_when_homeologous_subgenome_is_also_predominantly_red():
    """Outgroup comparison where both subgenomes are ~75% red (differing only in retention count)
    must remain ambiguous rather than forcing a primary/homeologous split."""
    donors = ["Chr1", "Chr2"]
    targets = ["Chr1", "Chr2", "Chr3", "Chr4"]
    raw, gff_a, gff_b, lens_a, lens_b = {}, {}, {}, [[c, "200"] for c in donors], [[c, "200"] for c in targets]
    k = 0
    for ca, cb_p, cb_h in (("Chr1", "Chr1", "Chr3"), ("Chr2", "Chr2", "Chr4")):
        # Primary has 100 pairs (75% red); homeologous has 60 pairs (75% red).
        # Red-count score ratio is 100/60 = 1.67 >= 1.15, yet both subgenomes are equally red.
        for i in range(100):
            k += 1
            ga, gb = f"a{k}", f"bp{k}"
            gff_a[ga], gff_b[gb] = [ca, str(i + 1), str(i + 1), "+", str(i + 1)], [cb_p, str(i + 1), str(i + 1), "+", str(i + 1)]
            raw[f"{ga}:{gb}"] = "red" if i < 75 else "blue"
        for i in range(60):
            k += 1
            ga, gb = f"ah{k}", f"bh{k}"
            gff_a[ga], gff_b[gb] = [ca, str(i + 1), str(i + 1), "+", str(i + 1)], [cb_h, str(i + 1), str(i + 1), "+", str(i + 1)]
            raw[f"{ga}:{gb}"] = "red" if i < 45 else "blue"
    interpreted, projection = infer_projection_color_map(raw, gff_a, gff_b, lens_a, lens_b, min_shared_pairs=5)
    assert set(projection.values()) == {"ambiguous"}
    assert interpreted == raw
