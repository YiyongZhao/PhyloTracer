"""
Tests for phylotracer.Ortho_Retriever module.
"""

import io
from itertools import combinations
import os
import sys
import textwrap
import tempfile
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

try:
    from ete3 import Tree
    HAS_ETE3 = True
except ImportError:
    HAS_ETE3 = False

from phylotracer.input_checks import InputError
from phylotracer.Ortho_Retriever import (
    rename_len_dic,
    count_sps_num,
    rm_dup,
    split_offcut_ev_seqs,
    parse_synteny_blocks,
    SyntenySource,
    filter_trees_by_synteny,
    choose_strict_single_copy_outgroup_genes,
    split_main,
)

EXAMPLE_DIR = os.path.join(os.path.dirname(__file__), "..", "example_data", "14_Ortho_Retriever")
EXAMPLE_DIR = os.path.abspath(EXAMPLE_DIR)


# =============================================
# rename_len_dic
# =============================================

class TestRenameLenDic:
    def test_basic_rename(self):
        len_dic = {"geneA": 100, "geneB": 200, "geneC": 300}
        mapping = {"geneA": "sps_A", "geneB": "sps_B"}
        result = rename_len_dic(len_dic, mapping)
        assert result == {"sps_A": 100, "sps_B": 200}

    def test_no_overlap(self):
        result = rename_len_dic({"geneX": 50}, {"geneY": "sps_Y"})
        assert result == {}

    def test_empty_inputs(self):
        assert rename_len_dic({}, {}) == {}

    def test_full_overlap(self):
        len_dic = {"g1": 10, "g2": 20}
        mapping = {"g1": "r1", "g2": "r2"}
        result = rename_len_dic(len_dic, mapping)
        assert result == {"r1": 10, "r2": 20}


# =============================================
# count_sps_num
# =============================================

class TestCountSpsNum:
    def test_single_species(self):
        assert count_sps_num({"AAA_001", "AAA_002", "AAA_003"}) == 1

    def test_two_species(self):
        assert count_sps_num({"AAA_001", "BBB_001"}) == 2

    def test_empty(self):
        assert count_sps_num(set()) == 0

    def test_three_species(self):
        genes = {"AAA_001", "BBB_001", "CCC_001", "AAA_002"}
        assert count_sps_num(genes) == 3


# =============================================
# rm_dup
# =============================================

class TestRmDup:
    def test_no_subsets(self):
        a = {"g1", "g2"}
        b = {"g3", "g4"}
        result = rm_dup([a, b])
        assert len(result) == 2

    def test_proper_subset_removed(self):
        large = {"g1", "g2", "g3"}
        small = {"g1", "g2"}
        result = rm_dup([large, small])
        assert small not in result
        assert large in result

    def test_equal_sets_both_kept(self):
        a = {"g1", "g2"}
        b = {"g1", "g2"}
        result = rm_dup([a, b])
        assert len(result) == 2

    def test_empty_list(self):
        assert rm_dup([]) == []


# =============================================
# split_offcut_ev_seqs
# =============================================

class TestSplitOffcutEvSeqs:
    def test_ortholog_set(self):
        # 2 species, 2 genes — one gene per species → ortholog
        ortho = {"AAA_001", "BBB_001"}
        othologs_L, paralogs_L = split_offcut_ev_seqs([ortho])
        assert ortho in othologs_L
        assert paralogs_L == []

    def test_paralog_set(self):
        # 2 species, 3 genes → paralog
        para = {"AAA_001", "AAA_002", "BBB_001"}
        othologs_L, paralogs_L = split_offcut_ev_seqs([para])
        assert para in paralogs_L
        assert othologs_L == []

    def test_single_species_excluded(self):
        # only 1 species — should not appear in either list
        single = {"AAA_001", "AAA_002"}
        othologs_L, paralogs_L = split_offcut_ev_seqs([single])
        assert othologs_L == []
        assert paralogs_L == []

    def test_mixed(self):
        ortho = {"AAA_001", "BBB_001"}
        para = {"AAA_001", "AAA_002", "BBB_001"}
        othologs_L, paralogs_L = split_offcut_ev_seqs([ortho, para])
        assert ortho in othologs_L
        assert para in paralogs_L


# =============================================
# parse_synteny_blocks
# =============================================

class TestParseSyntenyBlocks:
    def _write_tmp(self, content):
        f = tempfile.NamedTemporaryFile(mode="w", suffix=".txt", delete=False, encoding="utf-8")
        f.write(textwrap.dedent(content))
        f.flush()
        f.close()
        return f.name

    def test_basic_two_column(self):
        path = self._write_tmp("""\
            # block header
            geneA\tgeneB
            geneC\tgeneD
        """)
        result = parse_synteny_blocks(path)
        os.unlink(path)
        assert result["geneA"] == {"geneB": 1.0}
        assert result["geneB"] == {"geneA": 1.0}

    def test_wgdi_style(self):
        # gene1  order  gene2  order  strand
        path = self._write_tmp("""\
            # Alignment\t1:
            geneA\t1\tgeneB\t2\t1
        """)
        result = parse_synteny_blocks(path)
        os.unlink(path)
        assert result["geneA"] == {"geneB": 1.0}
        assert result["geneB"] == {"geneA": 1.0}

    def test_empty_file(self):
        path = self._write_tmp("")
        result = parse_synteny_blocks(path)
        os.unlink(path)
        assert result == {}

    def test_multiple_blocks(self):
        path = self._write_tmp("""\
            # block1
            g1\tg2
            # block2
            g3\tg4
        """)
        result = parse_synteny_blocks(path)
        os.unlink(path)
        assert result["g1"] == {"g2": 1.0}
        assert result["g3"] == {"g4": 1.0}

    def test_gene_in_multiple_blocks(self):
        path = self._write_tmp("""\
            # block1
            shared\tg2
            # block2
            shared\tg3
        """)
        result = parse_synteny_blocks(path)
        os.unlink(path)
        assert result["shared"] == {"g2": 1.0, "g3": 1.0}

    def test_three_column_anchors_and_reversed_duplicates(self):
        path = self._write_tmp("""\
            ###
            AAB_1\tAAC_1\t131
            AAC_1\tAAB_1\t131
        """)
        result = parse_synteny_blocks(path)
        os.unlink(path)
        assert result == {"AAB_1": {"AAC_1": 131.0}, "AAC_1": {"AAB_1": 131.0}}

    def test_duplicate_pair_with_another_score_warns_and_uses_last(self, caplog):
        """Real MCScanX/JCVI files can list one pair in two blocks; the last score is kept, with a warning."""
        path = self._write_tmp("""\
            AAB_1\tAAC_1\t2140
            # block 2
            AAC_1\tAAB_1\t131
        """)
        with caplog.at_level("WARNING", logger="phylotracer.Ortho_Retriever"):
            result = parse_synteny_blocks(path)
        os.unlink(path)
        assert result["AAB_1"]["AAC_1"] == 131.0
        assert "pair AAC_1 AAB_1 has score 2140 on line 1 and 131 on line 3; the last one is used" in caplog.text

    @pytest.mark.parametrize("line, message", [
        ("AAB_1", "line 2: expected a gene pair"),
        ("AAB_1\tAAC_1\thigh", "line 2: the anchor score is not a number"),
        ("AAB_1\tAAC_1\t-1", "line 2: the anchor score must be finite and nonnegative"),
        ("AAB_1\tAAC_1\tinf", "line 2: the anchor score must be finite and nonnegative"),
    ])
    def test_malformed_line_is_an_input_error(self, line, message):
        """Before: ValueError (exit 1 with a traceback) for the same lines."""
        path = self._write_tmp("AAA_1\tAAD_1\n" + line + "\n")
        with pytest.raises(InputError, match=message) as info:
            parse_synteny_blocks(path)
        assert str(info.value).startswith(f"--input_synteny_blocks: {path}, line 2")
        os.unlink(path)

    def test_genes_in_same_block_are_not_implicitly_paired(self):
        path = self._write_tmp("""\
            # block1
            A_1\tB_1
            A_2\tB_2
        """)
        result = parse_synteny_blocks(path)
        os.unlink(path)
        assert "B_2" not in result["A_1"]


# =============================================
# filter_trees_by_synteny
# =============================================

@pytest.mark.skipif(not HAS_ETE3, reason="ete3 not installed")
class TestFilterTreesBySynteny:
    def _make_tree(self, leaf_names):
        newick = "(" + ",".join(f"{n}:1" for n in leaf_names) + ");"
        return Tree(newick)

    def test_missing_pairs_count_in_denominator(self):
        tree = self._make_tree(["g1", "g2", "g3"])
        species = {"g1": "A", "g2": "B", "g3": "C"}
        filtered, report = filter_trees_by_synteny(
            [("T1", tree)], {"g1": {"g2"}}, species, synteny_threshold=0.3
        )
        assert len(filtered) == 1
        assert report[0][2:7] == ("3", "1", "2", "0", "0.333333")
        assert report[0][-1] == "pass"

    def test_fails_with_no_support(self):
        tree = self._make_tree(["g1", "g2", "g3"])
        species = {"g1": "A", "g2": "B", "g3": "C"}
        filtered, report = filter_trees_by_synteny([("T1", tree)], {}, species)
        assert len(filtered) == 0
        assert report[0][2:7] == ("3", "0", "3", "0", "0.000000")
        assert report[0][-1] == "fail"

    def test_threshold_boundary_uses_exact_rate(self):
        tree = self._make_tree(["g1", "g2", "g3", "g4"])
        species = {gene: gene for gene in ["g1", "g2", "g3", "g4"]}
        partners = {"g1": {"g2", "g3"}}
        passed, report = filter_trees_by_synteny(
            [("T1", tree)], partners, species, synteny_threshold=1 / 3
        )
        failed, _ = filter_trees_by_synteny(
            [("T1", tree)], partners, species, synteny_threshold=0.34
        )
        assert len(passed) == 1
        assert len(failed) == 0
        assert report[0][2:5] == ("6", "2", "4")

    def test_duplicate_species_rejected_as_not_single_copy(self):
        tree = self._make_tree(["g1", "g2", "g3"])
        species = {"g1": "A", "g2": "A", "g3": "B"}
        partners = {"g1": {"g2", "g3"}}
        with pytest.raises(ValueError, match="not single-copy"):
            filter_trees_by_synteny(
                [("T1", tree)], partners, species, synteny_threshold=0.5
            )

    def test_one_tip_fails_even_at_zero_threshold(self):
        tree = Tree("g1;")
        filtered, report = filter_trees_by_synteny(
            [("T1", tree)], {}, {"g1": "A"},
            synteny_threshold=0,
        )
        assert report[0][-1] == "fail"
        assert filtered == []

    def test_missing_species_mapping_fails_explicitly(self):
        tree = self._make_tree(["g1", "g2"])
        with pytest.raises(ValueError, match="Missing species mapping"):
            filter_trees_by_synteny([("T1", tree)], {}, {"g1": "A"})

    def test_report_columns(self):
        tree = self._make_tree(["g1", "g2"])
        _, report = filter_trees_by_synteny(
            [("T1", tree)], {"g1": {"g2"}}, {"g1": "A", "g2": "B"}
        )
        row = report[0]
        assert len(row) == 10
        assert row[0] == "T1"

    def test_missing_species_file_stays_in_denominator(self, tmp_path):
        (tmp_path / "A.B.anchors").write_text("###\nA_1\tB_1\t131\n")
        (tmp_path / "A.C.anchors").write_text("###\nA_2\tC_2\t2140\n")
        source = SyntenySource(str(tmp_path), {"A_1": "A", "B_1": "B", "C_1": "C"})
        tree = self._make_tree(["A_1", "B_1", "C_1"])
        filtered, report = filter_trees_by_synteny(
            [("T1", tree)], source,
            {"A_1": "A", "B_1": "B", "C_1": "C"},
            synteny_threshold=0.3,
        )
        assert len(filtered) == 1
        assert report[0][2:8] == ("3", "1", "2", "1", "0.333333", "131.00")
        failed, _ = filter_trees_by_synteny(
            [("T1", tree)], source,
            {"A_1": "A", "B_1": "B", "C_1": "C"},
            synteny_threshold=0.4,
        )
        assert failed == []

    def test_empty_species_pair_file_is_not_assessable(self, tmp_path):
        (tmp_path / "A.B.anchors").write_text("###\n")
        source = SyntenySource(str(tmp_path), {"A_1": "A", "B_1": "B"})
        tree = self._make_tree(["A_1", "B_1"])
        filtered, report = filter_trees_by_synteny(
            [("T1", tree)], source, {"A_1": "A", "B_1": "B"},
            synteny_threshold=0.2,
        )
        assert filtered == []
        assert report[0][2:7] == ("1", "0", "1", "1", "0.000000")

    def test_directory_index_reuses_and_refreshes_anchor_pairs(self, tmp_path, monkeypatch):
        monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path / "cache"))
        anchor_dir = tmp_path / "anchors"
        anchor_dir.mkdir()
        anchor = anchor_dir / "A.B.anchors"
        anchor.write_text("A_1\tB_1\t2140\nB_1\tA_1\t2140\n")
        species = {"A_1": "A", "B_1": "B"}

        source = SyntenySource(str(anchor_dir), species)
        assert source.pair_score("A_1", "B_1", "A", "B") == (True, 2140.0)
        assert source.pair_score("B_1", "A_1", "B", "A") == (True, 2140.0)
        assert source.pair_score("A_2", "B_2", "A", "B") == (True, None)
        source.close()

        from phylotracer import Ortho_Retriever as module
        original_iterator = module._iter_synteny_pairs
        def fail_if_reparsed(_):
            raise AssertionError("unchanged anchors file was reparsed")
        monkeypatch.setattr(module, "_iter_synteny_pairs", fail_if_reparsed)
        source = SyntenySource(str(anchor_dir), species)
        assert source.pair_score("A_1", "B_1", "A", "B") == (True, 2140.0)
        source.close()
        monkeypatch.setattr(module, "_iter_synteny_pairs", original_iterator)

        anchor.write_text("A_1\tB_1\t42\n")
        source = SyntenySource(str(anchor_dir), species)
        assert source.pair_score("A_1", "B_1", "A", "B") == (True, 42.0)
        source.close()

    def test_ten_tips_twenty_seven_matches_use_all_forty_five_pairs(self):
        genes = [f"S{i}_g" for i in range(10)]
        species = {gene: gene.split("_", 1)[0] for gene in genes}
        partners = {}
        for gene1, gene2 in list(combinations(genes, 2))[:27]:
            partners.setdefault(gene1, set()).add(gene2)
        tree = self._make_tree(genes)

        passed, report = filter_trees_by_synteny(
            [("T10", tree)], partners, species, synteny_threshold=0.6
        )
        failed, _ = filter_trees_by_synteny(
            [("T10", tree)], partners, species, synteny_threshold=0.61
        )

        assert len(passed) == 1
        assert failed == []
        assert report[0][2:7] == ("45", "27", "18", "0", "0.600000")

    @pytest.mark.parametrize("threshold", [-0.01, 1.01])
    def test_invalid_threshold_rejected(self, threshold):
        with pytest.raises(ValueError, match="synteny_threshold"):
            filter_trees_by_synteny([], {}, {}, synteny_threshold=threshold)


# =============================================
# strict outgroup helpers
# =============================================

class TestStrictOutgroupSelection:
    def test_filters_overlap_and_multicopy(self):
        selected = choose_strict_single_copy_outgroup_genes(
            candidate_genes=["g1", "g2", "g3"],
            gene_to_species={"g1": "sp1", "g2": "sp2", "g3": "sp2"},
            ingroup_species={"sp1"},
        )
        assert selected == []

    def test_keeps_single_copy_nonoverlap(self):
        selected = choose_strict_single_copy_outgroup_genes(
            candidate_genes=["g1", "g2", "g3"],
            gene_to_species={"g1": "sp1", "g2": "sp2", "g3": "sp3"},
            ingroup_species={"sp1"},
        )
        assert selected == ["g2", "g3"]


# =============================================
# Integration: split_main with example data
# =============================================

@pytest.mark.skipif(not HAS_ETE3, reason="ete3 not installed")
class TestSplitMainIntegration:
    """Run split_main on the bundled example_data and verify outputs."""

    @pytest.fixture(autouse=True)
    def run_in_tmp(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        self.tmp = tmp_path

    def _load_imap(self, path):
        d = {}
        with open(path, encoding="utf-8") as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                parts = line.split("\t")
                if len(parts) == 2:
                    d[parts[0]] = parts[1]
        return d

    def test_output_files_created(self):
        from phylotracer import gene_id_transfer, read_and_return_dict
        imap_path = os.path.join(EXAMPLE_DIR, "gene2sps.imap")
        len_path = os.path.join(EXAMPLE_DIR, "gene2length.imap")
        gf_path = os.path.join(EXAMPLE_DIR, "GF_ID2path.imap")

        gene2new, new2gene, _, _ = gene_id_transfer(imap_path)
        len_dic = read_and_return_dict(len_path)
        renamed_len_dic = rename_len_dic(len_dic, gene2new)

        # GF_ID2path.imap uses relative paths from example_data directory
        raw_tre_dic = read_and_return_dict(gf_path)
        base = os.path.join(EXAMPLE_DIR)
        tre_dic = {
            k: os.path.normpath(os.path.join(base, v))
            for k, v in raw_tre_dic.items()
        }

        split_main(tre_dic, gene2new, new2gene, renamed_len_dic)

        summary = self.tmp / "ortho_retriever_summary.txt"
        tsv = self.tmp / "ortholog_trees.tsv"
        assert summary.exists(), "ortho_retriever_summary.txt not created"
        assert tsv.exists(), "ortholog_trees.tsv not created"

    def test_summary_has_header_and_data(self):
        from phylotracer import gene_id_transfer, read_and_return_dict
        imap_path = os.path.join(EXAMPLE_DIR, "gene2sps.imap")
        len_path = os.path.join(EXAMPLE_DIR, "gene2length.imap")
        gf_path = os.path.join(EXAMPLE_DIR, "GF_ID2path.imap")

        gene2new, new2gene, _, _ = gene_id_transfer(imap_path)
        len_dic = read_and_return_dict(len_path)
        renamed_len_dic = rename_len_dic(len_dic, gene2new)
        raw_tre_dic = read_and_return_dict(gf_path)
        base = os.path.join(EXAMPLE_DIR)
        tre_dic = {
            k: os.path.normpath(os.path.join(base, v))
            for k, v in raw_tre_dic.items()
        }

        split_main(tre_dic, gene2new, new2gene, renamed_len_dic)

        lines = (self.tmp / "ortho_retriever_summary.txt").read_text().splitlines()
        assert lines[0] == "tre_name\tsingle_copy_tree"
        assert len(lines) > 1, "summary file has no data rows"

    def test_synteny_filter_produces_report(self):
        from phylotracer import gene_id_transfer, read_and_return_dict
        imap_path = os.path.join(EXAMPLE_DIR, "gene2sps.imap")
        len_path = os.path.join(EXAMPLE_DIR, "gene2length.imap")
        gf_path = os.path.join(EXAMPLE_DIR, "GF_ID2path.imap")
        synteny_path = os.path.join(EXAMPLE_DIR, "collinearity")

        gene2new, new2gene, _, _ = gene_id_transfer(imap_path)
        len_dic = read_and_return_dict(len_path)
        renamed_len_dic = rename_len_dic(len_dic, gene2new)
        raw_tre_dic = read_and_return_dict(gf_path)
        base = os.path.join(EXAMPLE_DIR)
        tre_dic = {
            k: os.path.normpath(os.path.join(base, v))
            for k, v in raw_tre_dic.items()
        }

        split_main(
            tre_dic, gene2new, new2gene, renamed_len_dic,
            synteny_blocks_path=synteny_path,
            gene_to_species=read_and_return_dict(imap_path),
        )

        report = self.tmp / "ortholog_synteny_report.tsv"
        assert report.exists(), "ortholog_synteny_report.tsv not created"
        lines = report.read_text().splitlines()
        assert lines[0] == (
            "tre_ID\ttre_name\tnum_genes\ttotal_pairs\tmatched_pairs\t"
            "unmatched_pairs\tpairs_without_synteny_data\tsynteny_rate\t"
            "mean_matched_anchor_score\tthreshold\tsynteny_filter"
        )
        assert len(lines) > 1

    def test_all_filtered_out_replaces_stale_ortholog_table(self):
        from phylotracer import gene_id_transfer, read_and_return_dict

        imap_path = os.path.join(EXAMPLE_DIR, "gene2sps.imap")
        len_path = os.path.join(EXAMPLE_DIR, "gene2length.imap")
        gf_path = os.path.join(EXAMPLE_DIR, "GF_ID2path.imap")
        gene2new, new2gene, _, _ = gene_id_transfer(imap_path)
        len_dic = read_and_return_dict(len_path)
        raw_tre_dic = read_and_return_dict(gf_path)
        first_id, first_path = next(iter(raw_tre_dic.items()))
        tre_dic = {first_id: os.path.join(EXAMPLE_DIR, first_path)}
        anchors = self.tmp / "empty.anchors"
        anchors.write_text("###\n")
        (self.tmp / "ortholog_trees.tsv").write_text("stale\n")
        (self.tmp / "ortholog_outgroup_report.tsv").write_text("stale\n")

        split_main(
            tre_dic, gene2new, new2gene, rename_len_dic(len_dic, gene2new),
            synteny_blocks_path=str(anchors),
            gene_to_species=read_and_return_dict(imap_path),
            add_outgroup=True,
        )

        assert (self.tmp / "ortholog_trees.tsv").read_text().strip() == "tre_ID"
        assert (self.tmp / "ortholog_outgroup_report.tsv").read_text().splitlines() == [
            "tre_name\tgf_id\tnum_ingroup\tnum_outgroup\toutgroup_genes\tstatus"
        ]

    def test_add_outgroup_produces_report(self):
        from phylotracer import gene_id_transfer, read_and_return_dict

        imap_path = os.path.join(EXAMPLE_DIR, "gene2sps.imap")
        len_path = os.path.join(EXAMPLE_DIR, "gene2length.imap")
        gf_path = os.path.join(EXAMPLE_DIR, "GF_ID2path.imap")

        gene_to_species = read_and_return_dict(imap_path)
        gene2new, new2gene, _, _ = gene_id_transfer(imap_path)
        len_dic = read_and_return_dict(len_path)
        renamed_len_dic = rename_len_dic(len_dic, gene2new)
        raw_tre_dic = read_and_return_dict(gf_path)
        base = os.path.join(EXAMPLE_DIR)
        tre_dic = {
            k: os.path.normpath(os.path.join(base, v))
            for k, v in raw_tre_dic.items()
        }

        split_main(
            tre_dic,
            gene2new,
            new2gene,
            renamed_len_dic,
            add_outgroup=True,
            gene_to_species=gene_to_species,
        )

        report = self.tmp / "ortholog_outgroup_report.tsv"
        assert report.exists(), "ortholog_outgroup_report.tsv not created"
        lines = report.read_text().splitlines()
        assert lines[0].startswith("tre_name\tgf_id\t")
        assert len(lines) > 1
        assert any("\tok" in line or "\tskip_no_valid_outgroup" in line for line in lines[1:])


# =============================================
# Speed helpers: pruned copies and duplication pairs give the ete3 results
# =============================================

def _random_gene_tree(rng, n_leaves, n_species, polytomy=False, unrooted=False):
    """Random PhyloTree with species-coded leaf names (first 3 characters = species)."""
    from ete3 import PhyloTree

    def build(k):
        if k == 1:
            sp = f"S{rng.randrange(n_species):02d}"
            return f"{sp}_{rng.randrange(10**9)}:{rng.uniform(0.001, 0.5)!r}"
        if polytomy and k >= 3 and rng.random() < 0.15:
            a = rng.randint(1, k - 2)
            b = rng.randint(1, k - a - 1)
            parts = [build(a), build(b), build(k - a - b)]
        else:
            a = rng.randint(1, k - 1)
            parts = [build(a), build(k - a)]
        return f"({','.join(parts)}){rng.randint(0, 100)}:{rng.uniform(0.001, 0.5)!r}"

    tree = PhyloTree(build(n_leaves) + ";", format=0)
    if unrooted and n_leaves >= 3:
        tree.unroot()
    return tree


def _node_records(tree):
    """Every node's attributes (links as child counts) in preorder, floats exact."""
    records = []
    for node in tree.traverse("preorder"):
        attributes = {
            key: (repr(value) if isinstance(value, float) else value)
            for key, value in node.__dict__.items()
            if key not in ("_children", "_up", "_speciesFunction")
        }
        attributes["features"] = sorted(attributes["features"])
        attributes["_n_children"] = len(node.children)
        attributes["_species_function"] = getattr(node._speciesFunction, "__name__", None)
        records.append(attributes)
    return records


@pytest.mark.skipif(not HAS_ETE3, reason="ete3 not installed")
class TestPrunedCopyMatchesEte3Prune:
    def _check(self, tree, names):
        from phylotracer.Ortho_Retriever import _PruneSource

        before = tree.write(format=0, dist_formatter="%.17g")
        expected = tree.copy()
        expected.prune(list(names), preserve_branch_length=True)
        got = _PruneSource(tree).pruned_copy(names)
        assert _node_records(got) == _node_records(expected)
        assert got.write(format=0, dist_formatter="%.17g") == expected.write(format=0, dist_formatter="%.17g")
        assert got.up is None
        assert tree.write(format=0, dist_formatter="%.17g") == before  # source unchanged

    def test_random_trees_and_subsets(self):
        import random

        rng = random.Random(20261212)
        for case in range(120):
            tree = _random_gene_tree(
                rng, rng.randint(2, 60), rng.randint(1, 8),
                polytomy=case % 3 == 0, unrooted=case % 4 == 0,
            )
            leaves = tree.get_leaf_names()
            for _ in range(4):
                k = rng.randint(2, len(leaves)) if len(leaves) >= 2 else 2
                if len(leaves) < 2:
                    break
                self._check(tree, set(rng.sample(leaves, k)))

    def test_all_pairs_on_a_small_tree(self):
        from ete3 import PhyloTree

        tree = PhyloTree("(((A:0.1,B:0.2)90:0.3,(C:0.4,D:0.5)80:0.6)70:0.7,(E:0.8,F:0.9)60:1.1);", format=0)
        for pair in combinations(tree.get_leaf_names(), 2):
            self._check(tree, list(pair))
        self._check(tree, tree.get_leaf_names())

    def test_edge_cases_use_the_ete3_path(self):
        from ete3 import PhyloTree
        from phylotracer.Ortho_Retriever import _PruneSource

        tree = PhyloTree("((A:1,B:2)X:3,(C:4,A2:5)Y:6);", format=1)
        source = _PruneSource(tree)
        # one name: ete3 keeps the root and that leaf
        expected = tree.copy()
        expected.prune(["A"], preserve_branch_length=True)
        assert source.pruned_copy(["A"]).write(format=1) == expected.write(format=1)
        # internal node requested
        self._check(tree, ["X", "C"])
        # missing name: same error as ete3
        with pytest.raises(ValueError):
            source.pruned_copy(["A", "missing"])
        # ambiguous name: same error as ete3
        ambiguous = PhyloTree("((A:1,B:2)A:3,(C:4,D:5):6);", format=1)
        with pytest.raises(Exception, match="Ambiguous"):
            _PruneSource(ambiguous).pruned_copy(["A", "C"])


@pytest.mark.skipif(not HAS_ETE3, reason="ete3 not installed")
class TestFindTreDupPairsMatchesFindTreDup:
    @staticmethod
    def _as_sets(pairs):
        return [tuple(frozenset(side.split(",")) for side in pair.split("<=>")) for pair in pairs]

    def test_random_trees(self):
        import random

        from phylotracer import find_tre_dup
        from phylotracer.Ortho_Retriever import _find_tre_dup_pairs

        rng = random.Random(7)
        for _ in range(150):
            tree = _random_gene_tree(rng, rng.randint(2, 80), rng.randint(1, 10))
            got_pairs, got_leaves = _find_tre_dup_pairs(tree)
            exp_pairs, exp_leaves = find_tre_dup(tree.copy())
            assert self._as_sets(got_pairs) == self._as_sets(exp_pairs)
            assert got_leaves == exp_leaves

    def test_errors_match(self):
        from ete3 import PhyloTree, Tree

        from phylotracer import find_tre_dup
        from phylotracer.Ortho_Retriever import _find_tre_dup_pairs

        cases = [
            PhyloTree("((AAA_1,AAA_2,BBB_1),(BBB_2,CCC_1));"),   # polytomy below the root
            PhyloTree("(AAA_1,BBB_1,CCC_1);"),                   # unrooted
        ]
        single_child = PhyloTree("((AAA_1,BBB_1),(CCC_1,DDD_1));")
        (single_child & "CCC_1").up.remove_child(single_child & "DDD_1")
        cases.append(single_child)
        for tree in cases:
            with pytest.raises(Exception) as expected:
                find_tre_dup(tree.copy())
            with pytest.raises(type(expected.value)) as got:
                _find_tre_dup_pairs(tree)
            assert str(got.value) == str(expected.value)
        with pytest.raises(ValueError):
            _find_tre_dup_pairs(Tree("((A,B),C);"))


@pytest.mark.skipif(not HAS_ETE3, reason="ete3 not installed")
def test_unresolved_root_stops_the_entire_list_before_output(tmp_path):
    from _release_helpers import cli, write_inputs

    write_inputs(tmp_path, {"good": "((A_1,B_1),C_1);", "three": "(A_1,B_1,C_1);",
                            "wrapped": "(((A_1,B_1,C_1,D_1)));"})
    p = cli(tmp_path, "Ortho_Retriever", "--input_GF_list", "gf.txt", "--input_imap", "imap",
            "--input_gene_length", "len", "--output_dir", "out", "--skip_trees_with_unmapped_genes",
            "--add_outgroup")
    assert p.returncode == 2 and "Traceback" not in p.stderr
    for text in ("requires rooted gene trees", "Phylo_Rooter", "line 2, family three", "three.nwk",
                 "line 3, family wrapped", "wrapped.nwk", "root has 3 children", "root has 4 children"):
        assert text in p.stderr
    assert not list((tmp_path / "out").glob("*"))


def test_unary_wrappers_and_single_gene_keep_their_handling(tmp_path):
    from _release_helpers import cli, write_inputs

    write_inputs(tmp_path, {"wrapped": "(((A_1,B_1)));", "single": "A_2;"})
    p = cli(tmp_path, "Ortho_Retriever", "--input_GF_list", "gf.txt", "--input_imap", "imap",
            "--input_gene_length", "len", "--output_dir", "out")
    assert p.returncode == 0, p.stderr
    assert "wrapped\tA_1,B_1" in (tmp_path / "out/ortholog_trees.tsv").read_text()
    skips = (tmp_path / "out/skipped_trees.tsv").read_text()
    assert "single\t" in skips and "single_species" in skips


def test_library_rejects_unrooted_source_or_preread_tree(tmp_path, monkeypatch):
    from ete3 import PhyloTree
    from phylotracer.Ortho_Retriever import _read_rooted_tree, get_single_copy_trees

    monkeypatch.chdir(tmp_path)
    path = tmp_path / "family.nwk"
    path.write_text("(A_1,B_1,C_1);")
    with pytest.raises(InputError, match="Phylo_Rooter"):
        _read_rooted_tree(str(path))
    with pytest.raises(InputError, match="Phylo_Rooter"):
        split_main({"family": str(path)}, {}, {}, {})
    assert not (tmp_path / "ortho_retriever_summary.txt").exists()
    binary = PhyloTree("((A_1,B_1),C_1);")
    unresolved = PhyloTree(path.read_text())
    for tree, source in [(binary, unresolved), (unresolved, binary)]:
        with pytest.raises(InputError, match="Phylo_Rooter"):
            get_single_copy_trees(tree, {}, {}, {}, str(path), "family", rooted_tree=source)


@pytest.mark.skipif(not HAS_ETE3, reason="ete3 not installed")
def test_get_single_copy_trees_same_with_and_without_preread_tree(tmp_path):
    """Passing the rooted tree gives the trees the per-group file reads gave."""
    import random

    from phylotracer import read_phylo_tree, rename_input_tre
    from phylotracer.Ortho_Retriever import get_single_copy_trees

    rng = random.Random(3)
    for case in range(12):
        tree = _random_gene_tree(rng, rng.randint(20, 120), rng.randint(3, 8))
        path = tmp_path / f"t{case}.nwk"
        path.write_text(tree.write(format=0, dist_formatter="%.17g") + "\n")
        genes = [leaf.name for leaf in tree]
        counters = {}
        gene2new = {}
        for gene in sorted(genes):
            counters[gene[:3]] = counters.get(gene[:3], 0) + 1
            gene2new[gene] = f"{gene[:3]}_{counters[gene[:3]]}"
        new2gene = {v: k for k, v in gene2new.items()}
        lengths = {gene2new[g]: float(rng.choice([500, 1000])) for g in genes}
        rooted = read_phylo_tree(str(path))
        args = (lengths, gene2new, new2gene, str(path), f"T{case}")
        old = get_single_copy_trees(rename_input_tre(rooted, gene2new), *args)
        new = get_single_copy_trees(rename_input_tre(rooted, gene2new), *args, rooted_tree=rooted)
        assert [(n, t.write(format=0, dist_formatter="%.17g")) for n, t in new] == \
            [(n, t.write(format=0, dist_formatter="%.17g")) for n, t in old]


@pytest.mark.skipif(not HAS_ETE3, reason="ete3 not installed")
def test_outgroup_selection_and_combined_tree_same_with_tree_source():
    import random

    from phylotracer.Ortho_Retriever import _PruneSource, build_rooted_combined_tree, select_outgroup_genes

    rng = random.Random(11)
    for _ in range(60):
        tree = _random_gene_tree(rng, rng.randint(4, 70), rng.randint(2, 9))
        gene_to_species = {leaf: leaf.split("_")[0] for leaf in tree.get_leaf_names()}
        source = _PruneSource(tree)
        before = tree.write(format=0, dist_formatter="%.17g")
        leaves = tree.get_leaf_names()
        for _ in range(5):
            ingroup = rng.sample(leaves, rng.randint(1, len(leaves)))
            expected = select_outgroup_genes(ingroup, tree, gene_to_species)
            assert select_outgroup_genes(ingroup, tree, gene_to_species, tree_source=source) == expected
            if expected:
                old = tree.copy()
                old.prune(list(dict.fromkeys(ingroup + expected)), preserve_branch_length=True)
                if len(expected) == 1:
                    old.set_outgroup(old & expected[0])
                else:
                    old.set_outgroup(old.get_common_ancestor(expected))
                new = build_rooted_combined_tree(tree, ingroup, expected, tree_source=source)
                assert new.write(format=0, dist_formatter="%.17g") == old.write(format=0, dist_formatter="%.17g")
        assert tree.write(format=0, dist_formatter="%.17g") == before


# =============================================
# Gene trees with a unary (single-child) node
# =============================================

def _run_ortho_retriever(tmp_path, trees):
    from _release_helpers import cli, write_inputs

    write_inputs(tmp_path, trees, species_tree=None)
    return cli(tmp_path, "Ortho_Retriever", "--input_GF_list", "gf.txt", "--input_imap", "imap",
               "--input_gene_length", "len", "--output_dir", "out")


def _outputs(folder):
    return {name: (folder / name).read_text() for name in ("ortho_retriever_summary.txt", "ortholog_trees.tsv")}


@pytest.mark.skipif(not HAS_ETE3, reason="ete3 not installed")
def test_unary_nodes_are_suppressed_as_by_phylo_rooter(tmp_path):
    """Unary nodes are suppressed as by phylo rooter."""
    from _release_helpers import TREE_GD

    # an internal unary node above (A_1,B_1) and a unary root, both with branch length 0
    unary = "(" + TREE_GD.replace("(A_1:1,B_1:1)90:1", "((A_1:1,B_1:1)90:1)80:0")[:-1] + ":0);"
    (tmp_path / "plain").mkdir()
    (tmp_path / "unary").mkdir()
    plain = _run_ortho_retriever(tmp_path / "plain", {"GF1": TREE_GD, "GF2": TREE_GD})
    p = _run_ortho_retriever(tmp_path / "unary", {"GF1": unary, "GF2": TREE_GD})
    assert plain.returncode == 0, plain.stderr[-1500:]
    assert p.returncode == 0, p.stderr[-1500:]
    assert _outputs(tmp_path / "unary" / "out") == _outputs(tmp_path / "plain" / "out")


@pytest.mark.skipif(not HAS_ETE3, reason="ete3 not installed")
def test_suppress_unary_nodes_keeps_lengths_and_child_order():
    from ete3 import PhyloTree

    from phylotracer.Ortho_Retriever import _suppress_unary_nodes

    tree = _suppress_unary_nodes(PhyloTree("((((A:1,B:2)70:0.5)60:0.25,C:1)50:3);"))
    assert tree.write(format=0) == "((A:1,B:2)70:0.75,C:1);"
    assert [leaf.name for leaf in tree] == ["A", "B", "C"]
    assert (tree & "A").up.dist == 0.75 and tree.up is None and tree.dist == 0.0
    plain = PhyloTree("((A:1,B:2)70:1,C:1);")
    assert _suppress_unary_nodes(plain) is plain


@pytest.mark.skipif(not HAS_ETE3, reason="ete3 not installed")
def test_one_gene_trees_are_recorded_as_skipped(tmp_path):
    """Before: trees without children were skipped silently (not in skipped_trees.tsv)."""
    from _release_helpers import TREE_GD

    p = _run_ortho_retriever(tmp_path, {"GF1": TREE_GD, "GF2": "A_9;", "GF3": "(B_9:1);"})
    assert p.returncode == 0, p.stderr[-1500:]
    rows = [line.split("\t") for line in (tmp_path / "out" / "skipped_trees.tsv").read_text().splitlines()[1:]]
    assert [(r[0], r[2], r[3]) for r in rows] == [
        ("GF2", "Ortho_Retriever", "single_species"),
        ("GF3", "Ortho_Retriever", "single_species"),
    ]
    assert "single gene" in rows[0][4]


@pytest.mark.skipif(not HAS_ETE3, reason="ete3 not installed")
def test_malformed_synteny_file_stops_the_run_with_exit_code_2(tmp_path):
    from _release_helpers import TREE_GD, cli, no_traceback, write_inputs

    write_inputs(tmp_path, {"GF1": TREE_GD}, species_tree=None)
    (tmp_path / "syn").write_text("A_1\tB_1\t5\nB_1\tA_1\tx\n")
    p = cli(tmp_path, "Ortho_Retriever", "--input_GF_list", "gf.txt", "--input_imap", "imap",
            "--input_gene_length", "len", "--input_synteny_blocks", "syn", "--output_dir", "out")
    assert p.returncode == 2, p.stderr[-1500:]
    assert no_traceback(p) and "Input error: --input_synteny_blocks:" in p.stderr
    assert "syn, line 2: the anchor score is not a number" in p.stderr
    assert not (tmp_path / "out").exists()
