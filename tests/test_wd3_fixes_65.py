"""Unit tests for the WD3-01..03 fixes (5_revision/65_watchdog_r3_fixes); the CLI cases are in
test_wd3_haplofinder_inputs.py."""

import logging

import pytest

from phylotracer.HaploFinder import check_orders_within_lens, read_gff, warn_genes_not_in_gff
from phylotracer.input_checks import InputError


def _gff(tmp_path, rows):
    path = tmp_path / "a.gff"
    path.write_text("".join("\t".join(map(str, r)) + "\n" for r in rows), encoding="utf-8")
    return str(path)


def test_read_gff_rejects_end_before_start(tmp_path):  # WD3-03
    path = _gff(tmp_path, [("chr1", "g1", 100, 200, "+", 1), ("chr1", "g2", 500, 300, "-", 2)])
    with pytest.raises(InputError, match=r"a\.gff, line 2: gene 'g2' ends \(300\) before it starts \(500\)"):
        read_gff(path, "--species_a_gff")
    read_gff(_gff(tmp_path, [("chr1", "g1", 100, 100, "+", 1)]))  # a one-base gene is fine


def test_gene_order_beyond_lens_length_is_an_input_error():  # WD3-02
    gff = [["chr1", "g1", "1", "2", "+", "1"], ["chr1", "g2", "3", "4", "+", "12"],
           ["chr2", "g3", "5", "6", "+", "3"], ["chrX", "g4", "7", "8", "+", "99"]]
    with pytest.raises(InputError, match=r"chromosome 'chr1' has lens length 10 but gene order up to 12"):
        check_orders_within_lens(gff, [["chr1", "10"], ["chr2", "3"]], "--species_a_gff", "--species_a_lens")
    # order == length is fine; chromosomes missing from the lens are not checked (not analysed)
    check_orders_within_lens(gff, [["chr1", "12"], ["chr2", "3"]], "--species_a_gff", "--species_a_lens")


def test_genes_missing_from_gene_table_give_one_warning(caplog):  # WD3-01
    pairs = ["a1\tb1\tred", "a2\tb1\tblue", "a3\tb2\tred", "a9\tb9\tred"]
    with caplog.at_level(logging.WARNING, logger="phylotracer.HaploFinder"):
        warn_genes_not_in_gff(pairs, {"a1": [], "a3": []}, {"b1": [], "b2": []})
        warn_genes_not_in_gff(pairs[:1], {"a1": []}, {"b1": []})
    assert len(caplog.records) == 1
    assert "3 gene(s)" in caplog.text and "a2, a9, b9" in caplog.text and "their 2 pair(s)" in caplog.text
