"""Conversion-zone scanner fixes (5_revision/21_haplofinder_conversion_fix).

Peanut re-test against SNP truth (5_revision/20 and 22) showed that the scan
(1) followed species_a order only, so one "zone" could join species_b genes
81 Mb apart, (2) counted pairs instead of genes, so one gene with three
partners made a run of three, (3) had a hard-coded minimum of 3, which sat
inside the gene-tree colour noise, (4) could not report a run at a chromosome
end, and (5) logged zone ids one higher than the output table and a doubled
total pair count. Each test below builds a small pair table by hand.
"""

import logging
import os
import subprocess
import sys

import pytest

from phylotracer.HaploFinder import (
    collinear_chains,
    find_conversion_zones_with_ids_to_file,
    find_gene_conversion,
    read_haplofinder_pairs,
)

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
COL = {"R": "red", "B": "blue"}


def _gff(genes, chrom="Chr1", fill=False):
    """genes: {gene: rank}. With fill=True, genes without pairs occupy every unused rank below the
    largest one, so that a gene's rank on the chromosome equals the rank given here."""
    gff = {g: [chrom, str(10 * (r + 1)), str(10 * (r + 1) + 5), "+", "."] for g, r in genes.items()}
    if fill:
        used = set(genes.values())
        for r in range(max(used)):
            if r not in used:
                gff[f"filler{r}"] = [chrom, str(10 * (r + 1)), str(10 * (r + 1) + 5), "+", "."]
    return gff


def _scan(rows, fill_b=False, **kw):
    """rows: list of (gene_a, rank_a, gene_b, rank_b, 'R'/'B'); Chr1 x Chr1, intra mode (red background)."""
    data = [(a, b, COL[c]) for a, _, b, _, c in rows]
    gff_a = _gff({a: ra for a, ra, _, _, _ in rows})
    gff_b = _gff({b: rb for _, _, b, rb, _ in rows}, fill=fill_b)
    recs = find_conversion_zones_with_ids_to_file(data, gff_a, gff_b, mode="intra", chrs_per_subgenome=10, **kw)
    zones = {}
    for r in recs:
        zones.setdefault(r["zone_id"], []).append(r)
    return zones


def _diag(pattern, jump_at=None, jump=0):
    rows = []
    for i, c in enumerate(pattern):
        rb = i + (jump if jump_at is not None and i >= jump_at else 0)
        rows.append((f"a{i:03d}", i, f"b{i:03d}", rb, c))
    return rows


# fix 1: a run may only continue along pairs collinear on both genomes
def test_collinear_control_gives_one_zone():
    zones = _scan(_diag("RRRBBBBBRR"), min_run=5)
    assert len(zones) == 1
    assert sum(r["color"] == "blue" for r in next(iter(zones.values()))) == 5


def test_non_collinear_jump_on_species_b_splits_the_run():
    # same colours, but from pair 5 on the species_b genes lie 200 genes further along:
    # the blue run is cut into 2 + 3 genes, neither has background on both sides
    zones = _scan(_diag("RRRBBBBBRR", jump_at=5, jump=200), fill_b=True, min_run=2)
    assert zones == {}


def test_jump_beyond_the_gap_tolerance_only():
    rows = _diag("RRRBBBBBRR", jump_at=5, jump=20)  # 20 genes <= 50 (default): still collinear
    assert len(_scan(rows, fill_b=True, min_run=5)) == 1
    assert len(_scan(rows, fill_b=True, min_run=5, max_gap=10)) == 0


def test_collinear_chains_keep_a_stray_pair_out_of_the_chain():
    pts = [(0, 0), (1, 1), (2, 500), (3, 2), (4, 3)]
    chains = sorted(collinear_chains(pts, max_gap=25), key=len)
    assert chains == [[2], [0, 1, 3, 4]]


# fix 4: a run at a chromosome end needs background on one side only
def test_run_at_a_chromosome_end_is_reported_with_one_sided_background():
    rows = _diag("RRRRRBBBBB")  # blue run reaches the last gene of species_b Chr1
    assert len(_scan(rows)) == 1
    assert _scan(rows, terminal_zones=False) == {}


def test_run_at_a_break_in_collinearity_needs_two_sided_background():
    # the blue run ends its chain 200 genes before the chromosome end (filler genes after it)
    rows = _diag("RRRRRBBBBB")
    data = [(a, b, COL[c]) for a, _, b, _, c in rows]
    gff_a = _gff({a: ra for a, ra, _, _, _ in rows})
    gff_b = _gff({b: rb for _, _, b, rb, _ in rows})
    for r in range(10, 210):
        gff_b[f"tail{r}"] = ["Chr1", str(10 * (r + 1)), str(10 * (r + 1) + 5), "+", "."]
    assert find_conversion_zones_with_ids_to_file(data, gff_a, gff_b, mode="intra", chrs_per_subgenome=10) == []


# fix 2: run length counts genes, not pairs
def test_one_species_a_gene_with_three_partners_is_a_run_of_one():
    rows = [("a0", 0, "b0", 0, "R"), ("a1", 1, "b1", 1, "R"),
            ("a2", 2, "b2", 2, "B"), ("a2", 2, "b3", 3, "B"), ("a2", 2, "b4", 4, "B"),
            ("a3", 3, "b5", 5, "R"), ("a4", 4, "b6", 6, "R")]
    assert _scan(rows, min_run=2) == {}
    zones = _scan(rows, min_run=1)
    assert [r["blue_run"] for r in next(iter(zones.values()))][0] == 1


def test_one_species_b_gene_with_three_partners_is_a_run_of_one():
    rows = [("a0", 0, "b0", 0, "R"), ("a1", 1, "b1", 1, "R"),
            ("a2", 2, "b2", 2, "B"), ("a3", 3, "b2", 2, "B"), ("a4", 4, "b2", 2, "B"),
            ("a5", 5, "b3", 3, "R"), ("a6", 6, "b4", 4, "R")]
    assert _scan(rows, min_run=2) == {}


# fix 3: --min_conv_run
@pytest.mark.parametrize("min_run, n_zones", [(3, 1), (4, 1), (5, 0)])
def test_min_run_threshold(min_run, n_zones):
    assert len(_scan(_diag("RRBBBBRR"), min_run=min_run)) == n_zones


def test_default_min_run_is_five_genes():
    assert len(_scan(_diag("RRBBBBRR"))) == 0
    assert len(_scan(_diag("RRBBBBBRR"))) == 1


def test_cli_lists_and_validates_min_conv_run():
    env = dict(os.environ, PYTHONPATH=REPO)
    help_text = subprocess.run([sys.executable, "-m", "phylotracer.Phylo_Tracer", "HaploFinder", "--help"],
                               env=env, capture_output=True, text=True).stdout
    assert "--min_conv_run" in help_text and "default = 5" in " ".join(help_text.split())
    p = subprocess.run([sys.executable, "-m", "phylotracer.Phylo_Tracer", "HaploFinder", "--min_conv_run", "0",
                        "--input_GF_list", "x", "--input_imap", "x", "--input_sps_tree", "x", "--species_a", "A",
                        "--species_b", "B", "--species_a_gff", "x", "--species_b_gff", "x", "--species_a_lens", "x",
                        "--species_b_lens", "x"], env=env, capture_output=True, text=True)
    assert p.returncode == 2 and "min_conv_run" in p.stderr


# fix 5: log numbering and pair count
def test_logged_zone_numbers_match_the_table(caplog):
    data, gff_a, gff_b = [], {}, {}
    for chrom_b in ("Chr1", "Chr2"):
        for i, c in enumerate("RBBBR"):
            a, b = f"a_{chrom_b}_{i}", f"b_{chrom_b}_{i}"
            data.append((a, b, COL[c]))
            gff_a[a] = ["Chr1", str(10 * i + (chrom_b == "Chr2")), str(10 * i + 5), "+", "."]
            gff_b[b] = [chrom_b, str(10 * i + 1), str(10 * i + 5), "+", "."]
    with caplog.at_level(logging.INFO, logger="phylotracer.HaploFinder"):
        recs = find_conversion_zones_with_ids_to_file(data, gff_a, gff_b, mode="intra", chrs_per_subgenome=10, min_run=3)
    logged = sorted(int(m.split()[2].rstrip(":")) for m in caplog.messages if m.startswith("Conversion zone "))
    assert logged == sorted({r["zone_id"] for r in recs}) == [1, 2]


def test_total_pair_count_is_not_doubled(caplog):
    lines = ["a1\tb1\tred", "a2\tb2\tblue", "a3\tb3\tred"]
    raw = read_haplofinder_pairs(lines)
    assert len(raw) == 6  # each pair is stored under both orientations
    gff_a = {f"a{i}": ["Chr1", str(i), str(i), "+", "."] for i in (1, 2, 3)}
    gff_b = {f"b{i}": ["Chr1", str(i), str(i), "+", "."] for i in (1, 2, 3)}
    with caplog.at_level(logging.INFO, logger="phylotracer.HaploFinder"):
        find_gene_conversion(raw, gff_a, gff_b, [("Chr1", "Chr1")], min_pairs=1)
    line = [m for m in caplog.messages if "Genome-wide blue rate" in m][0]
    assert "total pairs=3" in line and "0.333" in line
