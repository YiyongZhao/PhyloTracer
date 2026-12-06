"""HaploFinder pair extraction, chromosome projection and zone scanning.

Background (review 2026-12-05):
- H1: only the duplication nodes with the smallest leaf count in each tree were
  used, so larger independent duplications contributed no paralogous pairs;
- H4: the zone background colour was chosen from the polyploid chromosome
  number instead of the inferred projection, giving false zones when the
  B-parent was species_a; the exchange-direction column was computed from the
  re-coloured (chromosome-uniform) pair colour, so it could not flag local
  exchanges;
- H5: the projection score counted duplication (blue) and speciation (red)
  anchors alike, so a clean allotetraploid with one of each per locus was
  judged ambiguous and nothing was scanned.
"""

import collections
import os
import re
import subprocess
import sys

import pytest

sys.path.insert(0, os.path.dirname(__file__))
from _simhaplo import build  # noqa: E402

from phylotracer.HaploFinder import process_gd_result

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))


def test_independent_duplications_of_different_size_both_contribute(tmp_path):
    nw = ("((((ARD_1:1,ARH_1:1)100:1,(ARI_1:1,ARH_2:1)100:1)100:1,MED_1:1)100:1,"
          "((((ARD_2:1,ARH_3:1)100:1,MED_2:1)100:1,((ARI_2:1,ARH_4:1)100:1,MED_3:1)100:1)100:1,GLY_1:1)100:1);")
    (tmp_path / "a.nwk").write_text(nw + "\n")
    (tmp_path / "gf.txt").write_text(f"a\t{tmp_path / 'a.nwk'}\n")
    (tmp_path / "imap").write_text("".join(f"{g}\t{g[:3]}\n" for g in sorted(set(re.findall(r'[A-Z]{3}_\d+', nw)))))
    (tmp_path / "sp.nwk").write_text("((((ARH,ARI),ARD),MED),GLY);\n")
    pairs, _, _ = process_gd_result(str(tmp_path / "gf.txt"), str(tmp_path / "imap"), str(tmp_path / "sp.nwk"),
                                    "ARD", "ARH", 50, 50)
    joined = "".join(pairs)
    assert "ARD_1\tARH_2" in joined          # small duplication (was already used)
    assert "ARD_2\tARH_4" in joined          # larger independent duplication (was dropped)


def _run(d, out, species_a, extra=()):
    cmd = [sys.executable, "-m", "phylotracer.Phylo_Tracer", "HaploFinder",
           "--input_GF_list", f"{d}/gf.txt", "--input_imap", f"{d}/gene2sps.imap",
           "--input_sps_tree", f"{d}/sptree.nwk", "--species_a", species_a, "--species_b", "ARH",
           "--species_a_gff", f"{d}/{species_a}.gff", "--species_b_gff", f"{d}/ARH.gff",
           "--species_a_lens", f"{d}/{species_a}.lens", "--species_b_lens", f"{d}/ARH.lens",
           "--min_shared_pairs", "3", "--min_conv_pairs", "5", "--output_dir", str(out), *extra]
    p = subprocess.run(cmd, env=dict(os.environ, PYTHONPATH=REPO, PYTHONHASHSEED="0"), capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-2000:]
    rows = [l.rstrip("\n").split("\t") for l in open(out / "haplofinder_output.tsv") if not l.startswith("#")]
    header, rows = rows[0], rows[1:]
    return {h: i for i, h in enumerate(header)}, rows, p.stderr


def _zones(h, rows):
    z = collections.defaultdict(set)
    for r in rows:
        zid = r[h["Conversion_zone_id"]] if "Conversion_zone_id" in h else r[13]
        if zid != ".":
            z[zid].add(int(r[1].split("g")[-1]))
    return z


@pytest.fixture(params=["all_support_100", "low_dup_support_odd_loci"])
def he_block(tmp_path, request):
    # ARH chr03 genes 8-12 are A-derived (homoeologous exchange); loci 3 and 16 swapped.
    # The second variant lowers duplication support at odd normal loci so that
    # speciation pairs dominate and even the old projection score is confident,
    # which isolates the zone-scanning issue from the projection issue.
    classes = {(1, i): "he" for i in (8, 9, 10, 11, 12)}
    classes.update({(1, 3): "swap", (1, 16): "swap"})
    low = set()
    if request.param == "low_dup_support_odd_loci":
        low = {(c, i) for c in (1, 2) for i in range(1, 21) if i % 2 == 1 and classes.get((c, i), "normal") == "normal"}
    d = tmp_path / "data"
    build(str(d), classes=classes, low_dup_support=low)
    return d


def test_projection_is_confident_on_a_clean_allotetraploid(he_block, tmp_path):
    _, _, log = _run(he_block, tmp_path / "ard", "ARD")
    line = [l for l in log.splitlines() if "Projection inference result" in l][-1]
    assert "confident=True" in line


def test_zone_scanning_finds_the_planted_block_from_the_a_parent(he_block, tmp_path):
    h, rows, _ = _run(he_block, tmp_path / "ARD", "ARD")
    zones = _zones(h, rows)
    assert len(zones) == 1, zones
    (genes,) = zones.values()
    # the zone may extend to the nearest observed flanking locus (6, 14) when
    # the neighbouring loci have no pairs in the low-support variant
    assert genes <= set(range(6, 15)) and {9, 10, 11} <= genes


def test_no_false_zones_when_the_b_parent_is_species_a(he_block, tmp_path):
    # From the B parent the A-derived block has no ARI-ARH pairs at all (a gap,
    # not a signal island), so no zone is expected; the old code reported two
    # false zones spanning genes 4-15 here.
    h, rows, _ = _run(he_block, tmp_path / "ARI", "ARI")
    assert _zones(h, rows) == {}


def test_exchange_direction_marks_local_departures_not_whole_chromosomes(he_block, tmp_path):
    h, rows, _ = _run(he_block, tmp_path / "dir", "ARD")
    col = h.get("Homeologous_exchange_direction", 12)
    marked = [r for r in rows if r[col] != "."]
    assert marked, "no pair marked"
    assert len(marked) < len(rows) / 4
