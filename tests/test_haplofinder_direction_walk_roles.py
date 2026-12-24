"""HaploFinder external-review items M11-M13 (5_revision/53_ilscheck_haplofinder_fixes).

- M11: Homeologous_exchange_direction was written for single gene pairs and, without a projection,
  from chromosome numbers; now only signal pairs inside a candidate exchange zone of a projected
  chromosome pair get a direction (segment-level evidence).
- M12: the subgenome walk used nodes inserted by polytomy resolution, so the answer for a polytomy
  holding the hybrid and both parents depended on the input order; correct is unassigned.
- M13: warning (not error) when the polyploid is given as --species_a.
"""

import itertools
import logging
import os
import subprocess
import sys

import pytest

sys.path.insert(0, os.path.dirname(__file__))
from _simhaplo import build  # noqa: E402

from phylotracer.HaploFinder import process_gd_result, write_unified_output

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))


# ---------------------------------------------------------------- M11
def _direction(tmp_path, projection_map, zone_ids, raw):
    gff1 = {"a1": ["chr01", 1, 10], "a2": ["chr01", 20, 30]}
    gff2 = {"b1": ["chr11", 1, 10], "b2": ["chr11", 20, 30]}
    lines = [f"a1\tb1\t{raw}\n", f"a2\tb2\t{raw}\n"]
    zones = [{"gene1": g1, "gene2": g2, "zone_id": 1, "contig1": "chr01", "contig2": "chr11", "blue_run": 5}
             for g1, g2 in zone_ids]
    out = tmp_path / "t.tsv"
    write_unified_output(lines, {}, [], zones, gff1, gff2, "SA", "SB", output_path=str(out),
                         projection_map=projection_map)
    rows = [l.rstrip("\n").split("\t") for l in open(out) if not l.startswith("#")]
    h = {c: i for i, c in enumerate(rows[0])}
    return {r[0]: r[h["Homeologous_exchange_direction"]] for r in rows[1:]}


def test_no_projection_gives_no_direction(tmp_path):
    # chr01 / chr11 with 10 chromosomes per subgenome looked "cross-subgenome" to the old number rule (A_to_B)
    assert _direction(tmp_path, {}, [], "red") == {"a1": ".", "a2": "."}
    assert _direction(tmp_path, {("chr01", "chr11"): "ambiguous"}, [("a1", "b1")], "red") == {"a1": ".", "a2": "."}


def test_single_pair_against_the_background_gives_no_direction(tmp_path):
    assert _direction(tmp_path, {("chr01", "chr11"): "primary"}, [], "blue") == {"a1": ".", "a2": "."}
    assert _direction(tmp_path, {("chr01", "chr11"): "homeologous"}, [], "red") == {"a1": ".", "a2": "."}


def test_direction_only_inside_a_zone(tmp_path):
    zone = [("a1", "b1")]
    # subgenomes named by their parents (Duet R3-11): species_a SA, the other one "other" (not named here)
    assert _direction(tmp_path, {("chr01", "chr11"): "primary"}, zone, "blue") == {"a1": "other_to_SA", "a2": "."}
    assert _direction(tmp_path, {("chr01", "chr11"): "homeologous"}, zone, "red") == {"a1": "SA_to_other", "a2": "."}
    # background-colour flank pair of a zone: no direction
    assert _direction(tmp_path, {("chr01", "chr11"): "primary"}, zone, "red") == {"a1": ".", "a2": "."}


# ---------------------------------------------------------------- M12
@pytest.mark.parametrize("order", list(itertools.permutations(["ARI_1", "ARH_1", "ARD_1"])))
def test_polytomy_with_hybrid_and_both_parents_is_unassigned(tmp_path, order):
    nw = f"(({order[0]}:1,{order[1]}:1,{order[2]}:1)100:1,OUT_1:1);"
    (tmp_path / "t.nwk").write_text(nw + "\n")
    (tmp_path / "gf.txt").write_text(f"t\t{tmp_path / 't.nwk'}\n")
    (tmp_path / "imap").write_text("".join(f"{g}_1\t{g}\n" for g in ("ARD", "ARH", "ARI", "OUT")))
    (tmp_path / "sp.nwk").write_text("(((ARH,ARI),ARD),OUT);\n")
    _, _, sub = process_gd_result(str(tmp_path / "gf.txt"), str(tmp_path / "imap"), str(tmp_path / "sp.nwk"),
                                  "ARD", "ARH", 50, 50, parental_sps=["ARD", "ARI"], hyb_sps="ARH")
    assert "ARH_1" not in sub


@pytest.mark.parametrize("nw, label", [
    ("((ARI_1:1,(ARH_1:1,ARD_1:1)100:1)100:1,OUT_1:1);", "A"),
    ("((ARD_1:1,(ARI_1:1,ARH_1:1)100:1)100:1,OUT_1:1);", "B"),
])
def test_resolved_sister_is_still_assigned(tmp_path, nw, label):
    (tmp_path / "t.nwk").write_text(nw + "\n")
    (tmp_path / "gf.txt").write_text(f"t\t{tmp_path / 't.nwk'}\n")
    (tmp_path / "imap").write_text("".join(f"{g}_1\t{g}\n" for g in ("ARD", "ARH", "ARI", "OUT")))
    (tmp_path / "sp.nwk").write_text("(((ARH,ARI),ARD),OUT);\n")
    _, _, sub = process_gd_result(str(tmp_path / "gf.txt"), str(tmp_path / "imap"), str(tmp_path / "sp.nwk"),
                                  "ARD", "ARH", 50, 50, parental_sps=["ARD", "ARI"], hyb_sps="ARH")
    assert sub["ARH_1"] == label


@pytest.mark.parametrize("parents", ["AB", "ABC", "ABCD"])
def test_subgenome_log_counts_all_labels_and_conflicts(tmp_path, caplog, parents):
    # H_x has conflicting sisters across trees. Each other H gene has one consistent parent.
    (tmp_path / "imap").write_text("H_x\tH\nO_1\tO\n" + "".join(
        f"{p}_1\t{p}\nH_{p}\tH\n" for p in parents
    ))
    species = "H"
    for p in parents:
        species = f"({species},{p})"
    (tmp_path / "sp.nwk").write_text(f"({species},O);\n")
    families = []
    for sister in ("A", "B"):
        tree = None
        for p in parents:
            hybrid = f"(H_{p},H_x)99" if p == sister else f"H_{p}"
            pair = f"({p}_1,{hybrid})99"
            tree = pair if tree is None else f"({tree},{pair})99"
        path = tmp_path / f"{sister}.nwk"
        path.write_text(f"({tree},O_1);\n")
        families.append(f"{sister}\t{path}\n")
    (tmp_path / "gf.txt").write_text("".join(families))

    with caplog.at_level(logging.INFO, logger="phylotracer.HaploFinder"):
        _, _, sub = process_gd_result(str(tmp_path / "gf.txt"), str(tmp_path / "imap"), str(tmp_path / "sp.nwk"),
                                      "A", "H", 50, 50, parental_sps=list(parents), hyb_sps="H")
    assert sub["H_x"] == "unknown"
    assert {sub[f"H_{p}"] for p in parents} == set(parents)
    assert f"Subgenome assigned to {len(parents)} H genes (1 unresolved)" in caplog.messages


# ---------------------------------------------------------------- M13
def _cli(d, out, species_a, species_b):
    cmd = [sys.executable, "-m", "phylotracer.Phylo_Tracer", "HaploFinder",
           "--input_GF_list", f"{d}/gf.txt", "--input_imap", f"{d}/gene2sps.imap",
           "--input_sps_tree", f"{d}/sptree.nwk", "--species_a", species_a, "--species_b", species_b,
           "--species_a_gff", f"{d}/{species_a}.gff", "--species_b_gff", f"{d}/{species_b}.gff",
           "--species_a_lens", f"{d}/{species_a}.lens", "--species_b_lens", f"{d}/{species_b}.lens",
           "--output_dir", str(out)]
    p = subprocess.run(cmd, env=dict(os.environ, PYTHONPATH=REPO, PYTHONHASHSEED="0", QT_QPA_PLATFORM="offscreen"),
                       capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-2000:]
    return p.stderr


def test_warning_when_the_polyploid_is_species_a(tmp_path):
    d = tmp_path / "data"
    build(str(d))
    assert "the polyploid looks like --species_a" in _cli(d, tmp_path / "inv", "ARH", "ARD")
    assert "the polyploid looks like --species_a" not in _cli(d, tmp_path / "ok", "ARD", "ARH")


def test_warning_when_hyb_sps_is_species_a(tmp_path, caplog):
    nw = "((ARI_1:1,(ARH_1:1,ARD_1:1)100:1)100:1,OUT_1:1);"
    (tmp_path / "t.nwk").write_text(nw + "\n")
    (tmp_path / "gf.txt").write_text(f"t\t{tmp_path / 't.nwk'}\n")
    (tmp_path / "imap").write_text("".join(f"{g}_1\t{g}\n" for g in ("ARD", "ARH", "ARI", "OUT")))
    (tmp_path / "sp.nwk").write_text("(((ARH,ARI),ARD),OUT);\n")
    with caplog.at_level(logging.WARNING, logger="phylotracer.HaploFinder"):
        process_gd_result(str(tmp_path / "gf.txt"), str(tmp_path / "imap"), str(tmp_path / "sp.nwk"),
                          "ARH", "ARD", 50, 50, parental_sps=["ARD", "ARI"], hyb_sps="ARH")
    assert any("--hyb_sps ARH is also --species_a" in m for m in caplog.messages)
