"""Targeted tests for HaploFinder multi-reference panel support scale handling (P0-1)."""

from __future__ import annotations

import csv
import logging
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest
from ete3 import Tree

from phylotracer import Phylo_Tracer
from phylotracer.haplofinder_panel import extract, load_families, run_panel
from phylotracer.input_checks import InputError


def _write_text(path: Path, text: str) -> Path:
    path.write_text(text, encoding="utf-8")
    return path


def _make_panel_fixture(
    tmp_path: Path,
    tree_specs: list[tuple[str, str]],
    *,
    n_gff_genes: int = 8,
    include_tree_genes_in_gff: bool = True,
    min_shared_pairs: int = 5,
    extra_species_map: dict[str, str] | None = None,
) -> dict[str, Path | dict]:
    """Build a minimal 2-reference (R1, R2) + target (T) + outgroup (O) panel fixture."""
    work = tmp_path / "fixture"
    work.mkdir(parents=True, exist_ok=True)
    trees_dir = work / "trees"
    trees_dir.mkdir(exist_ok=True)

    sps_tree = _write_text(work / "sptree.nwk", "(O,(R1,(R2,T)));\n")

    species_map: dict[str, str] = {}
    r1_gff_lines, r2_gff_lines, t_gff_lines = [], [], []
    if include_tree_genes_in_gff:
        for i in range(1, n_gff_genes + 1):
            start = i * 100
            end = start + 50
            r1_gff_lines.append(f"chr1\tR1_{i}\t{start}\t{end}\t+\t{i}")
            r2_gff_lines.append(f"chr1\tR2_{i}\t{start}\t{end}\t+\t{i}")
            t_gff_lines.append(f"chr1A\tTA_{i}\t{start}\t{end}\t+\t{i}")
            t_gff_lines.append(f"chr1B\tTB_{i}\t{start}\t{end}\t+\t{i}")
            species_map[f"R1_{i}"] = "R1"
            species_map[f"R2_{i}"] = "R2"
            species_map[f"TA_{i}"] = "T"
            species_map[f"TB_{i}"] = "T"
            species_map[f"O_{i}"] = "O"
    else:
        # Valid GFF genes that do not overlap with the genes in the trees
        for i in range(1, n_gff_genes + 1):
            start = i * 100
            end = start + 50
            r1_gff_lines.append(f"chr1\tGR1_{i}\t{start}\t{end}\t+\t{i}")
            r2_gff_lines.append(f"chr1\tGR2_{i}\t{start}\t{end}\t+\t{i}")
            t_gff_lines.append(f"chr1A\tGTA_{i}\t{start}\t{end}\t+\t{i}")
            t_gff_lines.append(f"chr1B\tGTB_{i}\t{start}\t{end}\t+\t{i}")
            species_map[f"GR1_{i}"] = "R1"
            species_map[f"GR2_{i}"] = "R2"
            species_map[f"GTA_{i}"] = "T"
            species_map[f"GTB_{i}"] = "T"
        for i in range(1, n_gff_genes + 1):
            species_map[f"R1_{i}"] = "R1"
            species_map[f"R2_{i}"] = "R2"
            species_map[f"TA_{i}"] = "T"
            species_map[f"TB_{i}"] = "T"
            species_map[f"O_{i}"] = "O"

    if extra_species_map:
        species_map.update(extra_species_map)

    r1_gff = _write_text(work / "R1.gff", "\n".join(r1_gff_lines) + "\n")
    r2_gff = _write_text(work / "R2.gff", "\n".join(r2_gff_lines) + "\n")
    t_gff = _write_text(work / "T.gff", "\n".join(t_gff_lines) + "\n")
    r1_lens = _write_text(work / "R1.lens", f"chr1\t{n_gff_genes}\n")
    r2_lens = _write_text(work / "R2.lens", f"chr1\t{n_gff_genes}\n")
    t_lens = _write_text(work / "T.lens", f"chr1A\t{n_gff_genes}\nchr1B\t{n_gff_genes}\n")

    panel_tsv = _write_text(
        work / "panel.tsv",
        f"R1\t{r1_gff.name}\t{r1_lens.name}\nR2\t{r2_gff.name}\t{r2_lens.name}\n",
    )

    imap_lines = [f"{g}\t{sp}" for g, sp in sorted(species_map.items())]
    imap_path = _write_text(work / "gene2sps.imap", "\n".join(imap_lines) + "\n")

    gf_lines = []
    entries = []
    for fid, nwk in tree_specs:
        tpath = _write_text(trees_dir / f"{fid}.nwk", nwk.strip() + "\n")
        gf_lines.append(f"{fid}\t{tpath.relative_to(work)}")
        entries.append((fid, tpath))
    gf_list = _write_text(work / "gf.txt", "\n".join(gf_lines) + "\n")

    return {
        "work": work,
        "gf_list": gf_list,
        "imap": imap_path,
        "sps_tree": sps_tree,
        "panel": panel_tsv,
        "r1_gff": r1_gff,
        "r1_lens": r1_lens,
        "t_gff": t_gff,
        "t_lens": t_lens,
        "species": species_map,
        "entries": entries,
        "min_shared_pairs": min_shared_pairs,
    }


def _panel_args(
    fx: dict,
    out_dir: Path,
    *,
    evidence_support: str = "unknown",
    panel_support_scale: str = "auto",
    gd_support: float = 50,
    pair_support: float = 50,
    min_shared_pairs: int | None = None,
) -> SimpleNamespace:
    return SimpleNamespace(
        species_b="T",
        reference_panel=str(fx["panel"]),
        species_b_gff=str(fx["t_gff"]),
        species_b_lens=str(fx["t_lens"]),
        input_sps_tree=str(fx["sps_tree"]),
        input_imap=str(fx["imap"]),
        pair_support=pair_support,
        gd_support=gd_support,
        evidence_support=evidence_support,
        panel_support_scale=panel_support_scale,
        min_shared_pairs=min_shared_pairs if min_shared_pairs is not None else fx["min_shared_pairs"],
        min_conv_run=5,
        min_conv_pairs=10,
        panel_alignments=None,
        output_dir=str(out_dir),
        size=0.0005,
    )


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# ---------------------------------------------------------------------------
# 1. Auto mode per-tree behavior
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("kind", ["unknown", "bootstrap", "ufboot"])
def test_auto_only_01_is_ambiguous_for_unknown_bootstrap_ufboot(kind):
    species = {"O1": "O", "R1_1": "R1", "R2_1": "R2", "TA_1": "T", "TB_1": "T"}
    tree = Tree("(O1,((R1_1,TA_1)1,(R2_1,TB_1)0)1);", format=1)
    fam = extract(tree, species, "T", ["R1", "R2"], pair_cut=50, gd_cut=50, kind=kind, support_scale="auto")
    assert fam.scale_cue == "only_01"
    assert fam.label_counts == (0, 3, 0, 0, 0)
    assert all(v is None for v in fam.support.values())
    assert fam.raw == {}


@pytest.mark.parametrize("kind", ["posterior", "fasttree"])
def test_auto_only_01_preserves_unit_scaling_for_posterior_and_fasttree(kind):
    species = {"O1": "O", "R1_1": "R1", "R2_1": "R2", "TA_1": "T", "TB_1": "T"}
    tree = Tree("(O1,((R1_1,TA_1)1,(R2_1,TB_1)1)1);", format=1)
    fam = extract(tree, species, "T", ["R1", "R2"], pair_cut=50, gd_cut=50, kind=kind, support_scale="auto")
    assert fam.scale_cue == "only_01"
    assert fam.label_counts == (3, 0, 0, 0, 0)
    assert sorted(fam.support.values()) == [100.0, 100.0, 100.0]
    assert fam.raw == {
        ("R1_1", "TA_1"): "red",
        ("R2_1", "TB_1"): "red",
        ("R1_1", "TB_1"): "blue",
        ("R2_1", "TA_1"): "blue",
    }


@pytest.mark.parametrize("kind", ["unknown", "bootstrap", "ufboot", "posterior", "fasttree"])
def test_auto_unit_fraction_scales_to_percent_for_all_evidence_types(kind):
    species = {"O1": "O", "R1_1": "R1", "R2_1": "R2", "TA_1": "T", "TB_1": "T"}
    tree = Tree("(O1,((R1_1,TA_1)0.95,(R2_1,TB_1)1)0.80);", format=1)
    fam = extract(tree, species, "T", ["R1", "R2"], pair_cut=50, gd_cut=50, kind=kind, support_scale="auto")
    assert fam.scale_cue == "unit_fraction"
    assert fam.label_counts == (3, 0, 0, 0, 0)
    assert sorted(fam.support.values()) == [80.0, 95.0, 100.0]
    assert fam.raw[("R1_1", "TA_1")] == "red"
    assert fam.raw[("R2_1", "TB_1")] == "red"
    assert fam.raw[("R1_1", "TB_1")] == "blue"


def test_auto_percent_tree_reads_1_as_1_percent():
    species = {"O1": "O", "R1_1": "R1", "R2_1": "R2", "TA_1": "T", "TB_1": "T"}
    tree = Tree("(O1,((R1_1,TA_1)100,(R2_1,TB_1)1)95);", format=1)
    fam = extract(tree, species, "T", ["R1", "R2"], pair_cut=50, gd_cut=50, kind="unknown", support_scale="auto")
    assert fam.scale_cue == "percent"
    assert fam.label_counts == (3, 0, 0, 0, 0)
    assert sorted(fam.support.values()) == [1.0, 95.0, 100.0]
    # R1_1/TA_1 at 100 passes; R2_1/TB_1 at 1% fails; GD node fails because child is 1% < 50
    assert fam.raw == {("R1_1", "TA_1"): "red"}


# ---------------------------------------------------------------------------
# 2. Explicit scales (unit / percent) and evidence separation
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("kind", ["unknown", "bootstrap", "ufboot"])
def test_explicit_unit_resolves_only_01_without_ambiguity(kind):
    species = {"O1": "O", "R1_1": "R1", "R2_1": "R2", "TA_1": "T", "TB_1": "T"}
    tree = Tree("(O1,((R1_1,TA_1)1,(R2_1,TB_1)1)1);", format=1)
    fam = extract(tree, species, "T", ["R1", "R2"], pair_cut=50, gd_cut=50, kind=kind, support_scale="unit")
    assert fam.label_counts == (3, 0, 0, 0, 0)
    assert sorted(fam.support.values()) == [100.0, 100.0, 100.0]
    assert len(fam.raw) == 4


@pytest.mark.parametrize("bad_value", ["1.01", "2", "50", "100", "150", "-0.01", "-1"])
def test_explicit_unit_rejects_non_root_values_outside_0_to_1(bad_value):
    species = {"O1": "O", "R1_1": "R1", "R2_1": "R2", "TA_1": "T", "TB_1": "T"}
    tree = Tree(f"(O1,((R1_1,TA_1){bad_value},(R2_1,TB_1)1)1);", format=1)
    with pytest.raises(InputError, match="--panel_support_scale unit"):
        extract(tree, species, "T", ["R1", "R2"], pair_cut=50, gd_cut=50, kind="unknown", support_scale="unit")


def test_explicit_percent_treats_1_as_1_percent_and_decimals_as_percent():
    species = {"O1": "O", "R1_1": "R1", "R2_1": "R2", "TA_1": "T", "TB_1": "T"}
    tree = Tree("(O1,((R1_1,TA_1)1,(R2_1,TB_1)0.95)1);", format=1)

    fam_cut50 = extract(tree, species, "T", ["R1", "R2"], pair_cut=50, gd_cut=50, kind="unknown", support_scale="percent")
    assert fam_cut50.label_counts == (3, 0, 0, 0, 0)
    assert sorted(fam_cut50.support.values()) == [0.95, 1.0, 1.0]
    assert fam_cut50.raw == {}

    fam_cut1 = extract(tree, species, "T", ["R1", "R2"], pair_cut=1, gd_cut=1, kind="unknown", support_scale="percent")
    assert fam_cut1.raw == {("R1_1", "TA_1"): "red"}

    fam_cut2 = extract(tree, species, "T", ["R1", "R2"], pair_cut=2, gd_cut=2, kind="unknown", support_scale="percent")
    assert fam_cut2.raw == {}


def test_explicit_unit_does_not_elevate_unknown_evidence_to_high_singleton(tmp_path):
    # 7 background families + 1 focal family (F4) where TA_4 forms a complete quartet with R2_4
    specs = []
    for i in range(1, 9):
        if i == 4:
            nwk = f"(O_{i},(R1_{i},(R2_{i},(TA_{i},TB_{i})1)1)1);"
        else:
            nwk = f"(O_{i},((R1_{i},TA_{i})1,(R2_{i},TB_{i})1)1);"
        specs.append((f"F{i}", nwk))
    fx = _make_panel_fixture(tmp_path, specs)

    out_unknown = tmp_path / "out_unknown"
    run_panel(
        _panel_args(fx, out_unknown, evidence_support="unknown", panel_support_scale="unit"),
        fx["entries"],
    )
    rows_unknown = {r["Gene"]: r for r in _read_tsv(out_unknown / "haplofinder_output.tsv")}
    assert rows_unknown["TA_4"]["Status"] == "Candidate"
    assert rows_unknown["TA_4"]["Evidence"] == "Quartet"
    assert rows_unknown["TA_4"]["Confidence"] == "Moderate"
    assert rows_unknown["TA_4"]["Pattern"] == "Hint"

    out_ufboot = tmp_path / "out_ufboot"
    run_panel(
        _panel_args(fx, out_ufboot, evidence_support="ufboot", panel_support_scale="unit"),
        fx["entries"],
    )
    rows_ufboot = {r["Gene"]: r for r in _read_tsv(out_ufboot / "haplofinder_output.tsv")}
    assert rows_ufboot["TA_4"]["Status"] == "Candidate"
    assert rows_ufboot["TA_4"]["Evidence"] == "Quartet"
    assert rows_ufboot["TA_4"]["Confidence"] == "High"
    assert rows_ufboot["TA_4"]["Pattern"] == "Singleton"


def test_invalid_support_scale_raises_input_error():
    species = {"O1": "O", "R1_1": "R1", "TA_1": "T"}
    tree = Tree("(O1,(R1_1,TA_1)95);", format=1)
    with pytest.raises(InputError, match="--panel_support_scale"):
        extract(tree, species, "T", ["R1"], support_scale="bad")


# ---------------------------------------------------------------------------
# 3. Root label and leaf label exclusion
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("root_label", ["100", "150", "-5", "80/95", "root_text"])
def test_root_label_is_excluded_from_unit_check_auto_scale_and_counts(root_label):
    species = {"O1": "O", "R1_1": "R1", "R2_1": "R2", "TA_1": "T", "TB_1": "T"}
    tree = Tree(f"(O1,((R1_1,TA_1)0.9,(R2_1,TB_1)0.8)0.95){root_label};", format=1)

    fam_unit = extract(tree, species, "T", ["R1", "R2"], pair_cut=50, gd_cut=50, kind="unknown", support_scale="unit")
    assert fam_unit.label_counts == (3, 0, 0, 0, 0)
    assert sorted(fam_unit.support.values()) == [80.0, 90.0, 95.0]

    fam_auto = extract(tree, species, "T", ["R1", "R2"], pair_cut=50, gd_cut=50, kind="unknown", support_scale="auto")
    assert fam_auto.scale_cue == "unit_fraction"
    assert fam_auto.label_counts == (3, 0, 0, 0, 0)
    assert sorted(fam_auto.support.values()) == [80.0, 90.0, 95.0]


def test_leaf_numeric_or_compound_names_do_not_affect_support_scale():
    species = {"100": "O", "80/95": "R1", "TA_1": "T"}
    tree = Tree("(100,(80/95,TA_1)0.9);", format=1)

    fam_unit = extract(tree, species, "T", ["R1"], pair_cut=50, gd_cut=50, kind="unknown", support_scale="unit")
    assert fam_unit.label_counts == (1, 0, 0, 0, 0)
    assert list(fam_unit.support.values()) == [90.0]
    assert fam_unit.raw == {("80/95", "TA_1"): "red"}

    fam_auto = extract(tree, species, "T", ["R1"], pair_cut=50, gd_cut=50, kind="unknown", support_scale="auto")
    assert fam_auto.scale_cue == "unit_fraction"
    assert fam_auto.label_counts == (1, 0, 0, 0, 0)


# ---------------------------------------------------------------------------
# 4. Missing, double/compound, and invalid labels (no batch/tree pollution)
# ---------------------------------------------------------------------------


def test_missing_compound_and_invalid_labels_counted_without_polluting_valid_branches():
    species = {
        "O1": "O",
        "O2": "O",
        "R1_1": "R1",
        "R2_1": "R2",
        "TA_1": "T",
        "TB_1": "T",
        "TC_1": "T",
    }
    # Non-root internal nodes:
    # - (R1_1, TA_1)0.95 -> valid (95.0)
    # - (R2_1, TB_1)80/95 -> compound
    # - ((R1_1,TA_1)0.95, (R2_1,TB_1)80/95) -> missing ("")
    # - (O1, O2)150 -> invalid (>100)
    # - ((O1,O2)150, TC_1)abc -> invalid (non-numeric)
    tree = Tree("(((R1_1,TA_1)0.95,(R2_1,TB_1)80/95),((O1,O2)150,TC_1)abc);", format=1)
    fam = extract(tree, species, "T", ["R1", "R2"], pair_cut=50, gd_cut=50, kind="unknown", support_scale="auto")
    assert fam.scale_cue == "unit_fraction"
    assert fam.label_counts == (1, 0, 1, 1, 2)
    assert [v for v in fam.support.values() if v is not None] == [95.0]
    # The single illegal 150 did not turn 0.95 into 0.95%
    assert fam.raw == {("R1_1", "TA_1"): "red"}


def test_whitespace_label_counted_as_missing_and_compound_does_not_trip_unit_range():
    species = {"O1": "O", "R1_1": "R1", "R2_1": "R2", "TA_1": "T", "TB_1": "T"}
    tree = Tree("(O1,((R1_1,TA_1)0.9,(R2_1,TB_1)80/95)placeholder);", format=1)
    for node in tree.traverse():
        if node.name == "placeholder":
            node.name = "   "
    fam = extract(tree, species, "T", ["R1", "R2"], pair_cut=50, gd_cut=50, kind="unknown", support_scale="unit")
    assert fam.label_counts == (1, 0, 1, 1, 0)
    assert fam.raw == {("R1_1", "TA_1"): "red"}


# ---------------------------------------------------------------------------
# 5. Refusal rules (exit 2) vs valid low support / unprojectable / zero events
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "label_nwk",
    [
        "(O_1,((R1_1,TA_1)1,(R2_1,TB_1)1)1);",       # all 0/1 ambiguous under auto + unknown
        "(O_1,((R1_1,TA_1),(R2_1,TB_1)));",          # all missing
        "(O_1,((R1_1,TA_1)80/95,(R2_1,TB_1)90/99)85/95);",  # all compound
        "(O_1,((R1_1,TA_1)abc,(R2_1,TB_1)150)-5);",  # all invalid
    ],
)
def test_refuses_when_positive_cutoff_and_no_usable_support_leaves_no_outputs(tmp_path, label_nwk, monkeypatch):
    fx = _make_panel_fixture(tmp_path, [("F1", label_nwk)])
    out_dir = tmp_path / "refused_out"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "PhyloTracer",
            "HaploFinder",
            "--input_GF_list", str(fx["gf_list"]),
            "--input_imap", str(fx["imap"]),
            "--input_sps_tree", str(fx["sps_tree"]),
            "--species_b", "T",
            "--species_b_gff", str(fx["t_gff"]),
            "--species_b_lens", str(fx["t_lens"]),
            "--reference_panel", str(fx["panel"]),
            "--output_dir", str(out_dir),
        ],
    )
    with pytest.raises(SystemExit) as excinfo:
        Phylo_Tracer.main()
    assert excinfo.value.code == 2
    assert not (out_dir / "haplofinder_output.tsv").exists()
    assert not (out_dir / "haplofinder_pairs_dotplot.png").exists()
    assert not (out_dir / "haplofinder_pairs_dotplot.svg").exists()


def test_refuses_when_single_cutoff_positive_or_ambiguity_blocks_with_zero_raw_pairs(tmp_path):
    # F1 has a valid 100 branch on an outgroup split only (raw pairs = 0);
    # F2 has ambiguous 0/1 branches blocking its ref/target pairs (raw pairs = 0).
    specs = [
        ("F1", "(TA_1,(O_1,O_2)100);"),
        ("F2", "(O_3,((R1_2,TA_2)1,(R2_2,TB_2)1)1);"),
    ]
    fx = _make_panel_fixture(tmp_path, specs)
    with pytest.raises(InputError, match="--panel_support_scale"):
        load_families(fx["entries"], fx["species"], "T", ["R1", "R2"], pair_cut=50, gd_cut=0, kind="unknown")
    with pytest.raises(InputError, match="--panel_support_scale"):
        load_families(fx["entries"], fx["species"], "T", ["R1", "R2"], pair_cut=0, gd_cut=50, kind="unknown")


def test_zero_cutoffs_do_not_refuse_missing_or_ambiguous_support(tmp_path):
    specs = [
        ("F1", "(O_1,((R1_1,TA_1)1,(R2_1,TB_1)1)1);"),
        ("F2", "(O_2,((R1_2,TA_2),(R2_2,TB_2)));"),
    ]
    fx = _make_panel_fixture(tmp_path, specs)
    families = load_families(
        fx["entries"],
        fx["species"],
        "T",
        ["R1", "R2"],
        support_scale="auto",
        pair_cut=0,
        gd_cut=0,
        kind="unknown",
    )
    assert set(families) == {"F1", "F2"}
    assert len(families["F1"].raw) == 4
    assert len(families["F2"].raw) == 4


def test_valid_low_support_and_explicit_percent_on_01_do_not_raise(tmp_path, caplog):
    # Case A: valid low bootstrap values (20, 30) below cutoff 50
    specs_low = [(f"F{i}", f"(O_{i},((R1_{i},TA_{i})20,(R2_{i},TB_{i})30)25);") for i in range(1, 4)]
    fx_low = _make_panel_fixture(tmp_path / "low", specs_low)
    out_low = tmp_path / "out_low"
    with caplog.at_level(logging.INFO, logger="phylotracer.haplofinder_panel"):
        run_panel(
            _panel_args(fx_low, out_low, evidence_support="bootstrap", panel_support_scale="auto"),
            fx_low["entries"],
        )
    assert (out_low / "haplofinder_output.tsv").exists()
    assert (out_low / "haplofinder_pairs_dotplot.png").exists()
    assert (out_low / "haplofinder_pairs_dotplot.svg").exists()
    assert "valid low support" in caplog.text

    # Case B: all 0/1 trees with explicit --panel_support_scale percent (1 -> 1% < 50)
    caplog.clear()
    specs_01 = [(f"F{i}", f"(O_{i},((R1_{i},TA_{i})1,(R2_{i},TB_{i})1)1);") for i in range(1, 4)]
    fx_01 = _make_panel_fixture(tmp_path / "pct01", specs_01)
    out_01 = tmp_path / "out_01"
    with caplog.at_level(logging.INFO, logger="phylotracer.haplofinder_panel"):
        run_panel(
            _panel_args(fx_01, out_01, evidence_support="unknown", panel_support_scale="percent"),
            fx_01["entries"],
        )
    assert (out_01 / "haplofinder_output.tsv").exists()
    assert "valid low support" in caplog.text


def test_no_projectable_genes_explains_separately_and_does_not_raise(tmp_path, caplog):
    specs = [(f"F{i}", f"(O_{i},((R1_{i},TA_{i})95,(R2_{i},TB_{i})95)95);") for i in range(1, 7)]
    fx = _make_panel_fixture(tmp_path, specs, include_tree_genes_in_gff=False)
    out_dir = tmp_path / "out_unprojectable"
    with caplog.at_level(logging.INFO, logger="phylotracer.haplofinder_panel"):
        run_panel(_panel_args(fx, out_dir), fx["entries"])
    assert (out_dir / "haplofinder_output.tsv").exists()
    assert "raw_in_trees=24, gff_mapped=0, projected=0" in caplog.text
    assert "no projectable genes" in caplog.text


def test_genuine_zero_events_explains_separately_with_auditable_counts(tmp_path, caplog):
    specs = [(f"F{i}", f"(O_{i},((R1_{i},TA_{i})95,(R2_{i},TB_{i})95)95);") for i in range(1, 9)]
    fx = _make_panel_fixture(tmp_path, specs)
    out_dir = tmp_path / "out_zero_events"
    with caplog.at_level(logging.INFO, logger="phylotracer.haplofinder_panel"):
        run_panel(_panel_args(fx, out_dir), fx["entries"])
    rows = _read_tsv(out_dir / "haplofinder_output.tsv")
    assert len(rows) == 16
    assert all(r["Status"] == "Background" for r in rows)
    assert all(r["Event_ID"] == "." for r in rows)
    assert "Panel families: listed=8, eligible=8, target=8, usable_support=8, ambiguous_01=0" in caplog.text
    assert "raw_in_trees=32, gff_mapped=32, projected=32" in caplog.text
    assert "genuine zero-event result" in caplog.text


# ---------------------------------------------------------------------------
# 6. Mixed-cue batch summary (wheat/peanut style)
# ---------------------------------------------------------------------------


def test_mixed_cue_batch_logs_summary_and_handles_explicit_scales(tmp_path, caplog):
    # 6 trees with 100 (percent) + 2 trees with only 0/1
    specs = [
        (f"F{i}", f"(O_{i},((R1_{i},TA_{i})100,(R2_{i},TB_{i})100)100);")
        for i in range(1, 7)
    ] + [
        (f"F{i}", f"(O_{i},((R1_{i},TA_{i})1,(R2_{i},TB_{i})1)1);")
        for i in range(7, 9)
    ]
    fx = _make_panel_fixture(tmp_path, specs)

    with caplog.at_level(logging.INFO, logger="phylotracer.haplofinder_panel"):
        fams_auto = load_families(
            fx["entries"], fx["species"], "T", ["R1", "R2"], support_scale="auto", kind="unknown"
        )
    assert len(fams_auto) == 8
    assert "cues: >1=6, 0-1_decimal=0, only_01=2, no_numeric=0" in caplog.text
    assert "usable=18, ambiguous_01=6" in caplog.text
    assert "do not imply different tree-building methods" in caplog.text

    # Explicit unit rejects the 100 trees
    with pytest.raises(InputError, match="--panel_support_scale unit"):
        load_families(fx["entries"], fx["species"], "T", ["R1", "R2"], support_scale="unit", kind="unknown")

    # Explicit percent accepts all 8 trees; only_01 trees get 1% (0 raw pairs), percent trees get 100%
    fams_pct = load_families(
        fx["entries"], fx["species"], "T", ["R1", "R2"], support_scale="percent", kind="unknown"
    )
    assert sum(f.label_counts[1] for f in fams_pct.values()) == 0
    assert len(fams_pct["F7"].raw) == 0
    assert len(fams_pct["F1"].raw) == 4

    # Posterior + auto keeps existing conversion for only_01 trees
    fams_post = load_families(
        fx["entries"], fx["species"], "T", ["R1", "R2"], support_scale="auto", kind="posterior"
    )
    assert len(fams_post["F7"].raw) == 4
    assert len(fams_post["F1"].raw) == 4


# ---------------------------------------------------------------------------
# 7. Boundary checks
# ---------------------------------------------------------------------------


def test_numeric_and_cutoff_boundaries():
    species = {"O1": "O", "R1_1": "R1", "R2_1": "R2", "TA_1": "T", "TB_1": "T"}

    # Exact float boundary: 0.57 * 100 in IEEE-754 is 56.99999999999999 without rounding
    tree_fp = Tree("(O1,(R1_1,TA_1)0.57);", format=1)
    fam_fp = extract(tree_fp, species, "T", ["R1"], pair_cut=57, gd_cut=57, kind="unknown", support_scale="unit")
    assert list(fam_fp.support.values()) == [57.0]
    assert fam_fp.raw == {("R1_1", "TA_1"): "red"}

    # Exact 0.5 vs 50 pass, 0.499 vs 50 fail
    tree_half = Tree("(O1,((R1_1,TA_1)0.5,(R2_1,TB_1)0.499)0.5);", format=1)
    fam_half = extract(tree_half, species, "T", ["R1", "R2"], pair_cut=50, gd_cut=50, kind="unknown", support_scale="auto")
    assert fam_half.raw == {("R1_1", "TA_1"): "red"}

    # Exact 0.0 and 1.0 accepted in unit; 1.0001 and -0.0001 rejected
    tree_01 = Tree("(O1,((R1_1,TA_1)1.0,(R2_1,TB_1)0.0)1.0);", format=1)
    fam_01 = extract(tree_01, species, "T", ["R1", "R2"], pair_cut=50, gd_cut=50, kind="unknown", support_scale="unit")
    assert sorted(fam_01.support.values()) == [0.0, 100.0, 100.0]

    for bad in ("1.0001", "-0.0001"):
        t_bad = Tree(f"(O1,(R1_1,TA_1){bad});", format=1)
        with pytest.raises(InputError):
            extract(t_bad, species, "T", ["R1"], support_scale="unit")

    # 100.0 valid in percent/auto; 100.0001 invalid (does not crash)
    t_edge = Tree("(O1,((R1_1,TA_1)100.0,(R2_1,TB_1)100.0001)50);", format=1)
    fam_edge = extract(t_edge, species, "T", ["R1", "R2"], pair_cut=50, gd_cut=50, kind="unknown", support_scale="auto")
    assert fam_edge.label_counts == (2, 0, 0, 0, 1)
    assert fam_edge.raw == {("R1_1", "TA_1"): "red"}


# ---------------------------------------------------------------------------
# 8. Input order invariance
# ---------------------------------------------------------------------------


def test_input_order_invariance_for_mixed_batch_and_unit_rejection(tmp_path):
    specs = [
        ("F1", "(O_1,((R1_1,TA_1)100,(R2_1,TB_1)100)100);"),
        ("F2", "(O_2,((R1_2,TA_2)0.9,(R2_2,TB_2)0.85)0.95);"),
        ("F3", "(O_3,((R1_3,TA_3)1,(R2_3,TB_3)1)1);"),
        ("F4", "(O_4,((R1_4,TA_4),(R2_4,TB_4)80/95)90);"),
        ("F5", "(O_5,((R1_5,TA_5)95,(R2_5,TB_5)95)95);"),
        ("F6", "(O_6,((R1_6,TA_6)95,(R2_6,TB_6)95)95);"),
    ]
    fx = _make_panel_fixture(tmp_path, specs)
    fwd = list(fx["entries"])
    rev = list(reversed(fx["entries"]))

    out_fwd = tmp_path / "out_fwd"
    out_rev = tmp_path / "out_rev"
    run_panel(_panel_args(fx, out_fwd, min_shared_pairs=5), fwd)
    run_panel(_panel_args(fx, out_rev, min_shared_pairs=5), rev)
    assert (out_fwd / "haplofinder_output.tsv").read_text(encoding="utf-8") == (
        out_rev / "haplofinder_output.tsv"
    ).read_text(encoding="utf-8")

    # Deterministic first failing family under unit rejection regardless of input order
    with pytest.raises(InputError) as exc_fwd:
        load_families(fwd, fx["species"], "T", ["R1", "R2"], support_scale="unit")
    with pytest.raises(InputError) as exc_rev:
        load_families(rev, fx["species"], "T", ["R1", "R2"], support_scale="unit")
    assert str(exc_fwd.value) == str(exc_rev.value)
    assert str(exc_fwd.value).startswith("F1:")


# ---------------------------------------------------------------------------
# 9. Single-reference isolation and classify kwarg isolation
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("scale", ["unit", "percent"])
def test_single_reference_cli_rejects_panel_support_scale(tmp_path, monkeypatch, scale):
    fx = _make_panel_fixture(tmp_path, [("F1", "(O_1,((R1_1,TA_1)95,(R2_1,TB_1)95)95);")])
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "PhyloTracer",
            "HaploFinder",
            "--input_GF_list", str(fx["gf_list"]),
            "--input_imap", str(fx["imap"]),
            "--input_sps_tree", str(fx["sps_tree"]),
            "--species_a", "R1",
            "--species_b", "T",
            "--species_a_gff", str(fx["r1_gff"]),
            "--species_b_gff", str(fx["t_gff"]),
            "--species_a_lens", str(fx["r1_lens"]),
            "--species_b_lens", str(fx["t_lens"]),
            "--panel_support_scale", scale,
            "--output_dir", str(tmp_path / f"single_{scale}"),
        ],
    )
    with pytest.raises(SystemExit) as excinfo:
        Phylo_Tracer.main()
    assert excinfo.value.code == 2


def test_single_reference_mode_runs_unchanged_without_panel_options(tmp_path, monkeypatch):
    specs = [(f"F{i}", f"(O_{i},((R1_{i},TA_{i})95,(R2_{i},TB_{i})95)95);") for i in range(1, 7)]
    fx = _make_panel_fixture(tmp_path, specs)
    out_dir = tmp_path / "single_ok"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "PhyloTracer",
            "HaploFinder",
            "--input_GF_list", str(fx["gf_list"]),
            "--input_imap", str(fx["imap"]),
            "--input_sps_tree", str(fx["sps_tree"]),
            "--species_a", "R1",
            "--species_b", "T",
            "--species_a_gff", str(fx["r1_gff"]),
            "--species_b_gff", str(fx["t_gff"]),
            "--species_a_lens", str(fx["r1_lens"]),
            "--species_b_lens", str(fx["t_lens"]),
            "--output_dir", str(out_dir),
        ],
    )
    Phylo_Tracer.main()
    assert (out_dir / "haplofinder_output.tsv").exists()
    assert (out_dir / "haplofinder_pairs_dotplot.png").exists()
    assert (out_dir / "haplofinder_pairs_dotplot.svg").exists()


def test_panel_support_scale_is_not_passed_to_classify(tmp_path, monkeypatch):
    import phylotracer.haplofinder_patterns as hp

    specs = [(f"F{i}", f"(O_{i},((R1_{i},TA_{i})1,(R2_{i},TB_{i})1)1);") for i in range(1, 7)]
    fx = _make_panel_fixture(tmp_path, specs)
    seen_kwargs = {}
    orig_classify = hp.classify

    def _spy_classify(*args, **kwargs):
        seen_kwargs.update(kwargs)
        return orig_classify(*args, **kwargs)

    monkeypatch.setattr(hp, "classify", _spy_classify)
    out_dir = tmp_path / "out_spy"
    run_panel(_panel_args(fx, out_dir, panel_support_scale="unit"), fx["entries"])
    assert "panel_support_scale" not in seen_kwargs
    assert "support_scale" not in seen_kwargs
    assert seen_kwargs["pair_cut"] == 50
    assert seen_kwargs["gd_cut"] == 50
    assert seen_kwargs["kind"] == "unknown"
