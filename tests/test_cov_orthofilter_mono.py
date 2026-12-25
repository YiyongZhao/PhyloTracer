"""OrthoFilter_Mono: purity (legacy) and nested rules in process, helper functions by hand, figures.

Trees are built with ``lineage_tree``/``sptree`` of test_release_mono_nested: a T lineage
of k genes (a caterpillar) with one B gene placed next to T1, a B lineage of 9 more genes
and an outgroup O; lineage = first letter of the gene name, all supports 100.

Purity rule (dominant purity 0.9 fixed, --purity_cutoff 0.95): the T caterpillar holds k T
genes and one B gene. k = 12: 12/13 = 0.923 >= 0.9 makes it a dominant lineage and
0.923 < 0.95 removes the B gene. k = 5: 5/6 = 0.83 < 0.9, nothing is removed.
"""

import csv
import glob

import numpy as np
import pytest
from ete3 import Tree
from test_release_mono_nested import caterpillar, lineage_tree, sptree

import phylotracer.OrthoFilter_Mono as mono
from phylotracer.OrthoFilter_Mono import (
    collect_alien_lineage_candidates,
    collect_dominant_lineages,
    compute_gene_tree_depths,
    compute_species_tree_depths,
    get_species_tree_depth_for_set,
    normalize_values,
    score_alien_candidates,
    select_alien_tips_for_removal,
)

from _cov_helpers import figure_text, needs_qt, run, svg_texts
from _release_helpers import skipped_rows


def _write(d, trees, species_tree, support=100):
    d.mkdir(parents=True, exist_ok=True)
    genes = []
    lines = []
    for name, nwk in trees.items():
        t = Tree(nwk, format=0)
        for n in t.traverse():
            if not n.is_leaf():
                n.support = support
            n.dist = 0.1
        genes += t.get_leaf_names()
        (d / f"{name}.nwk").write_text(t.write(format=0) + "\n")
        lines.append(f"{name}\t{d / (name + '.nwk')}")
    (d / "gf.list").write_text("\n".join(lines) + "\n")
    (d / "imap").write_text("".join(f"{g}\t{g.split('_')[0]}\n" for g in genes))
    (d / "taxa").write_text("".join(f"{g}\t{g[0]}\n" for g in genes))
    (d / "sptree.nwk").write_text(species_tree + "\n")
    return set(genes)


def _mono(monkeypatch, d, *extra):
    return run(monkeypatch, d, "OrthoFilter_Mono", "--input_GF_list", "gf.list", "--input_imap", "imap",
               "--input_taxa", "taxa", "--input_sps_tree", "sptree.nwk", "--output_dir", "out", *extra)


def _result(d, name="GF1"):
    kept = set(Tree(open(glob.glob(str(d / "out" / "pruned_tree" / f"{name}*"))[0]).read().strip()).get_leaf_names())
    rows = list(csv.DictReader(open(d / "out" / "delete_gene" / f"{name}.delete_gene.tsv"), delimiter="\t"))
    return kept, rows


@pytest.mark.parametrize("k, removed", [(12, {"B9_g"}), (5, set())])
def test_purity_rule_removes_the_alien_only_in_a_dominant_lineage(tmp_path, monkeypatch, k, removed):
    genes = _write(tmp_path, {"GF1": lineage_tree(k)}, sptree())
    assert _mono(monkeypatch, tmp_path, "--method", "purity") == 0
    kept, rows = _result(tmp_path)
    assert genes - kept == removed
    assert [r["removed_tips_original"] for r in rows] == sorted(removed)
    if removed:
        row = rows[0]
        assert row["target_clade"] == "T"
        assert (row["dominant_root_leaf_count"], row["dominant_target_count"], row["dominant_total_count"]) == (
            "13", "12", "13")
        assert float(row["dominant_purity"]) == pytest.approx(12 / 13)
        assert row["candidate_type"] == "tip" and row["removal_rank"] == "1"


def test_purity_cutoff_decides_when_pruning_stops(tmp_path, monkeypatch):
    """12/13 = 0.923: a purity target of 0.92 is already met, so the B gene stays."""
    genes = _write(tmp_path, {"GF1": lineage_tree(12)}, sptree())
    assert _mono(monkeypatch, tmp_path, "--method", "purity", "--purity_cutoff", "0.92") == 0
    kept, rows = _result(tmp_path)
    assert kept == genes and rows == []


@pytest.mark.parametrize("support, removed", [(100, {"B9_g"}), (60, set())])
def test_nested_rule_needs_a_supported_split(tmp_path, monkeypatch, support, removed):
    genes = _write(tmp_path, {"GF1": lineage_tree(5)}, sptree(), support=support)
    assert _mono(monkeypatch, tmp_path) == 0
    kept, rows = _result(tmp_path)
    assert genes - kept == removed
    if removed:
        assert [(r["host_clade"], r["candidate_id"], r["candidate_type"], r["candidate_leaf_count"],
                 r["candidate_clades"], r["nesting_support"], r["round"], r["removed_flag"])
                for r in rows] == [("T", "B9_g", "tip", "1", "B", "100", "1", "1")]


def test_nested_clusters_are_reported_and_removed_on_request(tmp_path, monkeypatch):
    T = [f"T{i}_g" for i in range(6)]
    T[1] = f"({T[1]},(B8_g,B9_g))"
    tree = f"(({caterpillar(T)},{caterpillar([f'B{i}_g' for i in range(8)])}),O_g);"
    genes = _write(tmp_path / "report", {"GF1": tree}, sptree())
    assert _mono(monkeypatch, tmp_path / "report") == 0
    kept, rows = _result(tmp_path / "report")
    assert kept == genes
    assert [(r["candidate_type"], r["removed_flag"], r["removed_tips_original"]) for r in rows] == [
        ("cluster", "0", "B8_g,B9_g")]

    _write(tmp_path / "remove", {"GF1": tree}, sptree())
    assert _mono(monkeypatch, tmp_path / "remove", "--remove_clusters") == 0
    kept, rows = _result(tmp_path / "remove")
    assert genes - kept == {"B8_g", "B9_g"}
    assert [(r["candidate_type"], r["removed_flag"]) for r in rows] == [("cluster", "1")]


def test_one_failing_tree_is_skipped_and_its_partial_outputs_removed(tmp_path, monkeypatch):
    _write(tmp_path, {"GF1": lineage_tree(5), "GF2": lineage_tree(6)}, sptree())
    original = mono.prune_nested_genes

    def flaky(**kwargs):
        if kwargs["tre_ID"] == "GF2":
            raise RuntimeError("boom")
        return original(**kwargs)

    monkeypatch.setattr(mono, "prune_nested_genes", flaky)
    # an unexpected error gives exit code 1 unless the user accepts such skips
    assert _mono(monkeypatch, tmp_path) == 1
    (tmp_path / "out").rename(tmp_path / "strict_run")
    assert _mono(monkeypatch, tmp_path, "--skip_trees_with_errors") == 0
    rows = skipped_rows(tmp_path / "out" / "skipped_trees.tsv")
    assert [r["tree_id"] for r in rows] == ["GF2"] and "boom" in rows[0]["reason"]
    assert not (tmp_path / "out" / "delete_gene" / "GF2.delete_gene.tsv").exists()
    assert not glob.glob(str(tmp_path / "out" / "pruned_tree" / "GF2*"))
    kept, _ = _result(tmp_path, "GF1")
    assert "B9_g" not in kept


@needs_qt
@pytest.mark.parametrize("method", ["nested", "purity"])
def test_visual_before_and_after_show_the_removed_gene_only_before(tmp_path, monkeypatch, method):
    import xml.etree.ElementTree as ET

    k = 5 if method == "nested" else 12
    genes = _write(tmp_path, {"GF1": lineage_tree(k)}, sptree())
    assert _mono(monkeypatch, tmp_path, "--method", method, "--visual") == 0
    out = tmp_path / "out"
    text = figure_text(out / "visual" / "GF1")
    assert "GF1_before" in text and "GF1_after" in text
    # intermediate before/after files are removed
    for ext in ("png", "svg", "pdf"):
        assert not (out / f"GF1_before.{ext}").exists() and not (out / f"GF1_after.{ext}").exists()
    root = ET.parse(str(out / "visual" / "GF1.svg")).getroot()
    panels = [el for el in root if el.tag.endswith("g")]
    assert len(panels) == 2
    before_svg = tmp_path / "panel_before.svg"
    after_svg = tmp_path / "panel_after.svg"
    before_svg.write_text(ET.tostring(panels[0], encoding="unicode"), encoding="utf-8")
    after_svg.write_text(ET.tostring(panels[1], encoding="unicode"), encoding="utf-8")
    before = {t["text"]: t["fill"] for t in svg_texts(before_svg)}
    after = {t["text"]: t["fill"] for t in svg_texts(after_svg)}
    # leaf labels are "<lineage>_<gene>" in the lineage colour
    assert {f"{g[0]}_{g}" for g in genes} <= set(before)
    assert "B_B9_g" in before and "B_B9_g" not in after
    assert {f"{g[0]}_{g}" for g in genes if g != "B9_g"} <= set(after)
    assert before["T_T0_g"] == mono.stable_color_for_label("T")
    assert before["B_B9_g"] == mono.stable_color_for_label("B")


# ---------------------------------------------------------------- helpers by hand

def test_normalize_values():
    assert normalize_values([]) == []
    assert normalize_values([3, 3]) == [0.0, 0.0]
    assert normalize_values([1, 2, 3]) == [0.0, 0.5, 1.0]


def test_species_tree_depth_of_a_species_set():
    sp = Tree("((A,B),(C,D));")
    depths = compute_species_tree_depths(sp)
    cache = {}
    assert get_species_tree_depth_for_set(sp, depths, {"A"}, cache) == 2
    assert get_species_tree_depth_for_set(sp, depths, {"A", "B"}, cache) == 1
    assert get_species_tree_depth_for_set(sp, depths, {"A", "C"}, cache) == 0
    assert get_species_tree_depth_for_set(sp, depths, set(), cache) == 0
    assert get_species_tree_depth_for_set(sp, depths, {"Z"}, cache) == 0  # unknown species
    assert cache[frozenset({"A", "B"})] == 1


GENE = Tree("((((t1,t2),(t3,a1))X,t4)Y,(o1,o2));", format=1)
CLADE = {"t1": "T", "t2": "T", "t3": "T", "t4": "T", "a1": "A", "o1": "O", "o2": "O"}


def test_dominant_lineages_are_maximal_pure_enough_nodes():
    # Y = (((t1,t2),(t3,a1)),t4): 4 T of 5 = 0.8
    assert [n.name for n in collect_dominant_lineages(GENE, CLADE, "T", 0.75)] == ["Y"]
    # at 0.9 only (t1,t2) qualifies; (t3,a1) and t4 hold one T gene each
    found = collect_dominant_lineages(GENE, CLADE, "T", 0.9)
    assert [sorted(n.get_leaf_names()) for n in found] == [["t1", "t2"]]
    assert collect_dominant_lineages(GENE, CLADE, "A", 0.5) == []


def test_alien_candidates_are_monophyletic_groups_or_single_tips():
    t = Tree("((((t1,a1),(a2,a3)),(t2,b1)),(t3,b2));")
    clades = {"t1": "T", "t2": "T", "t3": "T", "a1": "A", "a2": "A", "a3": "A", "b1": "B", "b2": "B"}
    cands = collect_alien_lineage_candidates(t, clades, "T")
    # A is not monophyletic (a1 sits with t1): three tips; B likewise: two tips
    assert sorted(c.name for c in cands) == ["a1", "a2", "a3", "b1", "b2"]
    # a monophyletic alien group is one candidate, its MRCA
    mono_t = Tree("((t1,t2),(a1,a2));")
    (cand,) = collect_alien_lineage_candidates(mono_t, clades, "T")
    assert sorted(cand.get_leaf_names()) == ["a1", "a2"]


def test_alien_scores_by_hand():
    """Dominant root Y (leaves t1 t2 t3 a1 t4), one alien a1.

    Species tree ((((S1,S2),S3),SA),SO): target species S1-S3 have their MRCA at depth 2,
    with SA at depth 1: phylo distance 1. a1 is 3 nodes below Y: deep variation 3.
    Coverage 1/5. One candidate: normalised terms 0 (combined score 0) and scaled terms 1,
    removal score -log10(0.2 + 1e-4).
    """
    gene = GENE.copy()
    root = gene & "Y"
    voucher = {"t1": "S1", "t2": "S2", "t3": "S3", "t4": "S1", "a1": "SA", "o1": "SO", "o2": "SO"}
    sp = Tree("((((S1,S2),S3),SA),SO);")
    scores = score_alien_candidates([gene & "a1"], root, CLADE, voucher, sp, compute_species_tree_depths(sp), {},
                                    compute_gene_tree_depths(gene), "T")
    (s,) = scores
    assert s["leaf_names"] == ["a1"]
    assert (s["phylo_distance"], s["alien_deepvar"]) == (1, 3)
    assert s["alien_coverage"] == pytest.approx(0.2)
    assert s["combined_score"] == 0
    assert s["removal_score"] == pytest.approx(-np.log10(0.2001))
    assert s["removal_rank"] == 1


def test_removal_selection_stops_at_the_purity_target_and_the_cap():
    t = Tree("(((t1,t2),(t3,a1)),((t4,t5),(b1,t6)));")
    clades = {f"t{i}": "T" for i in range(1, 7)} | {"a1": "A", "b1": "B"}
    scores = [
        {"leaf_names": ["a1"], "combined_score": 0.5, "removal_rank": 1},
        {"leaf_names": ["b1"], "combined_score": 0.9, "removal_rank": 2},
    ]
    # 6/8 = 0.75; removing one alien gives 6/7 = 0.857, both 1.0
    assert select_alien_tips_for_removal(scores, t, clades, "T", 0.85, 0.5) == {"a1"}
    assert select_alien_tips_for_removal(scores, t, clades, "T", 0.95, 0.5) == {"a1", "b1"}
    # cap: int(0.2 * 8) = 1 tip
    assert select_alien_tips_for_removal(scores, t, clades, "T", 0.95, 0.2) == {"a1"}
    # remaining tree budget of 0 tips still allows nothing
    assert select_alien_tips_for_removal(scores, t, clades, "T", 0.95, 0.5, max_remove_total=0) == set()
    # without ranks the higher combined score goes first
    legacy = [{k: v for k, v in s.items() if k != "removal_rank"} for s in scores]
    assert select_alien_tips_for_removal(legacy, t, clades, "T", 0.85, 0.5) == {"b1"}


def test_unknown_method_is_refused():
    with pytest.raises(ValueError, match="method must be"):
        mono.prune_main_Mono({}, {}, Tree("(A,B);"), 0.95, 0.5, {}, {}, method="other")
