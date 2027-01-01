"""Invariance and plotting regression tests for HaploFinder performance and figure updates."""

from __future__ import annotations

import os
from pathlib import Path

import pytest
from matplotlib.collections import EllipseCollection
from matplotlib.figure import Figure

import phylotracer.HaploFinder as hf
from phylotracer import (
    annotate_gene_tree,
    gene_id_transfer,
    get_species_set,
    infer_support_scale,
    read_and_return_dict,
    read_phylo_tree,
    rename_input_tre,
)
from phylotracer.haplofinder_panel import Genome, plot as panel_plot

REPO = Path(__file__).resolve().parent.parent
EXAMPLE_DIR = REPO / "example_data" / "17_Haplofinder"


def _legacy_collect_for_tree(
    tree, sp1, sp2, new2gene, support, pair_support, processed_lines, written_results,
    allowed_sides=None,
):
    """Reference implementation using ete3.get_descendant_evol_events directly."""
    scale = infer_support_scale(tree)
    common_ancestor = hf._ancestor_finder(tree)
    events = tree.get_descendant_evol_events()

    dup_nodes = []
    for event in events:
        if event.etype != "D":
            continue
        dup_node = common_ancestor(set(event.in_seqs) | set(event.out_seqs))
        if not hf._supported(dup_node, support, scale):
            continue
        children = dup_node.get_children()
        if len(children) != 2:
            continue
        if not (hf._supported(children[0], support, scale) and hf._supported(children[1], support, scale)):
            continue
        sp_set = get_species_set(dup_node)
        if sp1 in sp_set and sp2 in sp_set:
            dup_nodes.append(dup_node)

    kept = []
    for node in sorted(dup_nodes, key=lambda x: (len(x), sorted(x.get_leaf_names()))):
        if len(get_species_set(node)) == 1:
            continue
        leaves = set(node.get_leaf_names())
        if any(leaves & set(k.get_leaf_names()) for k in kept):
            continue
        kept.append(node)

    sp1_side, sp2_side = allowed_sides if allowed_sides is not None else (None, None)
    for event in events:
        if event.etype != "S":
            continue
        spec_node = common_ancestor(set(event.in_seqs) | set(event.out_seqs))
        children = spec_node.get_children()
        if len(children) < 2:
            continue
        for i, ci in enumerate(children):
            sp_i = get_species_set(ci)
            if sp1 not in sp_i or (allowed_sides is not None and not (sp_i <= sp1_side)):
                continue
            g1_list = [l for l in ci.get_leaf_names() if l.split("_")[0] == sp1]
            for j, cj in enumerate(children):
                if i == j:
                    continue
                sp_j = get_species_set(cj)
                if sp2 not in sp_j or (allowed_sides is not None and not (sp_j <= sp2_side)):
                    continue
                g2_list = [l for l in cj.get_leaf_names() if l.split("_")[0] == sp2]
                for g1, g2 in hf.generate_combinations(g1_list, g2_list):
                    pair_node = common_ancestor([g1, g2])
                    if hf._supported(pair_node, pair_support, scale):
                        token = f"S:{g1}-{g2}"
                        if token not in written_results:
                            processed_lines.append(f"{new2gene[g1]}\t{new2gene[g2]}\tred\n")
                            written_results.add(token)

    return kept


def test_single_pass_tree_cache_matches_legacy_on_example_subset(tmp_path):
    """Optimized process_gd_result produces bit-identical lines, sources, and TSV on 30 example trees."""
    gf_lines = (EXAMPLE_DIR / "gf.txt").read_text(encoding="utf-8").splitlines()[:30]
    subset_gf = tmp_path / "gf30.txt"
    resolved_lines = []
    for line in gf_lines:
        tid, rel_path = line.split("\t", 1)
        resolved_lines.append(f"{tid}\t{EXAMPLE_DIR / rel_path}")
    subset_gf.write_text("\n".join(resolved_lines) + "\n", encoding="utf-8")

    imap = str(EXAMPLE_DIR / "gene2sps.imap")
    sptree = str(EXAMPLE_DIR / "sptree.nwk")

    opt_lines, opt_src, opt_sub = hf.process_gd_result(
        str(subset_gf), imap, sptree, "ard", "arh", 50, 50
    )

    # Reference computation via legacy get_descendant_evol_events path
    gene2new, new2gene, _, taxa2voucher = gene_id_transfer(imap)
    sp1, sp2 = taxa2voucher["ard"], taxa2voucher["arh"]
    renamed_sp = rename_input_tre(read_phylo_tree(sptree), taxa2voucher)
    allowed_sides = hf._speciation_lca_sides(renamed_sp, sp1, sp2)
    ref_lines, ref_src, written = [], {}, set()
    for tid, tpath in read_and_return_dict(str(subset_gf)).items():
        t0 = read_phylo_tree(tpath)
        if not hf.eligible_haplo_tree(t0, tid, tpath):
            continue
        hf.resolve_polytomy_marking_new_nodes(t0)
        t0.sort_descendants()
        t1 = rename_input_tre(t0, gene2new)
        sps = get_species_set(t1)
        if len(sps) == 1 or (len(sps) == 2 and not {sp1, sp2}.issubset(sps)):
            continue
        annotate_gene_tree(t1, renamed_sp)
        kept = _legacy_collect_for_tree(
            t1, sp1, sp2, new2gene, 50, 50, ref_lines, written, allowed_sides=allowed_sides
        )
        for line in ref_lines:
            parts = line.strip().split("\t")
            key = (parts[0], parts[1], parts[2])
            if key not in ref_src:
                ref_src[key] = "S"
        for dup_node in kept:
            if len(dup_node.get_leaf_names()) < 3:
                continue
            c1, c2 = dup_node.get_children()
            s1, s2 = get_species_set(c1), get_species_set(c2)
            if not ((sp1 in s1 or sp2 in s1) and (sp1 in s2 or sp2 in s2)):
                continue
            for g1, g2 in hf.get_ortholog_pairs_by_species(dup_node, sp1, sp2):
                token = f"D:{g1}-{g2}"
                if token not in written:
                    ga, gb = new2gene[g1], new2gene[g2]
                    ref_lines.append(f"{ga}\t{gb}\tblue\t.\n")
                    ref_src[(ga, gb, "blue")] = "D_cross"
                    written.add(token)

    assert opt_lines == ref_lines
    assert opt_src == ref_src
    assert opt_sub == {}


def test_optimized_process_gd_result_handles_nested_gd_polytomy_and_subgenome(tmp_path):
    """Nested GDs, polytomy resolution, missing parent, and subgenome assignment stay exact."""
    trees = {
        "T1": "((((PA_1:0.1,HY_1:0.1)100:0.1,(PB_1:0.1,HY_2:0.1)100:0.1)100:0.1,"
              "((PA_2:0.1,HY_3:0.1)100:0.1,(PB_2:0.1,HY_4:0.1)100:0.1)100:0.1)100:0.1,OUT_1:0.5);",
        "T2": "((PA_3:0.1,PB_3:0.1,HY_5:0.1)100:0.1,OUT_2:0.5);",
        "T3": "((PA_4:0.1,HY_6:0.1)100:0.1,OUT_3:0.5);",  # missing PB -> unscanned
        "T4": "((PB_4:0.1,HY_7:0.1)100:0.1,OUT_4:0.5);",  # missing PA -> skipped for pairs, no subgenome
    }
    genes = sorted({
        f"{sp}_{i}"
        for sp, mx in (("PA", 4), ("PB", 4), ("HY", 7), ("OUT", 4))
        for i in range(1, mx + 1)
    })
    (tmp_path / "imap").write_text("".join(f"{g}\t{g.split('_')[0]}\n" for g in genes), encoding="utf-8")
    (tmp_path / "sp.nwk").write_text("(((HY,PB),PA),OUT);\n", encoding="utf-8")
    gf_rows = []
    for tid, nwk in trees.items():
        p = tmp_path / f"{tid}.nwk"
        p.write_text(nwk + "\n", encoding="utf-8")
        gf_rows.append(f"{tid}\t{p}")
    (tmp_path / "gf.txt").write_text("\n".join(gf_rows) + "\n", encoding="utf-8")

    unscanned = set()
    eligible = set()
    lines, src, sub = hf.process_gd_result(
        str(tmp_path / "gf.txt"),
        str(tmp_path / "imap"),
        str(tmp_path / "sp.nwk"),
        "PA",
        "HY",
        50,
        50,
        parental_sps=["PA", "PB"],
        hyb_sps="HY",
        unscanned_pairs=unscanned,
        eligible_tree_ids=eligible,
    )

    assert eligible == {"T1", "T2", "T3", "T4"}
    assert unscanned == {("PA_4", "HY_6")}
    assert sub == {"HY_1": "A", "HY_2": "B", "HY_3": "A", "HY_4": "B"}
    assert ("PA_1", "HY_1", "red") in src and src[("PA_1", "HY_1", "red")] == "S"
    assert ("PA_1", "HY_2", "blue") in src and src[("PA_1", "HY_2", "blue")] == "D_cross"
    assert ("PA_2", "HY_3", "red") in src and ("PA_2", "HY_4", "blue") in src
    assert len(lines) == 5


def test_single_ref_polyploid_dotplot_pure_vector_and_no_image_tag(tmp_path, monkeypatch):
    """Wheat-like 14x21 chromosomes with 3000 pairs render pure-vector PNG+SVG with legend."""
    donors = [f"{i}{s}" for i in range(1, 8) for s in "AB"]
    targets = [f"{i}{s}" for i in range(1, 8) for s in "ABD"]
    n_genes = 150

    gff_a_rows, gff_b_rows, pairs = [], [], []
    for c in donors:
        for i in range(1, n_genes + 1):
            gff_a_rows.append(f"{c}\tA_{c}_{i}\t{i * 100}\t{i * 100 + 50}\t+\t{i}\n")
    for c in targets:
        for i in range(1, n_genes + 1):
            gff_b_rows.append(f"{c}\tB_{c}_{i}\t{i * 100}\t{i * 100 + 50}\t+\t{i}\n")

    # 3000+ pairs across primary and homeologous chromosomes
    for idx in range(1, 8):
        for ds in "AB":
            for ts in "ABD":
                col = "red" if ds == ts else "blue"
                limit = 80 if ds == ts else 70
                for g in range(1, limit + 1):
                    pairs.append(f"A_{idx}{ds}_{g}\tB_{idx}{ts}_{g}\t{col}\n")

    gff_a = tmp_path / "TTUR.gff"
    gff_b = tmp_path / "TAES.gff"
    lens_a = tmp_path / "TTUR.lens"
    lens_b = tmp_path / "TAES.lens"
    gff_a.write_text("".join(gff_a_rows), encoding="utf-8")
    gff_b.write_text("".join(gff_b_rows), encoding="utf-8")
    lens_a.write_text("".join(f"{c}\t{n_genes}\n" for c in donors), encoding="utf-8")
    lens_b.write_text("".join(f"{c}\t{n_genes}\n" for c in targets), encoding="utf-8")

    captured = {}
    orig_save = Figure.savefig

    def _capture_save(self, name, *args, **kwargs):
        if str(name).endswith(".svg"):
            captured["collections"] = [c for ax in self.axes for c in ax.collections]
            captured["legends"] = list(self.legends)
        return orig_save(self, name, *args, **kwargs)

    monkeypatch.setattr(Figure, "savefig", _capture_save)

    hf.generate_dotplot(
        str(gff_a),
        str(gff_b),
        str(lens_a),
        str(lens_b),
        pairs,
        "TTUR",
        "TAES",
        "wheat_test",
        output_dir=str(tmp_path),
    )

    png_path = tmp_path / "wheat_test_dotplot.png"
    svg_path = tmp_path / "wheat_test_dotplot.svg"
    assert png_path.read_bytes().startswith(b"\x89PNG\r\n\x1a\n")
    svg_content = svg_path.read_text(encoding="utf-8")
    assert "<svg" in svg_content
    assert "<image" not in svg_content
    assert "TTUR" in svg_content and "TAES" in svg_content
    assert any(isinstance(c, EllipseCollection) for c in captured["collections"])
    assert len(captured["legends"]) == 1
    red, blue = captured["legends"][0].get_lines()
    assert (red.get_markersize(), blue.get_markersize()) == pytest.approx((6.0, 9.0))
    assert (blue.get_alpha(), red.get_alpha()) == (0.65, 0.85)


def test_panel_plot_pure_vector_no_image_and_anchored_ticks(tmp_path, monkeypatch):
    """Panel plot writes pure-vector PNG+SVG without <image> and anchors rotated x-ticks."""
    n_chr = 12
    n_genes = 20
    refs = ["REF_A", "REF_B", "REF_C"]
    target = "HYB"

    genomes = {}
    for sp in refs:
        genes = {
            f"{sp}_c{c}_g{g}": [f"chr{c:02d}", g * 100, g * 100 + 50, "+", g]
            for c in range(1, n_chr + 1)
            for g in range(1, n_genes + 1)
        }
        genomes[sp] = Genome(genes, [[f"chr{c:02d}", n_genes] for c in range(1, n_chr + 1)])

    hyb_genes = {
        f"HYB_c{c}_g{g}": [f"chr{c:02d}A", g * 100, g * 100 + 50, "+", g]
        for c in range(1, n_chr + 1)
        for g in range(1, n_genes + 1)
    }
    genomes[target] = Genome(hyb_genes, [[f"chr{c:02d}A", n_genes] for c in range(1, n_chr + 1)])

    raw = {
        sp: {
            f"{sp}_c{c}_g{g}:HYB_c{c}_g{g}": ("red" if g % 4 == 1 else "blue")
            for c in range(1, n_chr + 1)
            for g in range(1, n_genes + 1, 2)
        }
        for sp in refs
    }
    rows = [
        {"Gene": "HYB_c1_g3", "Pattern": "Replacement"},
        {"Gene": "HYB_c2_g5", "Pattern": "Crossed"},
        {"Gene": "HYB_c3_g7", "Pattern": "Hint"},
    ]

    captured = {}
    orig_save = Figure.savefig

    def _capture_save(self, name, *args, **kwargs):
        if str(name).endswith(".svg"):
            track = self.axes[-1]
            captured["dots"] = [list(ax.collections) for ax in self.axes[:-1]]
            captured["xticklabels"] = track.get_xticklabels()
            captured["legends"] = list(self.legends)
        return orig_save(self, name, *args, **kwargs)

    monkeypatch.setattr(Figure, "savefig", _capture_save)

    out_prefix = tmp_path / "panel_test_dotplot"
    panel_plot(rows, raw, genomes, target, out_prefix)

    png_path = tmp_path / "panel_test_dotplot.png"
    svg_path = tmp_path / "panel_test_dotplot.svg"
    assert png_path.read_bytes().startswith(b"\x89PNG\r\n\x1a\n")
    svg_content = svg_path.read_text(encoding="utf-8")
    assert "<svg" in svg_content
    assert "<image" not in svg_content
    assert "HYB" in svg_content and "REF_A" in svg_content
    assert len(captured["dots"]) == len(refs)
    for blue, red in captured["dots"]:
        assert blue.get_facecolors()[0, 2] == 1 and red.get_facecolors()[0, 0] == 1
        assert blue.get_zorder() < red.get_zorder()
        assert blue.get_sizes()[0] == pytest.approx(red.get_sizes()[0] * (1.5 ** 2))
        assert (blue.get_alpha(), red.get_alpha()) == (0.65, 0.85)
    assert len(captured["legends"]) == 1
    assert captured["xticklabels"]
    assert all(lbl.get_ha() == "right" and lbl.get_rotation_mode() == "anchor" for lbl in captured["xticklabels"])
