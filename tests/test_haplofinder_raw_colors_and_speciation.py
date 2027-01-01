"""Regression tests for HaploFinder raw-color semantics, multi-species speciation LCAs,
layered projection validation, local ambiguous alpha, EllipseCollection/DrawCircle parity,
strict .lens validation, and TSV/legend consistency.
"""

import logging
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import EllipseCollection
from matplotlib.figure import Figure
from ete3 import PhyloTree
import pytest

import phylotracer.HaploFinder as hf
from phylotracer.input_checks import InputError


# ---------------------------------------------------------------------------
# 1. Multi-species LCA speciation collection (cache + legacy fallback paths)
# ---------------------------------------------------------------------------


def _build_renamed_phylo(newick: str, sp_newick: str):
    gt = PhyloTree(newick, format=0)
    spt = PhyloTree(sp_newick, format=0)
    gt.set_species_naming_function(lambda node: node.name.split("_")[0])
    spt.set_species_naming_function(lambda node: node.name)
    for leaf in gt.get_leaves():
        leaf.species = leaf.name.split("_")[0]
    for leaf in spt.get_leaves():
        leaf.species = leaf.name
    return gt, spt


def test_collect_speciation_pairs_multi_species_lca_cache_and_legacy(monkeypatch):
    """Close-relative multi-species LCA collects red ortholog pairs on both cache and legacy paths."""
    # Species tree modeled after CECA/BAVA: (((TYES, PHCH), BAVA), (CECA, CECH)) + outgroup OUT
    sp_nwk = "((((TYES:1,PHCH:1):1,BAVA:1):1,(CECA:1,CECH:1):1):1,OUT:1);"
    gt_nwk = (
        "((((TYES_1:0.1,PHCH_1:0.1)95:0.1,BAVA_1:0.1)90:0.1,"
        "(CECA_1:0.1,CECH_1:0.1)92:0.1)88:0.1,OUT_1:0.5);"
    )
    gt, spt = _build_renamed_phylo(gt_nwk, sp_nwk)
    id_map = {leaf.name: f"orig_{leaf.name}" for leaf in gt.get_leaves()}
    allowed_sides = hf._speciation_lca_sides(spt, "CECA", "BAVA")
    assert allowed_sides == ({"CECA", "CECH"}, {"BAVA", "PHCH", "TYES"})

    # Fast cache path
    cache = hf._build_tree_species_cache(gt, "CECA", "BAVA")
    assert cache is not None
    lines_cache, written_cache = [], set()
    hf.collect_speciation_pairs(
        gt, "CECA", "BAVA", id_map, lines_cache, written_cache,
        pair_support=50, _tree_cache=cache, allowed_sides=allowed_sides,
    )
    assert lines_cache == ["orig_CECA_1\torig_BAVA_1\tred\n"]

    # Force legacy fallback path (no cache) on the exact same tree
    monkeypatch.setattr(hf, "_build_tree_species_cache", lambda *a, **kw: None)
    lines_legacy, written_legacy = [], set()
    hf.collect_speciation_pairs(
        gt, "CECA", "BAVA", id_map, lines_legacy, written_legacy,
        pair_support=50, allowed_sides=allowed_sides,
    )
    assert lines_legacy == lines_cache


def test_collect_speciation_pairs_preserves_support_duplicates_dedup_and_rejects_outgroup():
    """Multi-species LCA keeps support cutoff, duplicate copies, dedup, and rejects outgroup nodes."""
    sp_nwk = "(((TYES:1,BAVA:1):1,(CECA:1,CECH:1):1):1,OUT:1);"

    # Low support at the (CECA, BAVA) LCA (non-root-child internal node) -> rejected
    low_sup_gt, spt = _build_renamed_phylo(
        "((((TYES_1:0.1,BAVA_1:0.1)95:0.1,(CECA_1:0.1,CECH_1:0.1)95:0.1)30:0.1,OUT_1:0.5)95:0.1,OUT_2:0.6);",
        sp_nwk,
    )
    id_map = {leaf.name: leaf.name for leaf in low_sup_gt.get_leaves()}
    allowed_sides = hf._speciation_lca_sides(spt, "CECA", "BAVA")
    lines_low, written_low = [], set()
    hf.collect_speciation_pairs(
        low_sup_gt, "CECA", "BAVA", id_map, lines_low, written_low,
        pair_support=50, allowed_sides=allowed_sides,
    )
    assert lines_low == []

    # Outgroup nested inside BAVA's child -> rejected by species-tree allowed_sides
    out_gt, _ = _build_renamed_phylo(
        "((OUT_1:0.1,BAVA_1:0.1)95:0.1,(CECA_1:0.1,CECH_1:0.1)95:0.1);",
        sp_nwk,
    )
    id_map_out = {leaf.name: leaf.name for leaf in out_gt.get_leaves()}
    lines_out, written_out = [], set()
    hf.collect_speciation_pairs(
        out_gt, "CECA", "BAVA", id_map_out, lines_out, written_out,
        pair_support=50, allowed_sides=allowed_sides,
    )
    assert lines_out == []

    # Duplicate BAVA copies within BAVA's clade emit both pairs without duplicating on re-run
    dup_gt, _ = _build_renamed_phylo(
        "(((BAVA_1:0.1,BAVA_2:0.1)95:0.1,TYES_1:0.1)90:0.1,(CECA_1:0.1,CECH_1:0.1)92:0.1);",
        sp_nwk,
    )
    id_map_dup = {leaf.name: leaf.name for leaf in dup_gt.get_leaves()}
    lines_dup, written_dup = [], set()
    hf.collect_speciation_pairs(
        dup_gt, "CECA", "BAVA", id_map_dup, lines_dup, written_dup,
        pair_support=50, allowed_sides=allowed_sides,
    )
    assert set(lines_dup) == {"CECA_1\tBAVA_1\tred\n", "CECA_1\tBAVA_2\tred\n"}
    # Deduplication on second pass
    hf.collect_speciation_pairs(
        dup_gt, "CECA", "BAVA", id_map_dup, lines_dup, written_dup,
        pair_support=50, allowed_sides=allowed_sides,
    )
    assert len(lines_dup) == 2


# ---------------------------------------------------------------------------
# 2. Layered projection thresholds (local demotion vs global wipeout)
# ---------------------------------------------------------------------------


def _make_colored_projection_fixture(donors, targets, pair_specs, chr_len=200):
    """pair_specs: dict[(chr_a, chr_b)] -> (n_red, n_blue)."""
    gff_a, gff_b, raw = {}, {}, {}
    gid = 0
    for ca in donors:
        for i in range(1, chr_len + 1):
            gff_a[f"a_{ca}_{i}"] = [ca, str(i * 100), str(i * 100 + 50), "+", str(i)]
    for cb in targets:
        for i in range(1, chr_len + 1):
            gff_b[f"b_{cb}_{i}"] = [cb, str(i * 100), str(i * 100 + 50), "+", str(i)]
    for (ca, cb), (n_red, n_blue) in pair_specs.items():
        for i in range(1, n_red + n_blue + 1):
            gid += 1
            ga = f"a_{ca}_{i}"
            gb = f"b_{cb}_{i}"
            raw[f"{ga}:{gb}"] = "red" if i <= n_red else "blue"
    lens_a = [[c, str(chr_len)] for c in donors]
    lens_b = [[c, str(chr_len)] for c in targets]
    return raw, gff_a, gff_b, lens_a, lens_b


def test_high_red_single_homeologous_pair_is_local_not_global_wipeout():
    """One high-red homeologous chromosome pair must NOT wipe out other healthy chromosome pairs."""
    donors = ["Chr1", "Chr2", "Chr3", "Chr4"]
    targets = [f"Chr{i}" for i in range(1, 9)]
    specs = {
        # Healthy allopolyploid pairs (Chr1..Chr3)
        ("Chr1", "Chr1"): (90, 10), ("Chr1", "Chr5"): (10, 90),
        ("Chr2", "Chr2"): (88, 12), ("Chr2", "Chr6"): (12, 88),
        ("Chr3", "Chr3"): (92, 8),  ("Chr3", "Chr7"): (8, 92),
        # Chr4 has a very high-red homeologous partner (85% red vs 90% primary -> ambiguous locally)
        ("Chr4", "Chr4"): (90, 10), ("Chr4", "Chr8"): (85, 15),
    }
    raw, gff_a, gff_b, lens_a, lens_b = _make_colored_projection_fixture(donors, targets, specs)
    interpreted, projection = hf.infer_projection_color_map(
        raw, gff_a, gff_b, lens_a, lens_b, min_shared_pairs=5
    )

    # Healthy pairs stay primary / homeologous
    for i in (1, 2, 3):
        assert projection[(f"Chr{i}", f"Chr{i}")] == "primary"
        assert projection[(f"Chr{i}", f"Chr{i + 4}")] == "homeologous"
    # Uncertain Chr4 pairs are demoted locally and preserve raw colors
    assert projection[("Chr4", "Chr4")] == "ambiguous"
    assert projection[("Chr4", "Chr8")] == "ambiguous"
    assert interpreted["a_Chr4_1:b_Chr8_1"] == "red"
    assert interpreted["a_Chr4_95:b_Chr8_95"] == "blue"
    # Confident pairs exclude Chr4 but keep Chr1..Chr3
    conf = set(hf.confident_projection_pairs(projection))
    assert ("Chr1", "Chr1") in conf and ("Chr1", "Chr5") in conf
    assert ("Chr4", "Chr4") not in conf and ("Chr4", "Chr8") not in conf


def test_moderate_high_red_homeologous_with_strong_contrast_is_not_rejected():
    """A homeologous pair with >60% red (e.g., 65% red) but strong contrast vs 95% red primary
    is kept as homeologous rather than triggering a global >60% rejection."""
    donors = ["Chr1", "Chr2"]
    targets = ["Chr1", "Chr2", "Chr3", "Chr4"]
    specs = {
        ("Chr1", "Chr1"): (95, 5), ("Chr1", "Chr3"): (65, 35),
        ("Chr2", "Chr2"): (92, 8), ("Chr2", "Chr4"): (10, 90),
    }
    raw, gff_a, gff_b, lens_a, lens_b = _make_colored_projection_fixture(donors, targets, specs)
    _, projection = hf.infer_projection_color_map(
        raw, gff_a, gff_b, lens_a, lens_b, min_shared_pairs=5
    )
    assert projection[("Chr1", "Chr1")] == "primary"
    assert projection[("Chr1", "Chr3")] == "homeologous"
    assert projection[("Chr2", "Chr2")] == "primary"
    assert projection[("Chr2", "Chr4")] == "homeologous"


def test_outgroup_low_red_and_equal_high_red_remain_ambiguous_with_no_zones():
    """Outgroup data with low red everywhere or equal high red on both subgenomes stays ambiguous."""
    donors = ["Chr1", "Chr2"]
    targets = ["Chr1", "Chr2", "Chr3", "Chr4"]

    # Low-red outgroup (like pre-fix CECA->BAVA: ~6% red everywhere)
    low_specs = {
        ("Chr1", "Chr1"): (6, 94), ("Chr1", "Chr3"): (5, 95),
        ("Chr2", "Chr2"): (7, 93), ("Chr2", "Chr4"): (6, 94),
    }
    raw_lo, g1, g2, l1, l2 = _make_colored_projection_fixture(donors, targets, low_specs)
    interp_lo, proj_lo = hf.infer_projection_color_map(raw_lo, g1, g2, l1, l2, min_shared_pairs=5)
    assert set(proj_lo.values()) == {"ambiguous"}
    assert interp_lo == raw_lo
    assert hf.confident_projection_pairs(proj_lo) == []

    # High-red outgroup (like post-fix CECA->BAVA: ~75% red on both subgenomes)
    hi_specs = {
        ("Chr1", "Chr1"): (76, 24), ("Chr1", "Chr3"): (74, 26),
        ("Chr2", "Chr2"): (78, 22), ("Chr2", "Chr4"): (75, 25),
    }
    raw_hi, g1, g2, l1, l2 = _make_colored_projection_fixture(donors, targets, hi_specs)
    interp_hi, proj_hi = hf.infer_projection_color_map(raw_hi, g1, g2, l1, l2, min_shared_pairs=5)
    assert set(proj_hi.values()) == {"ambiguous"}
    assert interp_hi == raw_hi
    assert hf.confident_projection_pairs(proj_hi) == []


# ---------------------------------------------------------------------------
# 3 & 4. Local ambiguous alpha + EllipseCollection / DrawCircle parity (+ zoom)
# ---------------------------------------------------------------------------


def _extract_ellipse_draws(ax):
    """Extract ordered (x, y, color, alpha) tuples from EllipseCollection artists."""
    draws = []
    colls = sorted(
        [c for c in ax.collections if isinstance(c, EllipseCollection)],
        key=lambda c: c.get_zorder(),
    )
    for coll in colls:
        offsets = coll.get_offsets()
        fcs = coll.get_facecolors()
        alpha = coll.get_alpha()
        for idx, (px, py) in enumerate(offsets):
            rgba = fcs[idx] if len(fcs) > 1 else fcs[0]
            # Convert RGBA to canonical color name
            if rgba[0] > 0.5 and rgba[2] < 0.2:
                cname = "red"
            elif rgba[2] > 0.5 and rgba[0] < 0.2:
                cname = "blue"
            else:
                cname = "other"
            eff_alpha = float(alpha if alpha is not None else rgba[3])
            draws.append((round(float(px), 9), round(float(py), 9), cname, round(eff_alpha, 4)))
    return draws


def test_local_ambiguous_alpha_and_ellipse_vs_drawcircle_parity(monkeypatch):
    """Ambiguous alpha is scoped per (chr_a, chr_b), and EllipseCollection matches DrawCircle."""
    # Chr1 has confident projections (Chr1->Chr1 primary, Chr1->Chr3 homeologous)
    # and an off-diagonal ambiguous cell (Chr1->Chr2).
    # Chr2 and Chr4 have no confident projections elsewhere, so their dots stay visible.
    gff1 = {
        "a1": ["Chr1", "10", "20", "+", "1"],
        "a2": ["Chr1", "30", "40", "+", "2"],
        "a3": ["Chr2", "10", "20", "+", "1"],
        "a4": ["Chr2", "30", "40", "+", "2"],
    }
    gff2 = {
        "b1": ["Chr1", "10", "20", "+", "1"],
        "b2": ["Chr2", "10", "20", "+", "1"],
        "b3": ["Chr3", "10", "20", "+", "1"],
        "b4": ["Chr4", "10", "20", "+", "1"],
    }
    loc1 = {"a1": 0.1, "a2": 0.2, "a3": 0.6, "a4": 0.6}  # a3 and a4 share exact coord (coincident tie!)
    loc2 = {"b1": 0.1, "b2": 0.3, "b3": 0.6, "b4": 0.8}
    dict_gd = {
        "a1:b1": "red",   # (Chr1, Chr1) primary
        "a1:b3": "blue",  # (Chr1, Chr3) homeologous
        "a2:b2": "red",   # faint off-diagonal context
        "a1:b2": "blue",
        "a3:b4": "red",   # ambiguous pair with no other confident projection
        "a4:b4": "blue",  # coincident with a3:b4 (exact red/blue tie -> blue before red)
    }
    homolog_pairs = [("Chr1", "Chr1"), ("Chr1", "Chr3")]
    projection_map = {
        ("Chr1", "Chr1"): "primary",
        ("Chr1", "Chr3"): "homeologous",
        ("Chr1", "Chr2"): "ambiguous",
        ("Chr2", "Chr4"): "ambiguous",
    }

    # Path A: Fast EllipseCollection
    fig_fast, ax_fast = plt.subplots()
    hf.plot_dot(
        ax_fast, loc1, loc2, dict_gd, size=0.005,
        dict_gff1=gff1, dict_gff2=gff2,
        homolog_pairs=homolog_pairs, projection_map=projection_map,
    )
    fast_draws = _extract_ellipse_draws(ax_fast)
    plt.close(fig_fast)

    # Path B: Monkeypatched DrawCircle fallback
    circle_draws = []
    orig_circle = hf.DrawCircle

    def spy_circle(ax, loc, radius, color, alpha):
        circle_draws.append((round(float(loc[0]), 9), round(float(loc[1]), 9), color, round(float(alpha), 4)))
        return orig_circle(ax, loc, radius, color, alpha)

    monkeypatch.setattr(hf, "DrawCircle", spy_circle)
    fig_slow, ax_slow = plt.subplots()
    hf.plot_dot(
        ax_slow, loc1, loc2, dict_gd, size=0.005,
        dict_gff1=gff1, dict_gff2=gff2,
        homolog_pairs=homolog_pairs, projection_map=projection_map,
    )
    plt.close(fig_slow)

    # Exact parity on coordinates, colors, alphas, and coincident tie ordering
    assert fast_draws == circle_draws
    assert [(color, alpha) for _, _, color, alpha in fast_draws] == [
        ("blue", 0.12), ("red", 0.18),
        ("blue", 0.65), ("blue", 0.65),
        ("red", 0.85), ("red", 0.85),
    ]

    # Verify local alpha scoping and the fixed red-over-blue emphasis:
    # (Chr1, Chr2) off-diagonal ambiguous -> red alpha 0.18
    off_diag = [d for d in circle_draws if d[0] == round(0.05 + 0.3, 9) and d[2] == "red"]
    assert off_diag == [(round(0.05 + 0.3, 9), round(0.95 - 0.2, 9), "red", 0.18)]

    # (Chr2, Chr4) unprojected chromosome ambiguous -> blue before red with
    # lower blue opacity and higher red opacity.
    unproj = [d for d in circle_draws if d[0] == round(0.05 + 0.8, 9)]
    assert [d[3] for d in unproj] == [0.65, 0.85]
    assert [d[2] for d in unproj] == ["blue", "red"]


@pytest.mark.parametrize("projection", ["primary", "homeologous", "ambiguous"])
@pytest.mark.parametrize("fallback", [False, True])
def test_fixed_red_over_blue_layer_and_blue_1_5x_size(monkeypatch, projection, fallback):
    """Blue dots are 1.5x red radius/diameter and drawn underneath red regardless of projection."""
    gff1 = {
        "a": ["Chr1", "10", "20", "+", "1"],
        "b": ["Chr1", "30", "40", "+", "2"],
    }
    gff2 = {
        "x": ["Chr1", "10", "20", "+", "1"],
        "y": ["Chr1", "30", "40", "+", "2"],
    }
    fig, ax = plt.subplots()
    if fallback:
        monkeypatch.setattr(hf, "DrawCircle", lambda *args: hf._DEFAULT_DRAW_CIRCLE(*args))
    hf.plot_dot(
        ax,
        {"a": 0.45, "b": 0.45},
        {"x": 0.45, "y": 0.45},
        {"b:y": "red", "a:x": "blue", "a:y": "blue"},
        size=0.01,
        dict_gff1=gff1,
        dict_gff2=gff2,
        homolog_pairs=[] if projection == "ambiguous" else [("Chr1", "Chr1")],
        projection_map={("Chr1", "Chr1"): projection},
    )
    if fallback:
        blue, blue2, red = ax.patches
        assert blue.get_zorder() == blue2.get_zorder()
        assert (blue.radius, red.radius) == pytest.approx((0.015, 0.01))
    else:
        blue, red = ax.collections
        assert len(blue.get_offsets()) == 2 and len(red.get_offsets()) == 1
        # Matplotlib 3.8 exposes EllipseCollection dimensions as private
        # arrays; older releases provided get_widths()/get_heights().
        blue_widths = getattr(blue, "get_widths", lambda: blue._widths)()
        red_widths = getattr(red, "get_widths", lambda: red._widths)()
        blue_heights = getattr(blue, "get_heights", lambda: blue._heights)()
        red_heights = getattr(red, "get_heights", lambda: red._heights)()
        assert blue_widths[0] == pytest.approx(red_widths[0] * 1.5)
        assert blue_heights[0] == pytest.approx(red_heights[0] * 1.5)
    assert blue.get_zorder() < red.get_zorder() < 3
    assert (red.get_alpha(), blue.get_alpha()) == (0.85, 0.65)
    # Check the actual overlapping pixel, including when blue outnumbers red.
    ax.set(xlim=(0.45, 0.55), ylim=(0.45, 0.55))
    fig.canvas.draw()
    x, y = map(round, ax.transData.transform((0.5, 0.5)))
    pixels = fig.canvas.buffer_rgba()
    assert pixels[pixels.shape[0] - 1 - y, x, 0] > 200
    assert pixels[pixels.shape[0] - 1 - y, x, 2] < 60
    plt.close(fig)


def test_zoom_mode_ellipse_vs_drawcircle_parity(tmp_path, monkeypatch):
    """Zoom mode (chr_pair) renders identical dots on EllipseCollection and DrawCircle paths."""
    gff_a = tmp_path / "A.gff"
    gff_b = tmp_path / "B.gff"
    lens_a = tmp_path / "A.lens"
    lens_b = tmp_path / "B.lens"

    gff_a.write_text(
        "".join(f"Chr1\tA_{i}\t{i*100}\t{i*100+50}\t+\t{i}\n" for i in range(1, 21)),
        encoding="utf-8",
    )
    gff_b.write_text(
        "".join(f"Chr1\tB1_{i}\t{i*100}\t{i*100+50}\t+\t{i}\n" for i in range(1, 21))
        + "".join(f"Chr2\tB2_{i}\t{i*100}\t{i*100+50}\t+\t{i}\n" for i in range(1, 21)),
        encoding="utf-8",
    )
    lens_a.write_text("Chr1\t20\n", encoding="utf-8")
    lens_b.write_text("Chr1\t20\nChr2\t20\n", encoding="utf-8")
    pair_lines = (
        [f"A_{i}\tB1_{i}\t{'blue' if i == 10 else 'red'}\n" for i in range(1, 21)]
        + [f"A_{i}\tB2_{i}\tblue\n" for i in range(1, 21)]
    )

    fast_captured = []
    orig_save = Figure.savefig

    def cap_fast(self, name, *args, **kwargs):
        if str(name).endswith(".png") and not fast_captured:
            for ax in self.axes:
                fast_captured.extend(_extract_ellipse_draws(ax))
        return orig_save(self, name, *args, **kwargs)

    monkeypatch.setattr(Figure, "savefig", cap_fast)
    out_fast = tmp_path / "fast"
    out_fast.mkdir()
    hf.generate_dotplot(
        str(gff_a), str(gff_b), str(lens_a), str(lens_b), pair_lines,
        "SpA", "SpB", str(out_fast / "zoom"),
        chr_pair="Chr1,Chr1", output_dir=str(out_fast),
    )

    monkeypatch.setattr(Figure, "savefig", orig_save)
    slow_captured = []
    orig_circle = hf.DrawCircle

    def spy_circle(ax, loc, radius, color, alpha):
        slow_captured.append((round(float(loc[0]), 9), round(float(loc[1]), 9), color, round(float(alpha), 4)))
        return orig_circle(ax, loc, radius, color, alpha)

    monkeypatch.setattr(hf, "DrawCircle", spy_circle)
    out_slow = tmp_path / "slow"
    out_slow.mkdir()
    hf.generate_dotplot(
        str(gff_a), str(gff_b), str(lens_a), str(lens_b), pair_lines,
        "SpA", "SpB", str(out_slow / "zoom"),
        chr_pair="Chr1,Chr1", output_dir=str(out_slow),
    )

    assert len(fast_captured) == 20
    assert fast_captured == slow_captured
    assert [d[2] for d in fast_captured] == ["blue"] + ["red"] * 19


# ---------------------------------------------------------------------------
# 5. Strict .lens validation and chrs filtering
# ---------------------------------------------------------------------------


def test_read_lens_strict_wgdi_3col_and_error_cases(tmp_path):
    """Strict WGDI 3-col parsing and explicit rejection of malformed lens files."""
    # Valid 3-column WGDI
    p_wgdi = tmp_path / "wgdi.lens"
    p_wgdi.write_text("Chr1\t5000000\t1200\nChr2\t3000000\t800\n", encoding="utf-8")
    assert hf.read_lens(str(p_wgdi)) == [["Chr1", "1200"], ["Chr2", "800"]]

    # Mixed 2-col and 3-col -> InputError
    p_mixed = tmp_path / "mixed.lens"
    p_mixed.write_text("Chr1\t1200\nChr2\t3000000\t800\n", encoding="utf-8")
    with pytest.raises(InputError, match="mixed 2-column and 3-column"):
        hf.read_lens(str(p_mixed))

    # 4th column -> InputError
    p_4col = tmp_path / "four.lens"
    p_4col.write_text("Chr1\t5000000\t1200\textra\n", encoding="utf-8")
    with pytest.raises(InputError, match="found 4 columns"):
        hf.read_lens(str(p_4col))

    # Non-integer 3rd column -> InputError
    p_float3 = tmp_path / "float3.lens"
    p_float3.write_text("Chr1\t5000000\t120.5\n", encoding="utf-8")
    with pytest.raises(InputError, match="positive integer gene_count"):
        hf.read_lens(str(p_float3))

    # bp_length <= gene_count -> InputError
    p_bp_le = tmp_path / "bple.lens"
    p_bp_le.write_text("Chr1\t500\t1200\n", encoding="utf-8")
    with pytest.raises(InputError, match="bp_length"):
        hf.read_lens(str(p_bp_le))

    # Zero value -> InputError
    p_zero = tmp_path / "zero.lens"
    p_zero.write_text("Chr1\t0\n", encoding="utf-8")
    with pytest.raises(InputError, match="positive number"):
        hf.read_lens(str(p_zero))

    # Empty chromosome name -> InputError
    p_empty_chr = tmp_path / "emptychr.lens"
    p_empty_chr.write_text("\t100\n", encoding="utf-8")
    with pytest.raises(InputError):
        hf.read_lens(str(p_empty_chr))

    # Duplicate chromosome -> InputError
    p_dup = tmp_path / "dup.lens"
    p_dup.write_text("Chr1\t100\nChr1\t200\n", encoding="utf-8")
    with pytest.raises(InputError, match="listed on line 1"):
        hf.read_lens(str(p_dup))


def test_2col_bp_lens_warns_reliably_even_below_100k_and_after_chrs_filter(tmp_path, caplog):
    """2-column bp lens warns even when bp < 100,000, and chrs-filtered subset is still validated."""
    # 20 genes with bp end = 25000; 2-col lens gives bp length 30000 (< 100,000!)
    gff_rows = [[f"Chr1", f"g{i}", str(i * 1000), str(i * 1000 + 500), "+", str(i)] for i in range(1, 21)]
    lens_bp = [["Chr1", "30000"]]
    with caplog.at_level(logging.WARNING, logger="phylotracer.HaploFinder"):
        hf.check_orders_within_lens(gff_rows, lens_bp, "--species_a_gff", "--species_a_lens")
    assert any("bp" in rec.message.lower() or "gene count" in rec.message.lower() for rec in caplog.records)

    # chrs filtering still validates selected chromosome gene orders
    p_lens = tmp_path / "sub.lens"
    p_lens.write_text("Chr1\t10\nChr2\t50\n", encoding="utf-8")
    p_chrs = tmp_path / "chrs.txt"
    p_chrs.write_text("Chr1\n", encoding="utf-8")
    filtered = hf.read_lens(str(p_lens), chrs=str(p_chrs))
    assert filtered == [["Chr1", "10"]]
    with pytest.raises(InputError, match="gene order up to 20"):
        hf.check_orders_within_lens(gff_rows, filtered, "--species_a_gff", "--visual_chr_a")


# ---------------------------------------------------------------------------
# 6. TSV and legend semantics (raw dotplot vs projection interpretation)
# ---------------------------------------------------------------------------


def test_ambiguous_dotplot_legend_and_tsv_semantics(tmp_path, monkeypatch):
    """Ambiguous projection writes no zones/directions, keeps Pair_color == Raw_pair_color,
    and legend never claims Primary / Homeologous."""
    gff_a = tmp_path / "A.gff"
    gff_b = tmp_path / "B.gff"
    lens_a = tmp_path / "A.lens"
    lens_b = tmp_path / "B.lens"

    gff_a.write_text(
        "".join(f"Chr{c}\tA_{c}_{i}\t{i*100}\t{i*100+50}\t+\t{i}\n" for c in (1, 2) for i in range(1, 31)),
        encoding="utf-8",
    )
    gff_b.write_text(
        "".join(f"Chr{c}\tB_{c}_{i}\t{i*100}\t{i*100+50}\t+\t{i}\n" for c in (1, 2, 3, 4) for i in range(1, 31)),
        encoding="utf-8",
    )
    lens_a.write_text("Chr1\t30\nChr2\t30\n", encoding="utf-8")
    lens_b.write_text("Chr1\t30\nChr2\t30\nChr3\t30\nChr4\t30\n", encoding="utf-8")

    # Equal ~75% red on all pairs -> ambiguous projection
    pair_lines = []
    for c in (1, 2):
        for target_c in (c, c + 2):
            for i in range(1, 25):
                col = "red" if i <= 18 else "blue"
                pair_lines.append(f"A_{c}_{i}\tB_{target_c}_{i}\t{col}\n")

    legend_texts = []
    orig_save = Figure.savefig

    def cap_legend(self, name, *args, **kwargs):
        if str(name).endswith(".png"):
            for leg in self.legends:
                legend_texts.extend(t.get_text() for t in leg.get_texts())
            for ax in self.axes:
                leg = ax.get_legend()
                if leg is not None:
                    legend_texts.extend(t.get_text() for t in leg.get_texts())
        return orig_save(self, name, *args, **kwargs)

    monkeypatch.setattr(Figure, "savefig", cap_legend)
    out = tmp_path / "out"
    out.mkdir()
    hf.generate_dotplot(
        str(gff_a), str(gff_b), str(lens_a), str(lens_b), pair_lines,
        "OutA", "PolyB", str(out / "dot"),
        pair_source_dict={}, output_dir=str(out),
    )

    # Legend must NOT say Primary or Homeologous
    joined_legend = " | ".join(legend_texts)
    assert "Primary" not in joined_legend and "Homeologous" not in joined_legend
    assert "Ortholog" in joined_legend and "Paralog" in joined_legend

    # TSV contract: Pair_color == Raw_pair_color, Projection_type == ambiguous, no zones or directions
    tsv = out / "haplofinder_output.tsv"
    lines = [ln.rstrip("\n").split("\t") for ln in tsv.read_text(encoding="utf-8").splitlines() if not ln.startswith("#")]
    header, rows = lines[0], [dict(zip(lines[0], r)) for r in lines[1:]]
    assert "Raw_pair_color" in header and "Pair_color" in header and "Projection_type" in header
    assert len(rows) == 96
    for r in rows:
        assert r["Projection_type"] == "ambiguous"
        assert r["Pair_color"] == r["Raw_pair_color"]
        assert r["Gene_conversion_zone"] == "."
        assert r["Homeologous_exchange_direction"] == "."
