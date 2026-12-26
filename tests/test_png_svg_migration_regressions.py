"""Regression tests for paired PNG and SVG figures."""

from __future__ import annotations

import importlib.util
import os
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pytest
from PIL import Image

from _cov_helpers import figure_text, needs_qt, png_shape, run, svg_text, write_gf, write_imap
from _release_helpers import REPO
from phylotracer import figure_io


# ----------------------------------------------------------------------
# 1. figure_io: real format enforcement, atomic pairs, no overwrite, IDs
# ----------------------------------------------------------------------


def test_save_matplotlib_figure_ignores_pdf_format_disguise(tmp_path):
    fig, ax = plt.subplots(figsize=(2, 2))
    ax.plot([0, 1], [0, 1])
    try:
        png_path, svg_path = figure_io.save_matplotlib_figure(
            fig, tmp_path / "plot.pdf", format="pdf", dpi=72
        )
    finally:
        plt.close(fig)
    assert png_path == str(tmp_path / "plot.png")
    assert svg_path == str(tmp_path / "plot.svg")
    assert not (tmp_path / "plot.pdf").exists()
    png_shape(png_path)
    svg_text(svg_path)
    assert not Path(png_path).read_bytes().startswith(b"%PDF-")
    assert not Path(svg_path).read_bytes().startswith(b"%PDF-")


def test_write_figure_pair_rejects_fake_formats_and_leaves_no_artifacts(tmp_path):
    target = tmp_path / "fake"
    with pytest.raises(ValueError, match="valid PNG"):
        figure_io.write_figure_pair(
            target,
            lambda p: Path(p).write_bytes(b"%PDF-1.4\nfake"),
            lambda p: Path(p).write_text("<svg xmlns='http://www.w3.org/2000/svg'><rect/></svg>"),
        )
    assert list(tmp_path.iterdir()) == []

    def write_real_png(p):
        Image.new("RGB", (8, 8), "white").save(p, format="PNG")

    with pytest.raises(ValueError, match="valid SVG"):
        figure_io.write_figure_pair(
            target,
            write_real_png,
            lambda p: Path(p).write_bytes(b"%PDF-1.4\nfake svg"),
        )
    assert list(tmp_path.iterdir()) == []


def test_write_figure_pair_second_step_failure_leaves_no_half_pair_or_temps(tmp_path):
    def write_real_png(p):
        Image.new("RGB", (8, 8), "white").save(p, format="PNG")

    def fail_svg(_p):
        raise RuntimeError("svg render failed")

    with pytest.raises(RuntimeError, match="svg render failed"):
        figure_io.write_figure_pair(tmp_path / "atomic", write_real_png, fail_svg)
    assert list(tmp_path.iterdir()) == []


def test_write_figure_pair_refuses_existing_targets_and_broken_symlinks(tmp_path):
    fig, ax = plt.subplots(figsize=(2, 2))
    ax.plot([0, 1], [1, 0])
    try:
        # Existing PNG
        (tmp_path / "a.png").write_bytes(b"existing-png")
        with pytest.raises(FileExistsError):
            figure_io.save_matplotlib_figure(fig, tmp_path / "a.pdf", dpi=72)
        assert (tmp_path / "a.png").read_bytes() == b"existing-png"
        assert not (tmp_path / "a.svg").exists()

        # Existing SVG
        (tmp_path / "b.svg").write_text("existing-svg")
        with pytest.raises(FileExistsError):
            figure_io.save_matplotlib_figure(fig, tmp_path / "b.pdf", dpi=72)
        assert (tmp_path / "b.svg").read_text() == "existing-svg"
        assert not (tmp_path / "b.png").exists()

        # Broken symlink at SVG
        (tmp_path / "c.svg").symlink_to(tmp_path / "missing_target")
        with pytest.raises(FileExistsError):
            figure_io.save_matplotlib_figure(fig, tmp_path / "c.pdf", dpi=72)
        assert (tmp_path / "c.svg").is_symlink()
        assert not (tmp_path / "c.png").exists()
    finally:
        plt.close(fig)


def test_write_figure_pair_rolls_back_png_on_concurrent_svg_collision(tmp_path, monkeypatch):
    def write_real_png(p):
        Image.new("RGB", (8, 8), "white").save(p, format="PNG")

    def write_real_svg(p):
        Path(p).write_text(
            '<svg xmlns="http://www.w3.org/2000/svg" width="8" height="8"><rect width="8" height="8"/></svg>'
        )

    real_link = figure_io._link_exclusive
    calls = {"n": 0}

    def racing_link(src, dst):
        calls["n"] += 1
        if calls["n"] == 2:
            # Simulate a concurrent writer creating dst just before our second link.
            Path(dst).write_text("concurrent-winner")
        return real_link(src, dst)

    monkeypatch.setattr(figure_io, "_link_exclusive", racing_link)
    with pytest.raises(FileExistsError):
        figure_io.write_figure_pair(tmp_path / "race", write_real_png, write_real_svg)
    assert not (tmp_path / "race.png").exists()
    assert (tmp_path / "race.svg").read_text() == "concurrent-winner"
    # No leftover temporary files.
    assert sorted(p.name for p in tmp_path.iterdir()) == ["race.svg"]


def test_figure_paths_distinguishes_explicit_paths_from_biological_ids(tmp_path):
    assert figure_io.figure_paths(tmp_path / "prior.pdf") == (
        str(tmp_path / "prior.png"),
        str(tmp_path / "prior.svg"),
    )
    assert figure_io.figure_paths(tmp_path / "prior.PDF") == (
        str(tmp_path / "prior.png"),
        str(tmp_path / "prior.svg"),
    )
    # Biological IDs never strip suffix-like endings.
    for bio_id in ("family", "family.pdf", "family.PDF", "family.png", "family.svg", "family.jpg"):
        png_p, svg_p = figure_io.figure_paths_for_id(tmp_path, bio_id)
        assert png_p == str(tmp_path / f"{bio_id}.png")
        assert svg_p == str(tmp_path / f"{bio_id}.svg")


# ----------------------------------------------------------------------
# 2. numpy-array dict comparisons in figure tests (no ValueError, exact)
# ----------------------------------------------------------------------


def test_outputs_equal_and_classify_handle_numpy_arrays_without_weakening(tmp_path):
    from test_figure_and_annotation_inputs import _classify, outputs_equal

    arr1 = np.zeros((4, 4, 3), dtype=np.uint8)
    arr2 = arr1.copy()
    arr3 = arr1.copy()
    arr3[0, 0, 0] = 1
    arr4 = np.zeros((5, 4, 3), dtype=np.uint8)

    assert outputs_equal({"a.png": arr1, "a.svg": "abc"}, {"a.png": arr2, "a.svg": "abc"})
    assert not outputs_equal({"a.png": arr1, "a.svg": "abc"}, {"a.png": arr3, "a.svg": "abc"})
    assert not outputs_equal({"a.png": arr1}, {"a.png": arr4})
    assert not outputs_equal({"a.png": arr1}, {"a.png": "not-an-array"})

    # Exercise _classify end-to-end with real PNG files on disk.
    clean = tmp_path / "clean"
    work = tmp_path / "work"
    (clean / "out").mkdir(parents=True)
    (work / "out").mkdir(parents=True)
    (clean / "stderr.txt").write_text("")
    Image.fromarray(arr1).save(clean / "out" / "f.png", format="PNG")
    Image.fromarray(arr2).save(work / "out" / "f.png", format="PNG")
    proc = subprocess.CompletedProcess(args=[], returncode=0, stdout="", stderr="")
    assert _classify(str(clean), str(work), proc) == "same"

    # A single pixel difference must be classified as silent_change, not same.
    Image.fromarray(arr3).save(work / "out" / "f.png", format="PNG")
    assert _classify(str(clean), str(work), proc) == "silent_change"


# ----------------------------------------------------------------------
# 3. Biological IDs with figure-like suffixes in Tree_Visualizer & OrthoFilter
# ----------------------------------------------------------------------


@needs_qt
def test_tree_visualizer_keeps_family_and_suffix_ids_separate_concurrently(tmp_path, monkeypatch):
    nwk = "((A_1:1,B_1:1)90:1,C_1:2);"
    ids = ["family", "family.pdf", "family.PNG", "family.svg", "family.JPG"]
    gf = write_gf(tmp_path, {fid: nwk for fid in ids})
    imap = write_imap(tmp_path, ["A_1", "B_1", "C_1"])
    code = run(
        monkeypatch, tmp_path, "Tree_Visualizer",
        "--input_GF_list", gf, "--input_imap", imap, "--threads", "2", "--output_dir", "out",
    )
    assert code == 0
    out = tmp_path / "out"
    for fid in ids:
        assert (out / f"{fid}.png").is_file()
        assert (out / f"{fid}.svg").is_file()
        png_shape(out / f"{fid}.png")
        assert fid in svg_text(out / f"{fid}.svg")
    assert not [p for p in out.iterdir() if p.name.lower().endswith(".pdf")]

    # Uppercase .PDF suffix ID also does not collide with 'family'.
    sub = tmp_path / "upper"
    sub.mkdir()
    gf2 = write_gf(sub, {"family": nwk, "family.PDF": nwk})
    imap2 = write_imap(sub, ["A_1", "B_1", "C_1"])
    assert run(monkeypatch, sub, "Tree_Visualizer", "--input_GF_list", gf2, "--input_imap", imap2,
               "--output_dir", "out") == 0
    assert (sub / "out" / "family.png").is_file() and (sub / "out" / "family.PDF.png").is_file()
    assert (sub / "out" / "family.svg").is_file() and (sub / "out" / "family.PDF.svg").is_file()


@needs_qt
def test_orthofilter_lb_visual_isolates_intermediates_and_suffix_ids(tmp_path, monkeypatch):
    nwk = "((A_1:1,B_1:1):1,(C_1:1,D_1:30):1);"
    ids = ["family", "family.pdf", "family.PNG"]
    gf = write_gf(tmp_path, {fid: nwk for fid in ids})
    imap = write_imap(tmp_path, ["A_1", "B_1", "C_1", "D_1"])
    assert run(
        monkeypatch, tmp_path, "OrthoFilter_LB",
        "--input_GF_list", gf, "--input_imap", imap, "--visual", "--threads", "2", "--output_dir", "out",
    ) == 0
    out = tmp_path / "out"
    vis = out / "visual"
    for fid in ids:
        png_shape(vis / f"{fid}.png")
        text = svg_text(vis / f"{fid}.svg")
        assert f"{fid}_before" in text and f"{fid}_after" in text
    # No intermediate files or hidden temp dirs left behind.
    assert not list(out.glob("*_before*")) and not list(out.glob("*_after*"))
    assert not [p for p in vis.iterdir() if p.is_dir() or p.name.lower().endswith(".pdf")]


@needs_qt
def test_orthofilter_mono_visual_isolates_intermediates_and_suffix_ids(tmp_path, monkeypatch):
    from test_release_mono_nested import lineage_tree, sptree

    nwk = lineage_tree(5)
    from ete3 import Tree
    t = Tree(nwk, format=0)
    for n in t.traverse():
        if not n.is_leaf():
            n.support = 100
        n.dist = 0.1
    rooted = t.write(format=0)
    genes = t.get_leaf_names()
    ids = ["family", "family.pdf", "family.SVG"]
    gf = write_gf(tmp_path, {fid: rooted for fid in ids})
    imap = write_imap(tmp_path, genes)
    (tmp_path / "taxa").write_text("".join(f"{g}\t{g[0]}\n" for g in genes))
    (tmp_path / "sp.nwk").write_text(sptree() + "\n")
    assert run(
        monkeypatch, tmp_path, "OrthoFilter_Mono",
        "--input_GF_list", gf, "--input_imap", imap, "--input_taxa", "taxa",
        "--input_sps_tree", "sp.nwk", "--visual", "--threads", "2", "--output_dir", "out",
    ) == 0
    out = tmp_path / "out"
    vis = out / "visual"
    for fid in ids:
        png_shape(vis / f"{fid}.png")
        text = svg_text(vis / f"{fid}.svg")
        assert f"{fid}_before" in text and f"{fid}_after" in text
    assert not list(out.glob("*_before*")) and not list(out.glob("*_after*"))
    assert not [p for p in vis.iterdir() if p.is_dir() or p.name.lower().endswith(".pdf")]


# ----------------------------------------------------------------------
# 4. Hybrid_Visualizer: editable vector SVG + exception cleanup
# ----------------------------------------------------------------------


@needs_qt
def test_hybrid_visualizer_svg_is_editable_vector_for_leaf_node_and_placeholder(tmp_path, monkeypatch):
    import phylotracer.Hybrid_Visualizer as hv
    import ete3

    orig_save = hv.plt.savefig
    orig_render = ete3.TreeNode.render
    monkeypatch.setattr(hv.plt, "savefig", lambda *a, **kw: orig_save(*a, **{**kw, "dpi": 20}))
    monkeypatch.setattr(
        ete3.TreeNode,
        "render",
        lambda self, file_name, *a, **kw: orig_render(
            self, file_name, *a, **{**kw, "h": min(kw["h"], 240)} if "h" in kw else kw
        ),
    )

    (tmp_path / "sp.nwk").write_text("(((A:1,B:1):1,C:1):1,(D:1,E:1):1);\n")
    (tmp_path / "hyde.txt").write_text(
        "Outgroup\tP1\tHybrid\tP2\tZscore\tPvalue\tGamma\n"
        "O\tA\tB\tC\t3.0\t0.001\t0.3\n"
        "O\tA\tD\tB\t2.0\t0.02\t0.2\n"
        "O\tY\tE\tZ\t2.0\t0.02\t0.4\n"
    )

    def _group(root_elem, gid):
        return next(el for el in root_elem.iter() if el.get("id") == gid)

    for mode_args, expected_files in (
        ([], ["B", "D", "E"]),
        (["--node"], ["N0", "N1", "N2"]),
    ):
        out_name = "node_out" if mode_args else "leaf_out"
        assert run(
            monkeypatch, tmp_path, "Hybrid_Visualizer",
            "--hyde_out", "hyde.txt", "--input_sps_tree", "sp.nwk",
            *mode_args, "--output_dir", out_name,
        ) == 0
        out = tmp_path / out_name
        for stem in expected_files:
            figure_text(out / stem)
            raw = (out / f"{stem}.svg").read_text(encoding="utf-8")
            assert "<image" not in raw and "data:image/png;base64" not in raw
            root = ET.fromstring(raw)
            ids = {el.get("id") for el in root.iter() if el.get("id")}
            assert {"background", "tree_left", "tree_bottom", "heatmap", "annotations", "legend"} <= ids
            title = next(e for e in _group(root, "annotations").iter() if e.tag.endswith("}text"))
            assert float(title.get("y")) >= float(title.get("font-size")) * 0.9
            # Vector primitives and editable text must exist in tree, heatmap, and legend.
            for gid in ("tree_left", "tree_bottom"):
                g = _group(root, gid)
                assert any(el.tag.endswith(("path", "line", "polyline")) for el in g.iter())
                assert any(el.tag.endswith("text") for el in g.iter())
            g_hot = _group(root, "heatmap")
            assert any(el.tag.endswith("text") for el in g_hot.iter())
            assert any(el.tag.endswith(("path", "rect")) for el in g_hot.iter())
            legend_texts = ["".join(el.itertext()) for el in _group(root, "legend").iter() if el.tag.endswith("text")]
            assert any("1 - gamma (complement)" in t for t in legend_texts)


@needs_qt
def test_hybrid_visualizer_cleans_intermediates_on_exception(tmp_path, monkeypatch):
    import phylotracer.Hybrid_Visualizer as hv
    from ete3 import Tree

    (tmp_path / "hyde.txt").write_text(
        "Outgroup\tP1\tHybrid\tP2\tZscore\tPvalue\tGamma\n"
        "O\tA\tB\tC\t3.0\t0.001\t0.3\n"
    )
    out = tmp_path / "out"
    out.mkdir()
    monkeypatch.setattr(hv, "combine_fig", lambda *a, **kw: (_ for _ in ()).throw(RuntimeError("combine boom")))

    with pytest.raises(RuntimeError, match="combine boom"):
        hv.hyde_visual_leaf_main(str(tmp_path / "hyde.txt"), Tree("(((A:1,B:1):1,C:1):1,D:1);"), output_dir=str(out))
    assert list(out.iterdir()) == []

    with pytest.raises(RuntimeError, match="combine boom"):
        hv.hyde_visual_node_main(str(tmp_path / "hyde.txt"), Tree("(((A:1,B:1):1,C:1):1,D:1);"), output_dir=str(out))
    assert list(out.iterdir()) == []


# ----------------------------------------------------------------------
# 5. Benchmarks migration and removed PDF dependencies
# ----------------------------------------------------------------------


def test_benchmarks_scaling_migrated_to_png_svg_and_output_dir(tmp_path):
    plot_spec = importlib.util.spec_from_file_location(
        "plot_scaling", os.path.join(REPO, "benchmarks", "scaling", "plot_scaling.py")
    )
    plot_mod = importlib.util.module_from_spec(plot_spec)
    plot_spec.loader.exec_module(plot_mod)

    rows = [
        {
            "command": "Phylo_Rooter", "variant": "-", "n_trees": "10", "tips": "10",
            "n_species": "5", "threads": "1", "wall_s": "1.2", "max_rss_mb": "50.0",
            "exit_code": "0", "status": "ok", "cpus": "0", "load1_before": "0.1", "load1_after": "0.1",
        },
        {
            "command": "Phylo_Rooter", "variant": "-", "n_trees": "10", "tips": "50",
            "n_species": "10", "threads": "1", "wall_s": "3.4", "max_rss_mb": "65.0",
            "exit_code": "0", "status": "ok", "cpus": "0", "load1_before": "0.1", "load1_after": "0.1",
        },
    ]
    tsv = tmp_path / "results.tsv"
    cols = list(rows[0].keys())
    tsv.write_text("\t".join(cols) + "\n" + "\n".join("\t".join(r[c] for c in cols) for r in rows) + "\n")
    loaded = plot_mod.load(str(tsv))
    plot_mod.draw(loaded, "wall_s", "wall time (s)", str(tmp_path / "bench_time"))
    plot_mod.draw(loaded, "max_rss_mb", "peak RSS (MB)", str(tmp_path / "bench_memory"))
    for stem in ("bench_time", "bench_memory"):
        figure_text(tmp_path / stem)

    run_spec = importlib.util.spec_from_file_location(
        "run_scaling", os.path.join(REPO, "benchmarks", "scaling", "run_scaling.py")
    )
    run_mod = importlib.util.module_from_spec(run_spec)
    run_spec.loader.exec_module(run_mod)
    groups = run_mod.command_groups("/data", "/out", "Sp000", "Sp001")
    gd_cmds = {cmd: cli for cmd, _, cli in groups["gd"]}
    assert "--output_dir" in gd_cmds["GD_Visualizer"] and "--output" not in gd_cmds["GD_Visualizer"]
    assert "--output_dir" in gd_cmds["GD_Loss_Visualizer"] and "--output" not in gd_cmds["GD_Loss_Visualizer"]


def test_unused_pypdf_and_fitz_dependencies_removed():
    from phylotracer import OrthoFilter_LB, OrthoFilter_Mono, TreeTopology_Summarizer, run_info

    assert "pypdf" not in run_info.DEPENDENCIES
    assert "fitz" not in run_info.DEPENDENCIES
    for mod in (OrthoFilter_LB, OrthoFilter_Mono, TreeTopology_Summarizer):
        assert not hasattr(mod, "PdfReader") and not hasattr(mod, "PdfWriter") and not hasattr(mod, "fitz")
    for rel in ("pyproject.toml", "docs/requirements.txt", "environment.yml", "environment.lock.yml"):
        text = (Path(REPO) / rel).read_text(encoding="utf-8")
        assert "pypdf" not in text.lower() and "pymupdf" not in text.lower(), rel


def test_heatmap_legend_does_not_cover_cells():
    from phylotracer.Hybrid_Visualizer import _draw_vector_colorbar
    fig, ax = plt.subplots(figsize=(4, 4))
    try:
        bar = _draw_vector_colorbar(fig, plt.get_cmap("viridis"))
        assert ax.get_position().x1 < bar.get_position().x0
    finally:
        plt.close(fig)


def test_figure_names_must_stay_in_output_directory(tmp_path):
    from phylotracer.input_checks import check_figure_ids, InputError
    for ids in (("../x",), ("a/b",), ("x", "x")):
        with pytest.raises(InputError):
            check_figure_ids(ids, tmp_path)
    (tmp_path / "Case").touch()
    if (tmp_path / "case").exists():
        with pytest.raises(InputError, match="colliding"):
            check_figure_ids(["a.pdf", "a.PDF"], tmp_path)
    else:
        check_figure_ids(["a.pdf", "a.PDF"], tmp_path)


def test_legacy_figure_helpers_accept_original_keywords(monkeypatch):
    from phylotracer import OrthoFilter_LB as lb, OrthoFilter_Mono as mono

    assert lb.generate_tree_pdf is lb.generate_tree_figure
    assert mono.generate_pdf is mono.generate_tree_figure
    calls = []
    monkeypatch.setattr(figure_io, "merge_side_by_side_png_svg",
                        lambda *args, **kwargs: calls.append((args, kwargs)))
    lb.merge_pdfs(left_pdf="left", right_pdf="right", output_pdf="result", strip_extension=False)
    mono.merge_pdfs_side_by_side(f1="left", f2="right", out="result", strip_extension=False)
    assert calls == [(("left", "right", "result"), {"strip_extension": False})] * 2


def test_gd_visualizer_rejects_ambiguous_output_keywords():
    from phylotracer.GD_Visualizer import mark_sptree

    with pytest.raises(TypeError, match="only one"):
        mark_sptree(None, {}, {}, output_stem="one", output_pdf="two.pdf")


@needs_qt
def test_legacy_gd_keyword_renders_the_same_pair_as_output_stem(tmp_path):
    from ete3 import Tree
    from phylotracer.GD_Visualizer import mark_sptree

    for name, options in [("old", {"output_pdf": str(tmp_path / "old.pdf")}),
                          ("new", {"output_stem": str(tmp_path / "new")})]:
        paths = mark_sptree(Tree("((A:1,B:1)S1:1,C:1)S0;", format=1), {"S1": {"AABB": 1}}, {}, **options)
        assert paths == tuple(str(tmp_path / f"{name}.{ext}") for ext in ("png", "svg"))
        figure_text(tmp_path / name)
    for ext in ("png", "svg"):
        assert (tmp_path / f"old.{ext}").read_bytes() == (tmp_path / f"new.{ext}").read_bytes()


def test_legacy_directory_and_unknown_output_keywords():
    from phylotracer import _figure_compat
    from phylotracer.GD_Visualizer import mark_sptree

    assert _figure_compat.visual_directory({"pdf_dir": "old"}) == "old"
    assert _figure_compat.visual_directory({"visual_dir": "new", "pdf_dir": "old"}) == "new"
    with pytest.raises(TypeError, match="output_typo"):
        mark_sptree(None, {}, {}, output_typo="ignored")
