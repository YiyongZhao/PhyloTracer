"""Unit tests for shared PNG+SVG-only figure output helpers."""

from __future__ import annotations

import xml.etree.ElementTree as ET

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image

from phylotracer.figure_io import (
    figure_paths,
    figure_stem,
    merge_grid_png_svg,
    merge_side_by_side_png_svg,
    save_matplotlib_figure,
    save_pil_png_and_svg,
)


def test_figure_stem_and_paths_strip_known_extensions(tmp_path):
    for ext in (".pdf", ".PDF", ".png", ".svg", ".jpg", ".eps", ".tiff"):
        assert figure_stem(tmp_path / f"plot{ext}") == str(tmp_path / "plot")
    assert figure_stem(tmp_path / "plot.v1") == str(tmp_path / "plot.v1")
    png_path, svg_path = figure_paths(tmp_path / "out.pdf")
    assert png_path.endswith("out.png") and svg_path.endswith("out.svg")


def test_save_matplotlib_figure_writes_only_png_and_svg(tmp_path):
    fig, ax = plt.subplots(figsize=(3, 2))
    ax.plot([0, 1], [0, 1])
    ax.set_title("Dual format")
    png_path, svg_path = save_matplotlib_figure(
        fig, tmp_path / "chart.pdf", dpi=150, metadata={"CreationDate": None}
    )
    plt.close(fig)
    assert sorted(p.name for p in tmp_path.iterdir()) == ["chart.png", "chart.svg"]
    assert open(png_path, "rb").read(8) == b"\x89PNG\r\n\x1a\n"
    root = ET.parse(svg_path).getroot()
    assert root.tag.endswith("svg")


def test_save_pil_png_and_svg_writes_both(tmp_path):
    img = Image.new("RGB", (40, 20), "navy")
    png_path, svg_path = save_pil_png_and_svg(img, tmp_path / "combo")
    assert sorted(p.name for p in tmp_path.iterdir()) == ["combo.png", "combo.svg"]
    assert open(png_path, "rb").read(8) == b"\x89PNG\r\n\x1a\n"
    svg_text = open(svg_path, encoding="utf-8").read()
    assert 'width="40"' in svg_text and 'height="20"' in svg_text and "data:image/png;base64," in svg_text


def _make_panel(path_stem, label, color):
    img = Image.new("RGB", (50, 30), color)
    img.save(f"{path_stem}.png", format="PNG")
    svg = (
        '<svg xmlns="http://www.w3.org/2000/svg" width="50" height="30" viewBox="0 0 50 30">'
        f'<defs><clipPath id="c1"><rect width="50" height="30"/></clipPath></defs>'
        f'<g clip-path="url(#c1)"><text x="5" y="15">{label}</text></g>'
        "</svg>"
    )
    with open(f"{path_stem}.svg", "w", encoding="utf-8") as fh:
        fh.write(svg)


def test_merge_side_by_side_and_grid_preserve_labels_and_write_png_svg_only(tmp_path):
    p1 = tmp_path / "p1"
    p2 = tmp_path / "p2"
    _make_panel(p1, "LEFT_LABEL", "red")
    _make_panel(p2, "RIGHT_LABEL", "blue")

    side_out = tmp_path / "side"
    side_png, side_svg = merge_side_by_side_png_svg(p1, p2, side_out)
    with Image.open(side_png) as im:
        assert im.size == (100, 30)
    side_xml = open(side_svg, encoding="utf-8").read()
    assert "LEFT_LABEL" in side_xml and "RIGHT_LABEL" in side_xml
    assert 'id="left_c1"' in side_xml and 'id="right_c1"' in side_xml
    assert not (tmp_path / "side.pdf").exists()

    grid_out = tmp_path / "grid"
    grid_png, grid_svg = merge_grid_png_svg(
        [p1, p2],
        grid_out,
        [[(0, 10, 10, 80, 40), (1, 100, 10, 80, 40)]],
        page_w=200.0,
        page_h=100.0,
        dpi_scale=2.0,
    )
    with Image.open(grid_png) as im:
        assert im.size == (400, 200)
    grid_xml = open(grid_svg, encoding="utf-8").read()
    assert "LEFT_LABEL" in grid_xml and "RIGHT_LABEL" in grid_xml
    assert not (tmp_path / "grid.pdf").exists()
