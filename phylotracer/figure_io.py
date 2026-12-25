"""Shared figure output helpers ensuring every PhyloTracer plot writes PNG and SVG only."""

from __future__ import annotations

import base64
import io
import os
import re
import xml.etree.ElementTree as ET
from typing import Iterable, Sequence, Tuple

from PIL import Image

FIGURE_EXTENSIONS = (".pdf", ".png", ".svg", ".jpg", ".jpeg", ".eps", ".ps", ".tif", ".tiff")
SVG_NS = "http://www.w3.org/2000/svg"
XLINK_NS = "http://www.w3.org/1999/xlink"

ET.register_namespace("", SVG_NS)
ET.register_namespace("xlink", XLINK_NS)

_LENGTH_RE = re.compile(r"^\s*([0-9]+(?:\.[0-9]+)?)\s*([a-zA-Z%]*)\s*$")
_UNIT_TO_PT = {
    "": 1.0,
    "px": 0.75,
    "pt": 1.0,
    "mm": 72.0 / 25.4,
    "cm": 72.0 / 2.54,
    "in": 72.0,
}


def figure_stem(path: str | os.PathLike) -> str:
    """Return ``path`` without a trailing image/PDF extension."""
    text = os.fspath(path)
    root, ext = os.path.splitext(text)
    if ext.lower() in FIGURE_EXTENSIONS:
        return root
    return text


def figure_paths(path: str | os.PathLike) -> Tuple[str, str]:
    """Return ``(<stem>.png, <stem>.svg)`` for a figure path or stem."""
    stem = figure_stem(path)
    return f"{stem}.png", f"{stem}.svg"


def save_matplotlib_figure(
    fig,
    path: str | os.PathLike,
    *,
    dpi: int = 300,
    **savefig_kwargs,
) -> Tuple[str, str]:
    """Save a matplotlib figure as both ``.png`` and ``.svg`` (no other formats)."""
    import matplotlib as mpl

    png_path, svg_path = figure_paths(path)
    png_kwargs = dict(savefig_kwargs)
    svg_kwargs = dict(savefig_kwargs)
    png_kwargs.setdefault("dpi", dpi)
    svg_kwargs.pop("dpi", None)

    metadata = png_kwargs.get("metadata")
    if isinstance(metadata, dict):
        png_meta = {k: v for k, v in metadata.items() if k != "CreationDate"}
        if png_meta:
            png_kwargs["metadata"] = png_meta
        else:
            png_kwargs.pop("metadata", None)
        svg_meta = {("Date" if k == "CreationDate" else k): v for k, v in metadata.items()}
        if svg_meta:
            svg_kwargs["metadata"] = svg_meta
        else:
            svg_kwargs.pop("metadata", None)

    fig.savefig(png_path, **png_kwargs)
    with mpl.rc_context({"svg.fonttype": "none", "svg.hashsalt": "phylotracer"}):
        fig.savefig(svg_path, **svg_kwargs)
    return png_path, svg_path


def render_ete_tree(
    tree,
    path: str | os.PathLike,
    tree_style=None,
    *,
    png_dpi: int = 300,
    **render_kwargs,
) -> Tuple[str, str]:
    """Render an ETE tree as both ``.png`` and ``.svg`` (no other formats)."""
    png_path, svg_path = figure_paths(path)
    png_kwargs = dict(render_kwargs)
    svg_kwargs = dict(render_kwargs)
    png_kwargs.setdefault("dpi", png_dpi)
    svg_kwargs.pop("dpi", None)
    if tree_style is not None:
        png_kwargs["tree_style"] = tree_style
        svg_kwargs["tree_style"] = tree_style
    tree.render(svg_path, **svg_kwargs)
    tree.render(png_path, **png_kwargs)
    return png_path, svg_path


def save_pil_png_and_svg(image: Image.Image, path: str | os.PathLike) -> Tuple[str, str]:
    """Save a PIL image as ``.png`` and an SVG wrapper embedding the exact raster image."""
    png_path, svg_path = figure_paths(path)
    image.save(png_path, format="PNG")
    buf = io.BytesIO()
    image.save(buf, format="PNG")
    encoded = base64.b64encode(buf.getvalue()).decode("ascii")
    width, height = image.size
    svg_text = (
        f'<?xml version="1.0" encoding="UTF-8"?>\n'
        f'<svg xmlns="{SVG_NS}" width="{width}" height="{height}" viewBox="0 0 {width} {height}">\n'
        f'  <image width="{width}" height="{height}" href="data:image/png;base64,{encoded}"/>\n'
        f"</svg>\n"
    )
    with open(svg_path, "w", encoding="utf-8") as handle:
        handle.write(svg_text)
    return png_path, svg_path


def _parse_svg_length(value: str | None) -> float | None:
    if not value:
        return None
    match = _LENGTH_RE.match(value)
    if not match:
        return None
    number = float(match.group(1))
    unit = match.group(2).lower()
    return number * _UNIT_TO_PT.get(unit, 1.0)


def _svg_dimensions(root: ET.Element) -> Tuple[float, float, float, float]:
    """Return ``(min_x, min_y, width, height)`` in SVG user units."""
    viewbox = root.get("viewBox")
    if viewbox:
        parts = [float(v) for v in re.split(r"[\s,]+", viewbox.strip()) if v]
        if len(parts) == 4 and parts[2] > 0 and parts[3] > 0:
            return parts[0], parts[1], parts[2], parts[3]
    width = _parse_svg_length(root.get("width")) or 100.0
    height = _parse_svg_length(root.get("height")) or 100.0
    return 0.0, 0.0, width, height


def _prefix_svg_ids(root: ET.Element, prefix: str) -> None:
    """Prefix ``id`` attributes and local ``#id`` references to avoid collisions when merging SVGs."""
    id_map = {}
    for elem in root.iter():
        old_id = elem.get("id")
        if old_id:
            new_id = f"{prefix}{old_id}"
            id_map[old_id] = new_id
            elem.set("id", new_id)
    if not id_map:
        return
    url_re = re.compile(r"url\(#([^)]+)\)")
    for elem in root.iter():
        for attr, val in list(elem.attrib.items()):
            if attr == "id" or not val:
                continue
            if attr in ("href", f"{{{XLINK_NS}}}href") and val.startswith("#"):
                target = val[1:]
                if target in id_map:
                    elem.set(attr, f"#{id_map[target]}")
            elif "url(#" in val:
                elem.set(
                    attr,
                    url_re.sub(lambda m: f"url(#{id_map.get(m.group(1), m.group(1))})", val),
                )


def _load_svg_panel(svg_path: str, prefix: str) -> Tuple[ET.Element, float, float, float, float]:
    tree = ET.parse(svg_path)
    root = tree.getroot()
    min_x, min_y, width, height = _svg_dimensions(root)
    _prefix_svg_ids(root, prefix)
    return root, min_x, min_y, width, height


def merge_side_by_side_png_svg(
    left_path: str | os.PathLike,
    right_path: str | os.PathLike,
    output_path: str | os.PathLike,
) -> Tuple[str, str]:
    """Merge two panel figures (each having ``.png`` and ``.svg``) horizontally."""
    left_png, left_svg = figure_paths(left_path)
    right_png, right_svg = figure_paths(right_path)
    out_png, out_svg = figure_paths(output_path)

    with Image.open(left_png) as img1, Image.open(right_png) as img2:
        rgb1 = img1.convert("RGB")
        rgb2 = img2.convert("RGB")
        canvas = Image.new("RGB", (rgb1.width + rgb2.width, max(rgb1.height, rgb2.height)), "white")
        canvas.paste(rgb1, (0, 0))
        canvas.paste(rgb2, (rgb1.width, 0))
        canvas.save(out_png, format="PNG")

    root1, x1, y1, w1, h1 = _load_svg_panel(left_svg, "left_")
    root2, x2, y2, w2, h2 = _load_svg_panel(right_svg, "right_")
    total_w = w1 + w2
    total_h = max(h1, h2)

    merged = ET.Element(
        f"{{{SVG_NS}}}svg",
        {
            "width": f"{total_w:.2f}",
            "height": f"{total_h:.2f}",
            "viewBox": f"0 0 {total_w:.2f} {total_h:.2f}",
        },
    )
    ET.SubElement(
        merged,
        f"{{{SVG_NS}}}rect",
        {"x": "0", "y": "0", "width": f"{total_w:.2f}", "height": f"{total_h:.2f}", "fill": "white"},
    )
    g1 = ET.SubElement(merged, f"{{{SVG_NS}}}g", {"transform": f"translate({-x1:.4f},{-y1:.4f})"})
    for child in list(root1):
        g1.append(child)
    g2 = ET.SubElement(merged, f"{{{SVG_NS}}}g", {"transform": f"translate({w1 - x2:.4f},{-y2:.4f})"})
    for child in list(root2):
        g2.append(child)

    ET.ElementTree(merged).write(out_svg, encoding="utf-8", xml_declaration=True)
    return out_png, out_svg


def merge_grid_png_svg(
    panel_paths: Sequence[str | os.PathLike],
    output_path: str | os.PathLike,
    pages: Iterable[Sequence[Tuple[int, float, float, float, float]]],
    page_w: float,
    page_h: float,
    *,
    dpi_scale: float = 300.0 / 72.0,
) -> Tuple[str, str]:
    """Merge multiple tree panels into one grid ``.png`` and one grid ``.svg``.

    Each item in ``pages`` is a sequence of ``(panel_index, box_x, box_y, box_w, box_h)``
    in points with top-left origin. If there are multiple pages, pages are stacked
    vertically so the output remains strictly one ``.png`` and one ``.svg``.
    """
    page_list = list(pages)
    if not page_list:
        raise ValueError("No pages to merge")

    out_png, out_svg = figure_paths(output_path)
    total_h_pt = page_h * len(page_list)

    # 1. PNG grid
    canvas_w = max(1, int(round(page_w * dpi_scale)))
    canvas_h = max(1, int(round(total_h_pt * dpi_scale)))
    canvas = Image.new("RGB", (canvas_w, canvas_h), "white")

    # 2. SVG grid
    merged = ET.Element(
        f"{{{SVG_NS}}}svg",
        {
            "width": f"{page_w:.2f}pt",
            "height": f"{total_h_pt:.2f}pt",
            "viewBox": f"0 0 {page_w:.2f} {total_h_pt:.2f}",
        },
    )
    ET.SubElement(
        merged,
        f"{{{SVG_NS}}}rect",
        {"x": "0", "y": "0", "width": f"{page_w:.2f}", "height": f"{total_h_pt:.2f}", "fill": "white"},
    )

    for page_idx, page_items in enumerate(page_list):
        y_offset_pt = page_idx * page_h
        for panel_idx, box_x, box_y, box_w, box_h in page_items:
            panel_png, panel_svg = figure_paths(panel_paths[panel_idx])

            with Image.open(panel_png) as img:
                rgb = img.convert("RGB")
                target_w = max(1, int(round(box_w * dpi_scale)))
                target_h = max(1, int(round(box_h * dpi_scale)))
                scale = min(target_w / max(1, rgb.width), target_h / max(1, rgb.height))
                new_w = max(1, int(round(rgb.width * scale)))
                new_h = max(1, int(round(rgb.height * scale)))
                resized = rgb.resize((new_w, new_h), Image.Resampling.LANCZOS)
                paste_x = int(round(box_x * dpi_scale)) + (target_w - new_w) // 2
                paste_y = int(round((y_offset_pt + box_y) * dpi_scale)) + (target_h - new_h) // 2
                canvas.paste(resized, (paste_x, paste_y))

            root, min_x, min_y, src_w, src_h = _load_svg_panel(panel_svg, f"p{panel_idx}_")
            svg_scale = min(box_w / max(1e-6, src_w), box_h / max(1e-6, src_h))
            draw_w = src_w * svg_scale
            draw_h = src_h * svg_scale
            tx = box_x + (box_w - draw_w) / 2.0 - min_x * svg_scale
            ty = y_offset_pt + box_y + (box_h - draw_h) / 2.0 - min_y * svg_scale
            group = ET.SubElement(
                merged,
                f"{{{SVG_NS}}}g",
                {"transform": f"translate({tx:.4f},{ty:.4f}) scale({svg_scale:.6f})"},
            )
            for child in list(root):
                group.append(child)

    canvas.save(out_png, format="PNG")
    ET.ElementTree(merged).write(out_svg, encoding="utf-8", xml_declaration=True)
    return out_png, out_svg
