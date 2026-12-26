"""Shared figure output helpers ensuring every PhyloTracer plot writes PNG and SVG only."""

from __future__ import annotations

import base64
import errno
import io
import os
import re
import shutil
import struct
import tempfile
import xml.etree.ElementTree as ET
from typing import Callable, Iterable, Sequence, Tuple

from PIL import Image

from phylotracer._figure_compat import LEGACY_EXTENSIONS

FIGURE_EXTENSIONS = (".png", ".svg", *LEGACY_EXTENSIONS)
PNG_SIGNATURE = b"\x89PNG\r\n\x1a\n"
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


def figure_stem(path: str | os.PathLike, *, strip_extension: bool = True) -> str:
    """Return ``path``, stripping a recognized figure extension when ``strip_extension`` is True.

    Pass ``strip_extension=False`` when ``path`` ends in a biological identifier
    (such as a gene-family ID or species name) so IDs like ``family.svg`` or
    ``family.png`` never collide with ``family``.
    """
    text = os.fspath(path)
    if not strip_extension:
        return text
    root, ext = os.path.splitext(text)
    if ext.lower() in FIGURE_EXTENSIONS:
        return root
    return text


def figure_paths(path: str | os.PathLike, *, strip_extension: bool = True) -> Tuple[str, str]:
    """Return ``(<stem>.png, <stem>.svg)`` for a figure path or biological-ID stem."""
    stem = figure_stem(path, strip_extension=strip_extension)
    return f"{stem}.png", f"{stem}.svg"


def figure_paths_for_id(directory: str | os.PathLike, identifier: str) -> Tuple[str, str]:
    """Return ``(<directory>/<identifier>.png, <directory>/<identifier>.svg)`` without stripping ID suffixes."""
    return figure_paths(os.path.join(os.fspath(directory), identifier), strip_extension=False)


def _unlink_quiet(path: str | os.PathLike | None) -> None:
    if not path:
        return
    try:
        os.unlink(path)
    except OSError:
        pass


def validate_png_file(path: str | os.PathLike) -> None:
    """Raise ``ValueError`` unless ``path`` is a non-empty, well-formed PNG image."""
    p = os.fspath(path)
    if not os.path.isfile(p) or os.path.getsize(p) == 0:
        raise ValueError(f"Expected non-empty PNG file: {p}")
    with open(p, "rb") as handle:
        head = handle.read(24)
    if len(head) < 24 or head[:8] != PNG_SIGNATURE or head[12:16] != b"IHDR":
        raise ValueError(f"File is not a valid PNG image: {p}")
    width, height = struct.unpack(">II", head[16:24])
    if width <= 0 or height <= 0:
        raise ValueError(f"PNG has invalid dimensions ({width}x{height}): {p}")
    with Image.open(p) as img:
        if img.format != "PNG" or img.width <= 0 or img.height <= 0:
            raise ValueError(f"File is not a valid PNG image: {p}")
        img.load()


def validate_svg_file(path: str | os.PathLike) -> None:
    """Raise ``ValueError`` unless ``path`` is a non-empty, parseable SVG document."""
    p = os.fspath(path)
    if not os.path.isfile(p) or os.path.getsize(p) == 0:
        raise ValueError(f"Expected non-empty SVG file: {p}")
    with open(p, "rb") as handle:
        data = handle.read()
    if data.startswith(b"%PDF-") or data.startswith(PNG_SIGNATURE):
        raise ValueError(f"File is not a valid SVG document: {p}")
    try:
        root = ET.fromstring(data)
    except ET.ParseError as exc:
        raise ValueError(f"File is not valid SVG XML ({exc}): {p}") from exc
    if not (root.tag == "svg" or root.tag.endswith("}svg")):
        raise ValueError(f"SVG root element expected, got {root.tag!r}: {p}")
    if len(list(root)) == 0:
        raise ValueError(f"SVG document has no drawable content: {p}")


def _ensure_targets_absent(png_path: str, svg_path: str) -> None:
    for target in (png_path, svg_path):
        if os.path.lexists(target):
            raise FileExistsError(f"Output figure already exists: {target}")


def _make_temp_pair(png_path: str) -> Tuple[str, str]:
    out_dir = os.path.dirname(os.path.abspath(png_path)) or "."
    safe_base = "figure"
    fd_png, tmp_png = tempfile.mkstemp(prefix=f".{safe_base}.", suffix=".tmp.png", dir=out_dir)
    os.close(fd_png)
    try:
        fd_svg, tmp_svg = tempfile.mkstemp(prefix=f".{safe_base}.", suffix=".tmp.svg", dir=out_dir)
        os.close(fd_svg)
    except BaseException:
        _unlink_quiet(tmp_png)
        raise
    return tmp_png, tmp_svg


def _link_exclusive(src: str, dst: str) -> os.stat_result:
    """Publish without clobbering a file or symlink, returning the new file identity."""
    try:
        identity = os.stat(src)
        os.link(src, dst)
        return identity
    except FileExistsError:
        raise
    except OSError as exc:
        if exc.errno not in (errno.EPERM, errno.EXDEV, errno.ENOTSUP, errno.EOPNOTSUPP):
            raise
    fd = os.open(dst, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o666)
    identity = os.fstat(fd)
    try:
        with os.fdopen(fd, "wb") as out_handle, open(src, "rb") as in_handle:
            shutil.copyfileobj(in_handle, out_handle)
    except BaseException:
        _remove_owned(dst, identity)
        raise
    return identity


def _remove_owned(path: str, identity: os.stat_result) -> None:
    """Do not delete a different file that replaced a failed publication."""
    try:
        if os.path.samestat(identity, os.lstat(path)):
            os.unlink(path)
    except FileNotFoundError:
        pass


def write_figure_pair(
    path: str | os.PathLike,
    write_png: Callable[[str], None],
    write_svg: Callable[[str], None],
    *,
    strip_extension: bool = True,
) -> Tuple[str, str]:
    """Stage and validate both files, then publish each exclusively with rollback.

    If either write or validation fails, neither target file is created and no
    existing files are overwritten.
    """
    png_path, svg_path = figure_paths(path, strip_extension=strip_extension)
    _ensure_targets_absent(png_path, svg_path)
    tmp_png, tmp_svg = _make_temp_pair(png_path)
    try:
        write_png(tmp_png)
        validate_png_file(tmp_png)
        write_svg(tmp_svg)
        validate_svg_file(tmp_svg)
        identity = _link_exclusive(tmp_png, png_path)
        try:
            _link_exclusive(tmp_svg, svg_path)
        except BaseException:
            _remove_owned(png_path, identity)
            raise
        return png_path, svg_path
    finally:
        _unlink_quiet(tmp_png)
        _unlink_quiet(tmp_svg)


def save_matplotlib_figure(
    fig,
    path: str | os.PathLike,
    *,
    dpi: int = 300,
    strip_extension: bool = True,
    **savefig_kwargs,
) -> Tuple[str, str]:
    """Save a matplotlib figure as both ``.png`` and ``.svg`` (no other formats)."""
    import matplotlib as mpl

    png_kwargs = dict(savefig_kwargs)
    svg_kwargs = dict(savefig_kwargs)
    # Always match the encoded data to the output extension.
    png_kwargs["format"] = "png"
    svg_kwargs["format"] = "svg"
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
        svg_meta.setdefault("Date", None)
        svg_kwargs["metadata"] = svg_meta
    else:
        svg_kwargs["metadata"] = {"Date": None}

    def _save_png(tmp_png: str) -> None:
        fig.savefig(tmp_png, **png_kwargs)

    def _save_svg(tmp_svg: str) -> None:
        with mpl.rc_context({"svg.fonttype": "none", "svg.hashsalt": "phylotracer"}):
            fig.savefig(tmp_svg, **svg_kwargs)

    return write_figure_pair(
        path,
        _save_png,
        _save_svg,
        strip_extension=strip_extension,
    )


def render_ete_tree(
    tree,
    path: str | os.PathLike,
    tree_style=None,
    *,
    png_dpi: int = 300,
    strip_extension: bool = True,
    **render_kwargs,
) -> Tuple[str, str]:
    """Render an ETE tree as both ``.png`` and ``.svg`` (no other formats)."""
    png_kwargs = dict(render_kwargs)
    svg_kwargs = dict(render_kwargs)
    png_kwargs.setdefault("dpi", png_dpi)
    svg_kwargs.pop("dpi", None)
    if tree_style is not None:
        png_kwargs["tree_style"] = tree_style
        svg_kwargs["tree_style"] = tree_style

    def _render_png(tmp_png: str) -> None:
        tree.render(tmp_png, **png_kwargs)

    def _render_svg(tmp_svg: str) -> None:
        tree.render(tmp_svg, **svg_kwargs)

    return write_figure_pair(
        path,
        _render_png,
        _render_svg,
        strip_extension=strip_extension,
    )


def save_pil_png_and_svg(
    image: Image.Image,
    path: str | os.PathLike,
    *,
    strip_extension: bool = True,
) -> Tuple[str, str]:
    """Save a PIL image as ``.png`` and an SVG wrapper embedding the exact raster image.

    Retained for backward API compatibility; vector plots should write native
    SVG primitives via :func:`write_figure_pair`, :func:`save_matplotlib_figure`,
    or :func:`render_ete_tree`.
    """

    def _write_png(tmp_png: str) -> None:
        image.save(tmp_png, format="PNG")

    def _write_svg(tmp_svg: str) -> None:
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
        with open(tmp_svg, "w", encoding="utf-8") as handle:
            handle.write(svg_text)

    return write_figure_pair(
        path,
        _write_png,
        _write_svg,
        strip_extension=strip_extension,
    )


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
    *,
    strip_extension: bool = True,
) -> Tuple[str, str]:
    """Merge two panel figures (each having ``.png`` and ``.svg``) horizontally."""
    left_png, left_svg = figure_paths(left_path, strip_extension=strip_extension)
    right_png, right_svg = figure_paths(right_path, strip_extension=strip_extension)

    def _write_png(tmp_png: str) -> None:
        with Image.open(left_png) as img1, Image.open(right_png) as img2:
            rgb1 = img1.convert("RGB")
            rgb2 = img2.convert("RGB")
            canvas = Image.new("RGB", (rgb1.width + rgb2.width, max(rgb1.height, rgb2.height)), "white")
            canvas.paste(rgb1, (0, 0))
            canvas.paste(rgb2, (rgb1.width, 0))
            canvas.save(tmp_png, format="PNG")

    def _write_svg(tmp_svg: str) -> None:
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

        ET.ElementTree(merged).write(tmp_svg, encoding="utf-8", xml_declaration=True)

    return write_figure_pair(
        output_path,
        _write_png,
        _write_svg,
        strip_extension=strip_extension,
    )


def merge_grid_png_svg(
    panel_paths: Sequence[str | os.PathLike],
    output_path: str | os.PathLike,
    pages: Iterable[Sequence[Tuple[int, float, float, float, float]]],
    page_w: float,
    page_h: float,
    *,
    dpi_scale: float = 300.0 / 72.0,
    strip_extension: bool = True,
) -> Tuple[str, str]:
    """Merge multiple tree panels into one grid ``.png`` and one grid ``.svg``.

    Each item in ``pages`` is a sequence of ``(panel_index, box_x, box_y, box_w, box_h)``
    in points with top-left origin. If there are multiple pages, pages are stacked
    vertically so the output remains strictly one ``.png`` and one ``.svg``.
    """
    page_list = list(pages)
    if not page_list:
        raise ValueError("No pages to merge")

    total_h_pt = page_h * len(page_list)

    def _write_png(tmp_png: str) -> None:
        canvas_w = max(1, int(round(page_w * dpi_scale)))
        canvas_h = max(1, int(round(total_h_pt * dpi_scale)))
        canvas = Image.new("RGB", (canvas_w, canvas_h), "white")
        for page_idx, page_items in enumerate(page_list):
            y_offset_pt = page_idx * page_h
            for panel_idx, box_x, box_y, box_w, box_h in page_items:
                panel_png, _ = figure_paths(panel_paths[panel_idx], strip_extension=strip_extension)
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
        canvas.save(tmp_png, format="PNG")

    def _write_svg(tmp_svg: str) -> None:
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
                _, panel_svg = figure_paths(panel_paths[panel_idx], strip_extension=strip_extension)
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
        ET.ElementTree(merged).write(tmp_svg, encoding="utf-8", xml_declaration=True)

    return write_figure_pair(
        output_path,
        _write_png,
        _write_svg,
        strip_extension=strip_extension,
    )
