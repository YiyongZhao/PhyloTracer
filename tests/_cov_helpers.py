"""Helpers shared by the coverage tests (``test_cov_*.py``).

The command line is run in this process (``run``) so that coverage sees the
code; ``run_main`` from ``_release_helpers`` restores the working directory,
and ``run`` also restores the environment variable the command sets.
"""

import importlib.util
import os
import re
import shutil

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("MPLBACKEND", "Agg")

from _release_helpers import REPO, run_main  # noqa: E402

EXAMPLES = os.path.join(REPO, "example_data")

HAS_PYQT5 = importlib.util.find_spec("PyQt5") is not None
needs_qt = pytest.mark.skipif(not HAS_PYQT5, reason="PyQt5 is not installed (ete3 tree drawing needs it)")


def example(*parts):
    """Absolute path of a file under ``example_data``."""
    return os.path.join(EXAMPLES, *parts)


def run(monkeypatch, cwd, *args):
    """Run ``PhyloTracer <args>`` in this process in ``cwd``; return the exit code."""
    monkeypatch.setenv("PHYLTR_OUTPUT_DIR_EXPLICIT", "0")
    monkeypatch.setenv("MPLBACKEND", "Agg")
    return run_main(monkeypatch, cwd, *args)


def copy_example(tmp_path, folder, *names):
    """Copy files of one example folder into ``tmp_path``; return ``tmp_path``."""
    for name in names:
        src = example(folder, name)
        dst = tmp_path / name
        if os.path.isdir(src):
            shutil.copytree(src, dst)
        else:
            shutil.copy(src, dst)
    return tmp_path


def pdf_has_label(text, label):
    """Qt may insert spaces between glyphs. Keep words on the same line and counts intact."""
    words = [r" *".join(map(re.escape, word)) for word in label.split()]
    pattern = r"(?<!\w)" + r"[ \t]+".join(words) + r"(?!\w)"
    if label[-1].isdigit():
        pattern += r"(?![ \t]*\d)"
    return bool(re.search(pattern, text))


def pdf_text(path):
    """Assert that ``path`` is a non-empty, parseable PDF; return the text of all pages."""
    from pypdf import PdfReader

    path = str(path)
    assert os.path.isfile(path), path
    assert os.path.getsize(path) > 0, path
    with open(path, "rb") as handle:
        assert handle.read(5) == b"%PDF-", path
    reader = PdfReader(path)
    assert len(reader.pages) >= 1, path
    return "\n".join(page.extract_text() or "" for page in reader.pages)


def png_shape(path):
    """Assert that ``path`` is a non-empty, parseable PNG; return its array shape."""
    import matplotlib.image as mpimg

    path = str(path)
    assert os.path.isfile(path), path
    assert os.path.getsize(path) > 0, path
    with open(path, "rb") as handle:
        assert handle.read(8) == b"\x89PNG\r\n\x1a\n", path
    image = mpimg.imread(path)
    assert image.shape[0] > 10 and image.shape[1] > 10, image.shape
    return image.shape


def svg_text(path):
    """Assert that ``path`` is a non-empty, parseable SVG; return extracted text content."""
    import xml.etree.ElementTree as ET

    path = str(path)
    assert os.path.isfile(path), path
    assert os.path.getsize(path) > 0, path
    root = ET.parse(path).getroot()
    assert root.tag.endswith("svg"), root.tag
    texts = [
        "".join(elem.itertext()).strip()
        for elem in root.iter()
        if elem.tag.endswith("text") or elem.tag.endswith("tspan")
    ]
    return "\n".join(t for t in texts if t)


def figure_text(stem_or_path):
    """Assert both ``<stem>.png`` and ``<stem>.svg`` exist (and no ``.pdf``), returning SVG text."""
    from phylotracer.figure_io import figure_paths, figure_stem

    stem = figure_stem(stem_or_path)
    png_path, svg_path = figure_paths(stem)
    assert not os.path.exists(f"{stem}.pdf"), f"unexpected PDF output: {stem}.pdf"
    png_shape(png_path)
    return svg_text(svg_path)


def write_gf(tmp_path, trees, name="gf.txt"):
    """Write Newick strings ``{family: newick}`` as files and a gene-tree list; return the list path."""
    lines = []
    for family, newick in trees.items():
        path = tmp_path / f"{family}.nwk"
        path.write_text(newick + "\n")
        lines.append(f"{family}\t{path}")
    gf = tmp_path / name
    gf.write_text("\n".join(lines) + "\n")
    return gf


def write_imap(tmp_path, genes, name="imap"):
    """Write ``gene<TAB>species`` lines (species = text before the first underscore)."""
    path = tmp_path / name
    path.write_text("".join(f"{g}\t{g.split('_')[0]}\n" for g in sorted(genes)))
    return path


# ---------------------------------------------------------------- figure content (SVG)

def svg_also(monkeypatch):
    """Make every ete3 ``render`` to ``*.pdf`` or ``*.png`` also write the same drawing to ``*.svg``.

    The SVG lets a test read what was drawn: each face is a group with a
    translation, texts carry their own colour, rectangles and pie wedges carry
    the group's fill colour.
    """
    import ete3

    original = ete3.TreeNode.render

    def render(self, file_name, *args, **kwargs):
        result = original(self, file_name, *args, **kwargs)
        if str(file_name).lower().endswith((".pdf", ".png")):
            original(self, str(file_name)[:-4] + ".svg", *args, **kwargs)
        return result

    monkeypatch.setattr(ete3.TreeNode, "render", render)


def svg_items(path):
    """Drawn items of an ete3/Qt SVG as dictionaries.

    ``kind`` is ``text``, or ``rect``, ``path`` or ``circle`` for filled shapes; ``x``/``y`` are the
    translation of the item's group, ``fill`` its colour (lower case), ``text``
    the string of a text item and ``d`` the outline of a path.
    """
    import html
    import re

    content = open(str(path), encoding="utf-8").read()
    items = []
    for match in re.finditer(r"<g ([^>]*)>(.*?)</g>", content, flags=re.S):
        attrs, body = match.groups()
        transform = re.search(r'transform="matrix\(([^)]*)\)"', attrs)
        if transform is None:
            continue
        values = [float(v) for v in transform.group(1).split(",")]
        x, y = values[4], values[5]
        group_fill = re.search(r'fill="([^"]*)"', attrs)
        group_fill = group_fill.group(1).lower() if group_fill else None
        for text in re.finditer(r"<text ([^>]*)>([^<]*)</text>", body):
            fill = re.search(r'fill="([^"]*)"', text.group(1))
            items.append({"kind": "text", "x": x, "y": y, "fill": fill.group(1).lower() if fill else group_fill,
                          "text": html.unescape(text.group(2))})
        for shape in re.finditer(r"<(rect|path|circle)\b([^>]*)/>", body):
            if group_fill in (None, "none"):
                continue  # outlines (borders, branches), not filled marks
            d = re.search(r'\bd="([^"]*)"', shape.group(2))
            items.append({"kind": shape.group(1), "x": x, "y": y, "fill": group_fill,
                          "d": d.group(1) if d else None})
    return items


def svg_texts(path):
    """Text items of an SVG drawing (see :func:`svg_items`)."""
    return [item for item in svg_items(path) if item["kind"] == "text"]


def pie_fraction(d):
    """Share of the full circle covered by one Qt pie wedge outline ``M c L start ... end L c``."""
    import math
    import re

    points = [tuple(float(v) for v in p) for p in re.findall(r"(-?[\d.]+),(-?[\d.]+)", d)]
    if "C" not in d:
        return 0.0
    (cx, cy), start, end = points[0], points[1], points[-2]

    def angle(p):
        return math.degrees(math.atan2(-(p[1] - cy), p[0] - cx))

    sweep = (angle(end) - angle(start)) % 360.0
    if math.isclose(sweep, 0.0, abs_tol=1e-3):
        return 1.0
    return sweep / 360.0


def rows_by_label(items, labels):
    """Items drawn in the row of each label text (a leaf's faces start at its label and stack downwards).

    An item belongs to the row of label ``L`` when it lies between 15 % of the
    row spacing above ``L`` and 65 % below it.
    """
    anchors = {item["text"]: item["y"] for item in items if item["kind"] == "text" and item["text"] in labels}
    ys = sorted(anchors.values())
    spacing = min((b - a for a, b in zip(ys, ys[1:])), default=100.0)
    rows = {label: [] for label in anchors}
    for item in items:
        for label, y in anchors.items():
            if y - 0.15 * spacing <= item["y"] <= y + 0.65 * spacing:
                rows[label].append(item)
    return rows
