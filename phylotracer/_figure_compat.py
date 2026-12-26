"""Translate historical figure arguments and names at the public API boundary."""

from __future__ import annotations

LEGACY_EXTENSIONS = (".pdf", ".jpg", ".jpeg", ".eps", ".ps", ".tif", ".tiff")


def resolve_output_stem(output_stem: str | None, *, output_pdf: str | None = None) -> str:
    """Support the former keyword without accepting misspelled arguments."""
    if output_pdf is not None:
        if output_stem is not None:
            raise TypeError("Specify only one output stem")
        return output_pdf
    return "phylotracer_gd_visualizer" if output_stem is None else output_stem


def visual_directory(context: dict) -> str:
    """Accept worker contexts constructed with the former directory key."""
    return context["visual_dir"] if "visual_dir" in context else context["pdf_dir"]


def merge_pdfs(left_pdf: str, right_pdf: str, output_pdf: str, *, strip_extension: bool = True) -> None:
    """Forward the original long-branch filter keyword arguments."""
    from phylotracer.OrthoFilter_LB import merge_tree_figures

    merge_tree_figures(left_pdf, right_pdf, output_pdf, strip_extension=strip_extension)


def long_branch_aliases(render):
    """Keep previous imports working, including star imports."""
    return {"generate_tree_pdf": render, "merge_pdfs": merge_pdfs}


def monophyly_aliases(render, merge):
    """Expose the former names for callers using the original signatures."""
    return {"generate_pdf": render, "merge_pdfs_side_by_side": merge}
