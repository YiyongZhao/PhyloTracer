"""The CI workflow must not hide failures, and the example comparison it runs must be strict."""

import gzip
import importlib.util
import os
import re

import pytest

from _release_helpers import REPO

WORKFLOW = os.path.join(REPO, ".github", "workflows", "ci.yml")
COMPARE = os.path.join(REPO, "example_data", "compare_example_outputs.py")


def _workflow_lines():
    """Workflow text without comment lines."""
    with open(WORKFLOW, encoding="utf-8") as handle:
        return [line for line in handle.read().splitlines() if not line.lstrip().startswith("#")]


def _compare_module():
    spec = importlib.util.spec_from_file_location("compare_example_outputs", COMPARE)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


# ----------------------------------------------------------------------
# workflow file
# ----------------------------------------------------------------------

def test_workflow_has_no_step_that_hides_a_failure():
    text = "\n".join(_workflow_lines())
    for masking in ("--exit-zero", "|| true", "continue-on-error", "|| echo", "set +e"):
        assert masking not in text, f"the workflow must not contain {masking!r}"


def test_workflow_matrix_is_the_declared_python_range():
    with open(os.path.join(REPO, "pyproject.toml"), encoding="utf-8") as handle:
        declared = re.findall(r'"Programming Language :: Python :: (3\.\d+)"', handle.read())
    matrix = [line for line in _workflow_lines() if line.strip().startswith("python-version: [")]
    assert len(matrix) == 1, matrix
    assert re.findall(r'"(3\.\d+)"', matrix[0]) == declared


def test_workflow_has_the_four_jobs_and_their_key_commands():
    text = "\n".join(_workflow_lines())
    for job in ("  lint:", "  test:", "  examples:", "  package:"):
        assert f"\n{job}\n" in text, job
    assert "ruff check . --output-format full" in text
    assert "python -m pytest tests" in text
    assert "bash example_data/run_all_examples.sh" in text
    assert "python example_data/compare_example_outputs.py" in text
    assert "python -m build" in text and "PhyloTracer\" --version" in text


def test_workflow_exercises_installed_commands_and_plotting():
    text = "\n".join(_workflow_lines())
    for required in ("import yaml", "--junitxml",
                     "sphinx -W", "test_release_viz_output_dir.py", "smoke_install.py",
                     "PNG and SVG", ".png", ".svg"):
        assert required in text
    for removed in ("poppler-utils", "pdftoppm", 'find render -name "*.pdf"'):
        assert removed not in text


def test_workflow_is_valid_yaml():
    import yaml
    with open(WORKFLOW, encoding="utf-8") as handle:
        data = yaml.safe_load(handle)
    assert set(data["jobs"]) == {"lint", "test", "examples", "package", "docker", "macos", "docs"}
    for name, job in data["jobs"].items():
        assert job["runs-on"] == ("macos-latest" if name == "macos" else "ubuntu-latest") and job["steps"], name
        for step in job["steps"]:
            assert "uses" in step or "run" in step, (name, step)


# ----------------------------------------------------------------------
# comparison of example outputs
# ----------------------------------------------------------------------

def _make_run(tmp_path, content, name="table.tsv"):
    run, example = tmp_path / "run", tmp_path / "example_data"
    (run / "m03").mkdir(parents=True)
    reference = example / "03_PhyloTree_CollapseExpand" / "collapse_expand_tree"
    reference.mkdir(parents=True)
    (reference / "table.tsv").write_text("id\tvalue\nA\t-9.015040738995172\nB\t2\n")
    (run / "m03" / name).write_text(content)
    (run / "m03" / "run_info.json").write_text("{}")
    (run / "m03" / "skipped_trees.tsv").write_text("tree_id\n")
    (run / "m03" / "stderr.log").write_text("log\n")
    return str(run), str(example)


def _report(module, run, example):
    report = module.compare_with_reference(run, example)
    # the other example steps are not part of this small run
    report["missing"] = [m for m in report["missing"] if m[1] != "<run directory>"]
    return report


def test_comparison_accepts_identical_files_and_ignores_logs_and_run_info(tmp_path):
    module = _compare_module()
    report = _report(module, *_make_run(tmp_path, "id\tvalue\nA\t-9.015040738995172\nB\t2\n"))
    assert report["different"] == [] and report["missing"] == [] and report["notes"] == []


def test_comparison_accepts_last_digit_float_noise_and_says_so(tmp_path):
    module = _compare_module()
    report = _report(module, *_make_run(tmp_path, "id\tvalue\nA\t-9.015040738995173\nB\t2\n"))
    assert report["different"] == [] and report["missing"] == []
    assert len(report["notes"]) == 1 and "last digits" in report["notes"][0]


@pytest.mark.parametrize("content,status", [
    ("id\tvalue\nA\t-9.0151\nB\t2\n", "content"),            # a real numerical difference
    ("id\tvalue\nA\t-9.015040738995172\nB\t3\n", "content"),  # another value
    ("id\tvalue\nB\t2\nA\t-9.015040738995172\n", "order"),    # same rows, other order
    ("id\tvalue\nA\t-9.015040738995172\nC\t2\n", "content"),  # other text
])
def test_comparison_rejects_real_differences(tmp_path, content, status):
    module = _compare_module()
    report = _report(module, *_make_run(tmp_path, content))
    assert report["different"] == [("m03", "table.tsv", status)]


def test_comparison_reports_outputs_without_reference_and_references_without_output(tmp_path):
    module = _compare_module()
    run, example = _make_run(tmp_path, "id\tvalue\n", name="unexpected.tsv")
    report = _report(module, run, example)
    assert ("m03", "unexpected.tsv", "no reference file") in report["missing"]
    assert any(m[1] == "table.tsv" and "not produced" in m[2] for m in report["missing"])
    assert module.main([run, "--example-dir", example]) == 1


def test_every_example_step_with_text_outputs_has_a_reference_entry():
    module = _compare_module()
    with open(os.path.join(REPO, "example_data", "run_all_examples.sh"), encoding="utf-8") as handle:
        steps = re.findall(r"^run_cmd (\S+) ", handle.read(), re.M)
    assert len(steps) == 21 and "m15_hyde" in steps
    figures_only = {"m09", "m11", "m13", "m16"} | {s for s in steps if s.startswith(("m09", "m11", "m13", "m16"))}
    assert set(module.REFERENCE_MAP) | figures_only >= set(steps)
    for target in module.REFERENCE_MAP.values():
        paths = target.values() if isinstance(target, dict) else [target]
        for rel in paths:
            assert os.path.exists(os.path.join(REPO, "example_data", rel)), rel


def test_ortho_retriever_standalone_entry_forwards_to_the_cli():
    # found by the lint job: the old __main__ block used two names that were not imported;
    # Every module's __main__ block only forwards to the PhyloTracer CLI
    with open(os.path.join(REPO, "phylotracer", "Ortho_Retriever.py"), encoding="utf-8") as handle:
        source = handle.read()
    assert "from phylotracer.Phylo_Tracer import main" in source
    assert "argparse" not in source.split("if __name__ ==")[-1]


def test_six_is_declared_because_ete3_imports_it_without_declaring_it():
    # found by the package job: wheel installed into a clean virtual environment,
    # "PhyloTracer --version" -> ModuleNotFoundError: No module named 'six' (raised inside ete3)
    with open(os.path.join(REPO, "pyproject.toml"), encoding="utf-8") as handle:
        block = re.search(r"^dependencies = \[(.*?)^\]", handle.read(), re.S | re.M).group(1)
    assert '"six"' in block


@pytest.mark.parametrize("sep", [b",", b"\t"])
def test_comparison_preserves_empty_cells_and_integer_ids(sep):
    compare = _compare_module()._same_up_to_float_noise
    assert not compare(sep.join([b"", b"CEC_0030366", b""]), sep.join([b"", b"", b"CEC_0030366"]))
    assert not compare(b"2000000000", b"2000000001")


def test_matrix_gene_ids_always_match_literally(tmp_path):
    module = _compare_module()
    run = tmp_path / "hyde_gene_matrices_unified.csv"
    ref = str(run) + ".gz"
    with gzip.open(ref, "wb") as handle:
        handle.write(b"group_6,group_7\n1.0000000001,\n")
    for row in (b",1.0000000001", b"1.0000000002,"):
        run.write_bytes(b"group_6,group_7\n" + row + b"\n")
        assert module.compare_files(str(run), ref) == "content"


def _write_valid_pair(directory, stem):
    from PIL import Image

    directory.mkdir(parents=True, exist_ok=True)
    png_path = directory / f"{stem}.png"
    svg_path = directory / f"{stem}.svg"
    png_path.parent.mkdir(parents=True, exist_ok=True)
    Image.new("RGB", (8, 8), "white").save(png_path, format="PNG")
    svg_path.write_text(
        '<svg xmlns="http://www.w3.org/2000/svg" width="8" height="8" viewBox="0 0 8 8">'
        '<rect x="0" y="0" width="8" height="8" fill="white"/></svg>\n',
        encoding="utf-8",
    )


def test_comparison_enforces_paired_valid_png_svg_and_rejects_pdfs(tmp_path):
    module = _compare_module()
    run, example = _make_run(tmp_path, "id\tvalue\nA\t-9.015040738995172\nB\t2\n")
    run_path = tmp_path / "run"

    # Valid plotting steps pass
    _write_valid_pair(run_path / "m16", "ari")
    _write_valid_pair(run_path / "m11_relaxed", "gd_visualizer")
    _write_valid_pair(run_path / "m16", "ard")
    report = _report(module, run, example)
    assert report["different"] == [] and report["missing"] == []

    # Removing both files must also fail, even when the remaining pair is valid.
    for ext in ("png", "svg"):
        (run_path / "m16" / f"ari.{ext}").unlink()
    assert any(m[:2] == ("m16", "ari.png") for m in _report(module, run, example)["missing"])
    _write_valid_pair(run_path / "m16", "ari")

    # Reject the retired format in any step regardless of extension case.
    for name in ("leak.PDF", "leak.PdF", "leak.pdf"):
        leaked = run_path / "m03" / name
        leaked.write_bytes(b"%PDF-1.4\n")
        report = _report(module, run, example)
        assert ("m03", name, "unexpected figure format (expected PNG and SVG)") in report["missing"]
        leaked.unlink()

    # Missing matching SVG is rejected
    (run_path / "m16" / "ard.svg").unlink()
    report = _report(module, run, example)
    assert any(m[0] == "m16" and m[1] == "ard.svg" and "missing matching SVG" in m[2] for m in report["missing"])
    _write_valid_pair(run_path / "m16", "ard")

    # Wrong format (PDF disguised as PNG) is rejected
    (run_path / "m11_relaxed" / "gd_visualizer.png").write_bytes(b"%PDF-1.4\nfake png")
    report = _report(module, run, example)
    assert any(m[0] == "m11_relaxed" and m[1] == "gd_visualizer.png" and "invalid PNG" in m[2] for m in report["missing"])
    _write_valid_pair(run_path / "m11_relaxed", "gd_visualizer")

    # Empty or malformed SVG is rejected
    (run_path / "m11_relaxed" / "gd_visualizer.svg").write_text("<svg xmlns='http://www.w3.org/2000/svg'/>", encoding="utf-8")
    report = _report(module, run, example)
    assert any(m[0] == "m11_relaxed" and m[1] == "gd_visualizer.svg" and "empty SVG" in m[2] for m in report["missing"])

    (run_path / "m11_relaxed" / "gd_visualizer.svg").write_text(
        '<svg xmlns="http://www.w3.org/2000/svg"><rect/><image href="data:image/png;base64,AA=="/></svg>'
    )
    assert any("embedded raster" in m[2] for m in _report(module, run, example)["missing"])

    # m15_hyde requires PNG+SVG for all three plots (never PDF)
    hyde_dir = run_path / "m15_hyde"
    hyde_ref = tmp_path / "example_data" / "15_Hybrid_Tracer" / "hyde_reference"
    hyde_dir.mkdir()
    hyde_ref.mkdir(parents=True)
    (hyde_dir / "hybrid_summary.txt").write_text("ok\n")
    (hyde_ref / "hybrid_summary.txt").write_text("ok\n")
    for stem in ("prescreen_topologies", "sister_pair_counts", "stage2_site_patterns"):
        _write_valid_pair(hyde_dir / "figures", stem)
    _write_valid_pair(run_path / "m11_relaxed", "gd_visualizer")
    report = _report(module, run, example)
    assert report["missing"] == []
    (hyde_dir / "figures" / "stage2_site_patterns.png").unlink()
    report = _report(module, run, example)
    assert any(m[0] == "m15_hyde" and "stage2_site_patterns.png" in m[1] for m in report["missing"])
