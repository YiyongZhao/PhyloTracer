"""``run_info.json``: what was run, with which inputs and which software.

Every run that passes the input checks writes this file into its output
directory: once when the command starts (``status`` is ``running``) and again
when it ends (``finished`` or ``failed``, with the exit code). A run that is
refused because of its input (exit code 2) writes nothing.
"""
from __future__ import annotations

import datetime
import hashlib
import json
import os
import platform
import subprocess
import sys
import tempfile
import time

from pathlib import Path

from phylotracer._version import __version__


def source_digest():
    """Stable identifier even for snapshots built without Git metadata."""
    data = hashlib.sha256()
    for path in sorted(Path(__file__).parent.glob("*.py")):
        if path.name != "_revision.py":
            data.update(path.name.encode() + b"\0" + hashlib.sha256(path.read_bytes()).digest())
    return data.hexdigest()


RUN_INFO_FILE = "run_info.json"

# distribution names of the packages whose installed versions are recorded
DEPENDENCIES = (
    "ete3", "numpy", "pandas", "scipy", "matplotlib", "seaborn", "tqdm",
    "biopython", "pypdf", "pillow", "phyde", "PyQt5", "six", "lxml",
)

# options that name one input file (argparse attribute, option)
FILE_OPTIONS = (
    ("input_imap", "--input_imap"),
    ("input_sps_tree", "--input_sps_tree"),
    ("input_gene_length", "--input_gene_length"),
    ("input_taxa", "--input_taxa"),
    ("gd_result", "--gd_result"),
    ("gd_loss_result", "--gd_loss_result"),
    ("hyde_out", "--hyde_out"),
    ("heatmap_matrix", "--heatmap_matrix"),
    ("input_fasta", "--input_fasta"),
    ("species_a_gff", "--species_a_gff"),
    ("reference_panel", "--reference_panel"),
    ("panel_alignments", "--panel_alignments"),
    ("species_b_gff", "--species_b_gff"),
    ("species_a_lens", "--species_a_lens"),
    ("species_b_lens", "--species_b_lens"),
    ("visual_chr_a", "--visual_chr_a"),
    ("visual_chr_b", "--visual_chr_b"),
    ("micro_parent2_gff", "--micro_parent2_gff"),
    ("input_synteny_blocks", "--input_synteny_blocks"),
    # added after Duet R3-35 (run_info.json lacked them although the docs say "every input file")
    ("outgroup", "--outgroup"),                    # Phylo_Rooter species list
    ("subgenome_labels", "--subgenome_labels"),    # Hybrid_Tracer
    ("gene_blocks", "--gene_blocks"),
    ("lineage_map", "--lineage_map"),
)
# options that name a two-column list of files (argparse attribute of the user's file, option)
LIST_OPTIONS = (
    ("input_GF_list_user", "--input_GF_list"),
    ("input_Seq_GF_list_user", "--input_Seq_GF_list"),
)


def sha256_of_file(path: str):
    """Hex SHA-256 of a file, or ``None`` when it cannot be read."""
    digest = hashlib.sha256()
    try:
        with open(path, "rb") as handle:
            for block in iter(lambda: handle.read(1 << 20), b""):
                digest.update(block)
    except OSError:
        return None
    return digest.hexdigest()


def _now() -> str:
    return datetime.datetime.now(datetime.timezone.utc).astimezone().isoformat(timespec="seconds")


def git_commit():
    """Commit of the source tree this package is imported from, if it is a git checkout.

    Returns ``(commit, modified)``; both ``None`` for an unstamped snapshot
    (no ``.git`` next to the package directory) or when git cannot be run.
    """
    source_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if not os.path.exists(os.path.join(source_dir, ".git")):
        try:
            from phylotracer._revision import REVISION
        except ImportError:
            return None, None
        return REVISION
    try:
        commit = subprocess.run(
            ["git", "-C", source_dir, "rev-parse", "HEAD"],
            capture_output=True, text=True, timeout=20,
        )
        if commit.returncode != 0:
            return None, None
        changed = subprocess.run(
            ["git", "-C", source_dir, "status", "--porcelain", "--untracked-files=no", "--", "phylotracer"],
            capture_output=True, text=True, timeout=60,
        )
        modified = bool(changed.stdout.strip()) if changed.returncode == 0 else None
        return commit.stdout.strip(), modified
    except (OSError, subprocess.SubprocessError):
        return None, None


def dependency_versions() -> dict:
    """Installed versions of the packages PhyloTracer uses (absent ones are left out)."""
    try:
        from importlib import metadata
    except ImportError:  # Python < 3.8
        return {}
    versions = {}
    for name in DEPENDENCIES:
        try:
            versions[name] = metadata.version(name)
        except Exception:
            continue
    return versions


def _file_entry(option: str, path: str) -> dict:
    entry = {"option": option, "path": path}
    if os.path.isdir(path):
        entry["type"] = "directory"
        files = {}
        for root, _, names in os.walk(path):
            for name in names:
                full = os.path.join(root, name)
                files[os.path.relpath(full, path)] = sha256_of_file(full)
        entry["files"] = dict(sorted(files.items()))
        return entry
    entry["sha256"] = sha256_of_file(path)
    try:
        entry["size_bytes"] = os.path.getsize(path)
    except OSError:
        entry["size_bytes"] = None
    return entry


def _list_entry(option: str, path: str) -> dict:
    """A list file and every file it names (paths relative to the list's directory)."""
    entry = _file_entry(option, path)
    listed = {}
    base = os.path.dirname(os.path.abspath(path))
    try:
        with open(path, "r", encoding="utf-8", errors="replace") as handle:
            for raw in handle:
                line = raw.rstrip("\r\n")
                if not line.strip() or line.lstrip().startswith("#"):
                    continue
                parts = line.split("\t", 1) if "\t" in line else line.split(None, 1)
                if len(parts) < 2:
                    continue
                key, value = parts[0].strip(), parts[1].strip()
                full = value if os.path.isabs(value) else os.path.abspath(os.path.join(base, value))
                listed[key] = {"path": full, "sha256": sha256_of_file(full)}
    except OSError:
        pass
    combined = hashlib.sha256()
    for key in sorted(listed):
        combined.update(f"{key}\t{listed[key]['sha256']}\n".encode("utf-8"))
    entry["n_listed_files"] = len(listed)
    # one number for the whole set: SHA-256 over the lines "<ID>\t<sha256 of the file>\n", sorted by ID
    entry["listed_files_sha256"] = combined.hexdigest()
    entry["listed_files"] = listed
    return entry


def collect_inputs(args) -> list:
    """SHA-256 of every input file named on the command line or in a list file."""
    inputs = []
    for attr, option in LIST_OPTIONS:
        value = getattr(args, attr, None)
        if isinstance(value, str) and value:
            inputs.append(_list_entry(option, value))
    for attr, option in FILE_OPTIONS:
        value = getattr(args, attr, None)
        if isinstance(value, str) and value and os.path.exists(value):
            inputs.append(_file_entry(option, value))
    for attr, option in (("gene_categories", "--gene_categories"), ("micro_synteny", "--micro_synteny"),
                         ("synteny", "--synteny")):
        for value in getattr(args, attr, None) or []:
            if os.path.exists(value):
                inputs.append(_file_entry(option, value))
    return inputs


class RunInfo:
    """Collects the provenance of one run and writes it as JSON."""

    def __init__(self, command: str, argv: list, launch_dir: str):
        self._t0 = time.time()
        commit, modified = git_commit()
        self.data = {
            "phylotracer_version": __version__,
            "git_commit": commit,
            "source_sha256": source_digest(),
            "git_source_modified": modified,
            "command": command,
            "command_line": list(argv),
            "working_directory": launch_dir,
            "output_directory": None,
            "start_time": _now(),
            "end_time": None,
            "duration_seconds": None,
            "status": "running",
            "exit_code": None,
            "error": None,
            "n_trees_listed": None,
            "n_trees_skipped": None,
            "n_trees_skipped_by_category": None,
            "python_version": platform.python_version(),
            "python_implementation": platform.python_implementation(),
            "python_executable": sys.executable,
            "platform": platform.platform(),
            "dependencies": dependency_versions(),
            "inputs": [],
        }
        self.path = None

    def start(self, path: str, args) -> None:
        """Hash the inputs and write the file for the first time."""
        self.path = path
        self.data["output_directory"] = os.path.dirname(os.path.abspath(path))
        self.data["inputs"] = collect_inputs(args)
        self._write()

    def finish(self, exit_code: int, error=None, n_trees_listed=None, n_trees_skipped=None,
               n_trees_skipped_by_category=None) -> None:
        """Record how the run ended and write the file again."""
        if self.path is None:
            return
        self.data["end_time"] = _now()
        self.data["duration_seconds"] = round(time.time() - self._t0, 3)
        self.data["exit_code"] = exit_code
        self.data["status"] = "finished" if exit_code == 0 else "failed"
        self.data["error"] = error
        self.data["n_trees_listed"] = n_trees_listed
        self.data["n_trees_skipped"] = n_trees_skipped
        self.data["n_trees_skipped_by_category"] = n_trees_skipped_by_category
        self._write()

    def _write(self) -> None:
        directory = os.path.dirname(os.path.abspath(self.path))
        temp = tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=directory, delete=False)
        try:
            with temp:
                json.dump(self.data, temp, indent=2, ensure_ascii=False)
                temp.write("\n")
            os.replace(temp.name, self.path)
        except BaseException:
            Path(temp.name).unlink(missing_ok=True)
            raise
