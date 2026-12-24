"""Carry the original revision through both direct wheels and sdist builds."""
import subprocess
from pathlib import Path

from setuptools.command.build_py import build_py
from setuptools.command.sdist import sdist


def stamp(root):
    if not Path(".git").exists():
        return  # An sdist already contains the original stamp.
    try:
        def git(*args):
            return subprocess.check_output(["git", *args], text=True, timeout=20).strip()
        sha = git("rev-parse", "HEAD")
        dirty = bool(git("status", "--porcelain", "--", "phylotracer"))
    except (OSError, subprocess.SubprocessError):
        return
    path = Path(root) / "phylotracer" / "_revision.py"
    path.write_text(f"REVISION = {sha!r}, {dirty!r}\n", encoding="utf-8")


class BuildPy(build_py):
    def run(self):
        super().run()
        if not self.editable_mode:
            stamp(self.build_lib)


class Sdist(sdist):
    def make_release_tree(self, base_dir, files):
        super().make_release_tree(base_dir, files)
        stamp(base_dir)
