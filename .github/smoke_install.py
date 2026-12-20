"""Exercise a wheel or image from an empty directory without the source tree."""
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

with tempfile.TemporaryDirectory() as work:
    root = Path(work)
    (root / "tree.nwk").write_text("((a:1,b:1),c);")
    (root / "trees.tsv").write_text("family\ttree.nwk\n")
    prefix = (["docker", "run", "--rm", "--user", f"{os.getuid()}:{os.getgid()}",
               "-e", "HOME=/tmp", "-v", f"{work}:/data", "phylotracer"]
              if sys.argv[1] == "docker" else [sys.argv[1]])
    command = prefix + ["BranchLength_NumericConverter", "--input_GF_list", "trees.tsv", "--output_dir", "out"]
    subprocess.run(command, cwd=work, check=True)
    info = json.loads((root / "out/run_info.json").read_text())
    assert info["status"] == "finished" and info["n_trees_listed"] == 1
    assert len(info["source_sha256"]) == 64
    assert (root / "out/family.nwk").stat().st_size
    assert subprocess.run(command, cwd=work).returncode == 2
