#!/usr/bin/env bash
# Install PhyloTracer from this checkout with pip, including PyQt5 for the commands that draw trees.
# PhyloTracer supports Python 3.12 only; conda users can use environment.yml instead.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
PY="${PYTHON:-python}"
if ! "$PY" -c 'import sys; sys.exit(0 if sys.version_info[:2] == (3, 12) else 1)'; then
    echo "Error: PhyloTracer needs Python 3.12; found $("$PY" --version 2>&1)." >&2
    echo "Create one with: conda create -n phylotracer python=3.12 -y && conda activate phylotracer" >&2
    exit 1
fi
"$PY" -m pip install ".[viz]"
PhyloTracer --version
