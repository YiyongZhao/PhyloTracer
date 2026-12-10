"""Helpers shared by the release-preparation tests (command-line runs on small trees)."""

import os
import subprocess
import sys

from ete3 import Tree

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))

# five species, A-D duplicated once: one GD at the (A,B,C,D) node
TREE_GD = (
    "((((A_1:1,B_1:1)90:1,(C_1:1,D_1:1)90:1)95:1,"
    "((A_2:1,B_2:1)90:1,(C_2:1,D_2:1)90:1)95:1)99:1,E_1:3);"
)
TREE_NO_GD = "(((A_1:1,B_1:1)90:1,(C_1:1,D_1:1)90:1)95:1,E_1:3);"
TREE_UNROOTED = "((A_1:1,B_1:1)90:1,(C_1:1,D_1:1)90:1,E_1:3);"
SPECIES_TREE = "(((A,B),(C,D)),E);"
SPECIES_TREE_POLYTOMY = "((A,B,C,D),E);"
SPECIES_TREE_UNROOTED = "((A,B),(C,D),E);"


def cli(cwd, *args, hashseed="0", extra_env=None):
    """Run ``python -m phylotracer.Phylo_Tracer`` in ``cwd`` and return the process."""
    env = dict(os.environ, PYTHONPATH=REPO, PYTHONHASHSEED=str(hashseed),
               QT_QPA_PLATFORM="offscreen", MPLBACKEND="Agg")
    if extra_env:
        env.update(extra_env)
    return subprocess.run(
        [sys.executable, "-m", "phylotracer.Phylo_Tracer", *[str(a) for a in args]],
        cwd=str(cwd), env=env, capture_output=True, text=True,
    )


def write_inputs(tmp_path, trees, species_tree=SPECIES_TREE, extra_genes=()):
    """Write tree files, ``gf.txt``, ``imap``, ``len`` and ``sp.nwk`` into ``tmp_path``.

    ``trees`` maps family IDs to Newick strings. Genes are named ``Species_n``.
    Returns the set of gene names.
    """
    lines, genes = [], set(extra_genes)
    for name, nwk in trees.items():
        (tmp_path / f"{name}.nwk").write_text(nwk + "\n")
        lines.append(f"{name}\t{tmp_path / (name + '.nwk')}")
        genes |= set(Tree(nwk).get_leaf_names())
    (tmp_path / "gf.txt").write_text("\n".join(lines) + "\n")
    (tmp_path / "imap").write_text("".join(f"{g}\t{g.split('_')[0]}\n" for g in sorted(genes)))
    (tmp_path / "len").write_text("".join(f"{g}\t100\n" for g in sorted(genes)))
    if species_tree is not None:
        (tmp_path / "sp.nwk").write_text(species_tree + "\n")
    return genes


def no_traceback(proc):
    return "Traceback (most recent call last)" not in proc.stderr


def run_main(monkeypatch, cwd, *args):
    """Run the command line in this process (so that tests can patch functions).

    Returns the exit code. The working directory is restored by ``monkeypatch``.
    """
    from phylotracer import Phylo_Tracer

    monkeypatch.chdir(cwd)
    monkeypatch.setattr(sys, "argv", ["PhyloTracer", *[str(a) for a in args]])
    try:
        Phylo_Tracer.main()
    except SystemExit as exc:
        return exc.code if isinstance(exc.code, int) else (0 if exc.code is None else 1)
    return 0


def skipped_rows(path):
    """Rows of a ``skipped_trees.tsv`` as dictionaries."""
    lines = open(str(path)).read().splitlines()
    header = lines[0].split("\t")
    assert header == ["tree_id", "tree_path", "stage", "category", "reason"], header
    return [dict(zip(header, line.split("\t"))) for line in lines[1:]]
