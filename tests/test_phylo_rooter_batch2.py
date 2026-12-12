"""Phylo_Rooter's choice must depend only on the unrooted input tree.

Background (review 2026-12-05):
- A2: an input already rooted on some edge was used as the starting tree, so
  the same unrooted tree written with different roots could get different
  results (multi-copy trees only).
"""

import contextlib
import io
import logging
import os

import pytest
from ete3 import PhyloTree, Tree

from phylotracer import (
    gene_id_transfer,
    read_and_return_dict,
    rename_input_tre,
)
import phylotracer.Phylo_Rooter as PR


def _all_rootings(newick):
    """The same unrooted tree written rooted on every edge (root edge split in half)."""
    t = Tree(newick)
    out = []
    for i, node in enumerate([n for n in t.traverse() if not n.is_root()]):
        c = t.copy()
        target = c.search_nodes(name=node.name)[0] if node.is_leaf() else c.get_common_ancestor(node.get_leaf_names())
        if target is c:
            continue
        c.set_outgroup(target)
        out.append(c)
    return out


def _root_split(t, keep_copy_suffix=False):
    return frozenset(frozenset(c.get_leaf_names()) for c in t.children)


def _run_rooter(tmp_path, trees):
    """Run root_main exactly as the CLI does; return {tid: rooted Tree}."""
    gf, imap = [], {}
    for tid, t in trees.items():
        p = tmp_path / f"{tid}.nwk"
        p.write_text(t.write(format=0) + "\n")
        gf.append(f"{tid}\t{p}")
        for lf in t.get_leaf_names():
            imap[lf] = lf.split("_")[0]
    (tmp_path / "gf.txt").write_text("\n".join(gf) + "\n")
    (tmp_path / "imap.txt").write_text("".join(f"{k}\t{v}\n" for k, v in imap.items()))
    (tmp_path / "sp.nwk").write_text(SP_SIM + "\n")
    g2n, n2g, _, t2v = gene_id_transfer(str(tmp_path / "imap.txt"))
    rsp = rename_input_tre(PhyloTree(str(tmp_path / "sp.nwk")), t2v)
    tre = read_and_return_dict(str(tmp_path / "gf.txt"))
    out = tmp_path / "rooted"
    out.mkdir()
    old = os.getcwd()
    os.environ["PHYLTR_OUTPUT_DIR_EXPLICIT"] = "1"
    os.chdir(out)
    logging.disable(logging.CRITICAL)
    try:
        with contextlib.redirect_stderr(io.StringIO()):
            PR.root_main(tre, g2n, n2g, rsp)
    finally:
        os.chdir(old)
        logging.disable(logging.NOTSET)
    return {tid: Tree(str(out / f"{tid}.nwk")) for tid in trees}


SP_SIM = "(((A,B),(C,D)),((E,F),G));"
# multi-copy trees with a duplication, a loss and unequal rates
MULTI = [
    "((((A_1:0.3,B_1:0.2)95:0.1,(C_1:0.25,D_1:0.3)90:0.15)88:0.2,((A_2:0.4,B_2:0.35)92:0.1,C_2:0.5)70:0.3)85:0.4,((E_1:0.3,F_1:0.25)99:0.2,G_1:0.6)97:0.4);",
    "(((A_1:0.2,(B_1:0.3,B_2:0.25)80:0.1)75:0.2,(C_1:0.2,D_1:0.4)93:0.1)90:0.3,(((E_1:0.2,F_1:0.3)99:0.1,G_1:0.5)95:0.2,((E_2:0.4,F_2:0.2)60:0.3,G_2:0.3)66:0.2)81:0.5);",
]


@pytest.mark.parametrize("newick", MULTI)
def test_root_choice_does_not_depend_on_how_the_input_is_rooted(tmp_path, newick):
    trees = {f"r{i}": t for i, t in enumerate(_all_rootings(newick))}
    unrooted = Tree(newick)
    # ete3-safe unrooting that keeps the root-edge length
    a, b = unrooted.children
    inner, other = (a, b) if not a.is_leaf() else (b, a)
    other.dist += inner.dist
    inner.delete(preserve_branch_length=False)
    trees["unrooted"] = unrooted
    res = _run_rooter(tmp_path, trees)
    splits = {tid: _root_split(t) for tid, t in res.items()}
    assert len(set(splits.values())) == 1, splits
