"""Phylo_Rooter fallback (1.1.0, 5_revision/41): a tree for which neither a clean outgroup branch nor the
outgroup rule gives a root is rooted on the branch with the fewest duplications x 2 + losses.

Held-out simulations (5_revision/41, every tree forced through the fallback): this rule recovered the true root
in 0.75 of trees against 0.38 for the six-criterion score it replaces (0.42 with re-fitted weights)."""

import csv
import random

from ete3 import PhyloTree, Tree

import phylotracer.Phylo_Rooter as PR
from _release_helpers import cli, write_inputs

SPECIES = "((O1,O2),(A,((B,C),(D,E))));"


def _random_tree(rng, n_leaves, polytomies=False):
    names = [f"{rng.choice(['O1', 'O2', 'A', 'B', 'C', 'D', 'E'])}_{k}" for k in range(n_leaves)]
    tree = PhyloTree()
    tree.populate(n_leaves, names_library=names, random_branches=True)
    if polytomies:
        for node in list(tree.traverse()):
            if not node.is_leaf() and not node.is_root() and rng.random() < 0.2:
                node.delete()
    return tree


def _canon(all_leaves, side):
    side = frozenset(side)
    return frozenset(all_leaves - side) if min(all_leaves) in side else side


def _brute_force(tree, species_tree):
    """2D+L of every branch by re-rooting a copy and reconciling it (the reference)."""
    all_leaves = frozenset(tree.get_leaf_names())
    costs = {}
    for node in tree.traverse():
        if node.is_root():
            continue
        cand = PR._candidate_from_leaf_names("x", node.get_leaf_names())
        rooted = PR._materialize_root_candidate(tree, cand)
        split = _canon(all_leaves, rooted.children[0].get_leaf_names())
        costs[split] = PR._duplication_loss_cost(rooted, species_tree)
    return costs


def test_min_duplication_loss_root_equals_brute_force_on_random_trees():
    rng = random.Random("r41")
    species_tree = Tree(SPECIES)
    for k in range(120):
        tree = PR._canonical_start_tree(_random_tree(rng, rng.choice([4, 6, 12, 30]), polytomies=k % 3 == 0))
        costs = _brute_force(tree, species_tree)
        got = PR._min_duplication_loss_root(tree, species_tree)
        best = min(costs.values())
        tied = sorted((s for s, c in costs.items() if c == best), key=sorted)
        rooted = PR._materialize_root_candidate(tree, got["candidate"])
        split = _canon(frozenset(tree.get_leaf_names()), rooted.children[0].get_leaf_names())
        assert got["cost"] == best
        assert split == tied[0]                       # ties: sorted leaf names of the canonical side
        assert got["n_tied"] == len(tied)
        ranked = sorted(costs.values())
        assert got["gap"] == ranked[1] - ranked[0]


def test_fallback_is_used_only_when_the_rule_has_no_candidate(tmp_path):
    # the outgroup genes sit at a polytomy: no clean branch, and the rule scores only nodes with three sides
    poly = "(O1_1:1,A_1:1,O1_2:1,(B_1:1,C_1:1):1,A_2:1);"
    clean = "((O1_1:1,O2_1:1):1,(A_1:1,((B_1:1,C_1:1):1,(D_1:1,E_1:1):1):1):1);"
    write_inputs(tmp_path, {"POLY": poly, "CLEAN": clean}, species_tree=SPECIES)
    p = cli(tmp_path, "Phylo_Rooter", "--input_GF_list", "gf.txt", "--input_imap", "imap",
            "--input_sps_tree", "sp.nwk", "--output_dir", "o")
    assert p.returncode == 0, p.stderr[-1500:]
    out = tmp_path / "o"
    with open(out / "stat_matrix.csv") as fh:
        rows = {r["Tree"].rsplit("_", 1)[0]: r for r in csv.DictReader(fh)}
    assert rows["POLY"]["root_method"] == "duplication_loss" and rows["CLEAN"]["root_method"] == "outgroup"
    with open(out / "root_basis.tsv") as fh:
        basis = {r["tree_id"]: r["root_basis"] for r in csv.DictReader(fh, delimiter="\t")}
    assert basis == {"POLY": "duplication_loss", "CLEAN": "outgroup"}
    header = (out / "stat_matrix.csv").read_text().splitlines()[0].split(",")
    assert header == ["Tree"] + PR.STAT_MATRIX_ROOT_COLUMNS
    # the written root has the lowest 2D+L of all branches of the input
    written = Tree(str(out / "POLY.nwk"))
    costs = _brute_force(PR._canonical_start_tree(Tree(poly)), Tree(SPECIES))
    split = _canon(frozenset(written.get_leaf_names()), written.children[0].get_leaf_names())
    assert costs[split] == min(costs.values())
