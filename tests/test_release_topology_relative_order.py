"""A8: relative topology groups must not depend on the order of the input list.

``S`` agrees with both four-species trees on the species they share, but the two
four-species trees disagree with each other. Before the fix the greedy grouping
started from the first listed tree, so listing ``S`` first gave one group of
three and listing a four-species tree first gave groups of two and one.

The command uses the fast implementation ``group_relative_topologies`` (species
bitmasks, one class per topology string). The straightforward implementation
with ete3 ``robinson_foulds`` (``process_tree_with_ids`` on
``canonical_tree_order``) is the reference it must reproduce exactly.
"""

import itertools
import random

from ete3 import Tree

from phylotracer.TreeTopology_Summarizer import (
    canonical_tree_order,
    group_relative_topologies,
    process_tree_with_ids,
    rooted_species_clusters,
    same_topology_on_shared_species,
)

from _release_helpers import cli, skipped_rows

TREES = {
    "S": "((A_1,B_1),C_1);",
    "X1": "(((A_1,B_1),C_1),D_1);",
    "X2": "(((A_1,B_1),D_1),C_1);",
}


def _relative_table(tmp_path, order, tag, trees=TREES, species="ABCD"):
    work = tmp_path / tag
    work.mkdir()
    for name, nwk in trees.items():
        (work / f"{name}.nwk").write_text(nwk + "\n")
    (work / "gf.txt").write_text("".join(f"{name}\t{work / (name + '.nwk')}\n" for name in order))
    (work / "imap").write_text("".join(f"{s}_1\t{s}\n" for s in species))
    p = cli(work, "TreeTopology_Summarizer", "--input_GF_list", "gf.txt", "--input_imap", "imap",
            "--output_dir", "out", "--visual_top", "1")
    assert p.returncode == 0, p.stderr[-1500:]
    return (work / "out" / "relative_topology.txt").read_text()


def test_relative_table_is_identical_for_every_input_order(tmp_path):
    tables = {
        order: _relative_table(tmp_path, order, "".join(order))
        for order in itertools.permutations(TREES)
    }
    assert len(set(tables.values())) == 1, {k: v for k, v in tables.items()}
    rows = [line.split("\t") for line in next(iter(tables.values())).splitlines()[1:]]
    assert [row[1] for row in rows] == ["2", "1"]
    # the small tree joins the first four-species seed in canonical order
    assert rows[0][3] == "X1,S" and rows[1][3] == "X2"


def test_groups_from_the_grouping_functions_do_not_depend_on_order():
    def groups(order):
        trees = [(name, Tree(TREES[name].replace("_1", ""))) for name in order]
        for _, tree in trees:
            tree.sort_descendants()
        result = {}
        process_tree_with_ids(canonical_tree_order(trees), result)
        fast = group_relative_topologies(trees)
        assert _as_ids(fast) == _as_ids(result)
        return sorted(sorted(name for name, _ in members) for members in result.values())

    observed = {tuple(map(tuple, groups(order))) for order in itertools.permutations(TREES)}
    assert observed == {(("S", "X1"), ("X2",))}


def test_same_species_set_groups_are_unchanged_by_the_canonical_order():
    newicks = {"a": "((A,B),(C,D));", "b": "((A,C),(B,D));", "c": "((B,A),(D,C));", "d": "((A,B),(C,D));"}
    trees = [(name, Tree(nwk)) for name, nwk in newicks.items()]
    for _, tree in trees:
        tree.sort_descendants()
    plain, canonical = {}, {}
    process_tree_with_ids(list(trees), plain)
    process_tree_with_ids(canonical_tree_order(trees), canonical)
    as_sets = lambda d: sorted(sorted(name for name, _ in members) for members in d.values())
    assert as_sets(plain) == as_sets(canonical) == as_sets(group_relative_topologies(trees)) == [
        ["a", "c", "d"], ["b"]]


# ----------------------------------------------------------------------
# fast implementation versus the reference, on random trees
# ----------------------------------------------------------------------

SPECIES = list("ABCDEFGHI")


def _random_topology(rng, names, polytomy_rate=0.15):
    """Random rooted tree on ``names``; internal polytomies allowed, root always bifurcating."""
    parts = list(names)
    while len(parts) > 2:
        k = 3 if (len(parts) > 3 and rng.random() < polytomy_rate) else 2
        picked = rng.sample(range(len(parts)), k)
        merged = "(" + ",".join(parts[i] for i in picked) + ")"
        parts = [p for i, p in enumerate(parts) if i not in picked] + [merged]
    return "(" + ",".join(parts) + ");"


def _random_trees(seed, n):
    """Partial and complete trees, many of them pruned from a few common topologies.

    Pruning a few full trees to random species subsets creates small trees that
    agree with several larger trees which disagree with each other, the case
    in which greedy grouping depends on the order.
    """
    rng = random.Random(seed)
    full = [Tree(_random_topology(rng, SPECIES)) for _ in range(4)]
    trees = []
    while len(trees) < n:
        size = rng.randint(3, len(SPECIES))
        subset = rng.sample(SPECIES, size)
        if rng.random() < 0.75:
            tree = full[rng.randrange(len(full))].copy()
            tree.prune(subset)
        else:
            tree = Tree(_random_topology(rng, subset))
        if len(tree.children) > 2:
            continue  # pruning can leave a polytomy at the root; such trees are skipped by the command
        tree.sort_descendants()
        trees.append((f"T{len(trees):03d}", tree))
    return trees


def _as_ids(groups):
    """Groups as an ordered list of (key, member IDs in order)."""
    return [(key, [tree_id for tree_id, _ in members]) for key, members in groups.items()]


def _reference(trees):
    result = {}
    process_tree_with_ids(canonical_tree_order(trees), result)
    return result


def test_fast_grouping_equals_the_reference_implementation_on_random_trees():
    n_checked_groups = 0
    for seed in range(12):
        trees = _random_trees(seed, 90)
        fast, reference = group_relative_topologies(trees), _reference(trees)
        # same keys in the same order, same members in the same order
        assert _as_ids(fast) == _as_ids(reference), seed
        n_checked_groups += len(fast)
    assert n_checked_groups > 100


def test_bitmask_test_equals_ete3_robinson_foulds_zero_on_random_pairs():
    rng = random.Random(2026)
    trees = [tree for _, tree in _random_trees(7, 120)]
    bit = {name: 1 << index for index, name in enumerate(SPECIES)}
    info = [rooted_species_clusters(tree, bit) for tree in trees]
    n_zero = 0
    for _ in range(3000):
        i, j = rng.randrange(len(trees)), rng.randrange(len(trees))
        expected = trees[i].robinson_foulds(trees[j])[0] == 0
        assert same_topology_on_shared_species(*info[i], *info[j]) == expected, (
            trees[i].write(format=9), trees[j].write(format=9))
        n_zero += expected
    assert 100 < n_zero < 2900, n_zero  # both outcomes are exercised


def test_shuffling_the_input_does_not_change_the_groups():
    trees = _random_trees(11, 150)
    expected = _as_ids(group_relative_topologies(trees))
    rng = random.Random(5)
    for _ in range(6):
        shuffled = trees[:]
        rng.shuffle(shuffled)
        assert _as_ids(group_relative_topologies(shuffled)) == expected


def test_shuffling_the_gene_tree_list_does_not_change_the_relative_table(tmp_path):
    trees = _random_trees(3, 40)
    newicks = {}
    for tree_id, tree in trees:
        renamed = tree.copy()
        for leaf in renamed:
            leaf.name = f"{leaf.name}_1"
        newicks[tree_id] = renamed.write(format=9)
    names = list(newicks)
    rng = random.Random(9)
    tables = set()
    for run in range(3):
        order = names[:]
        rng.shuffle(order)
        tables.add(_relative_table(tmp_path, order, f"run{run}", trees=newicks, species=SPECIES))
    assert len(tables) == 1


def test_full_coverage_trees_give_the_absolute_classes():
    trees = [(tree_id, tree) for tree_id, tree in _random_trees(4, 200) if len(tree) == len(SPECIES)]
    assert len(trees) > 10
    relative = sorted(sorted(i for i, _ in members) for members in group_relative_topologies(trees).values())
    absolute = {}
    for tree_id, tree in trees:
        absolute.setdefault(tree.write(format=9), []).append(tree_id)
    assert relative == sorted(sorted(members) for members in absolute.values())


def test_a_tree_with_a_multifurcating_root_is_skipped_and_recorded(tmp_path):
    trees = dict(TREES, U="((A_1,B_1),C_1,D_1);")
    table = _relative_table(tmp_path, list(trees), "unrooted", trees=trees)
    rows = skipped_rows(tmp_path / "unrooted" / "out" / "skipped_trees.tsv")
    assert [r["tree_id"] for r in rows] == ["U"]
    assert "the root has 3 children" in rows[0]["reason"]
    assert "\tU" not in table and ",U" not in table
    absolute = (tmp_path / "unrooted" / "out" / "absolute_topology.txt").read_text()
    assert "\tU\n" not in absolute and ",U" not in absolute
