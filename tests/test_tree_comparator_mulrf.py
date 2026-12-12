"""Tree_Comparator --metric mulrf: RF / MulRF / edge-side multiset distance.

Design and hand cases: 5_revision/19_mulrf_design/DESIGN.md (sections 2, 6, 7). The fast implementation
(hashed species-count vectors on leaf intervals) is checked against
- the hand-computed toys 1, 2, 2b, 2c, 3, 4 and the two-species edge cases,
- ete3's Robinson-Foulds distance (single-copy pairs),
- an explicit MulRF (gene tree differentiated, species tree extended by stars, RF of labelled trees),
- an exact side-multiset implementation with frozenset count vectors (all pair types, P1 + P2),
- brute-force MUL-tree RF (minimum over consistent relabellings) as an upper bound,
- MulRFScorer reference values (tests/data/mulrf_scorer_cases.tsv, 153 cases),
- FastMulRFS Lemma 13: MulRF - RF(S|X, G^X) does not depend on the species tree.
"""

import itertools
import os
import random
from collections import Counter

import pytest
from ete3 import Tree

from _release_helpers import cli, write_inputs
from phylotracer.Tree_Comparator import (
    mulrf_to_species_tree,
    output_columns,
    side_distance,
    species_keys,
    species_level_rf,
    tree_arrays,
)

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def sp_of(name):
    return name.split("_")[0]


def _universe(*newicks):
    names = set()
    for nwk in newicks:
        names |= {sp_of(x) for x in Tree(nwk, format=1).get_leaf_names()}
    names = sorted(names)
    return {n: i for i, n in enumerate(names)}, species_keys(names)


def _arrays(nwk, index):
    t = Tree(nwk, format=1)
    return tree_arrays(t, {x: sp_of(x) for x in t.get_leaf_names()}, index)


def dist(nwk1, nwk2, rooted=False):
    index, keys = _universe(nwk1, nwk2)
    return side_distance(_arrays(nwk1, index), _arrays(nwk2, index), keys, rooted)


def vs_species(gene, species, rooted=False):
    index, keys = _universe(gene, species)
    return mulrf_to_species_tree(_arrays(gene, index), _arrays(species, index), keys, rooted)


# ------------------------------------------------------------------ exact oracles (no hashing)

def _clean(t):
    """Remove nodes with one child (ete3 prune can leave a unary root)."""
    while len(t.children) == 1:
        t = t.children[0].detach()
    for n in list(t.traverse()):
        if not n.is_leaf() and len(n.children) == 1 and n is not t:
            n.delete()
    return t


def _restrict(t1, t2):
    shared = {sp_of(x) for x in t1.get_leaf_names()} & {sp_of(x) for x in t2.get_leaf_names()}
    out = []
    for t in (t1, t2):
        t = t.copy()
        keep = [lf for lf in t.get_leaves() if sp_of(lf.name) in shared]
        if len(keep) < len(t.get_leaves()):
            t.prune(keep)
        out.append(_clean(t))
    return out


def _extend(t1, t2):
    c1 = Counter(sp_of(x) for x in t1.get_leaf_names())
    c2 = Counter(sp_of(x) for x in t2.get_leaf_names())

    def ext(t, mine, other):
        t = t.copy()
        for lf in t.get_leaves():
            s = sp_of(lf.name)
            if mine[s] == 1 and other.get(s, 0) > 1:
                lf.name = ""
                for i in range(other[s]):
                    lf.add_child(name=f"{s}_x{i}")
        return t
    return ext(t1, c1, c2), ext(t2, c2, c1)


def _vectors(t):
    cache = {}
    for n in t.traverse("postorder"):
        cache[n] = Counter([sp_of(n.name)]) if n.is_leaf() else sum((cache[c] for c in n.children), Counter())
    return cache


def _fz(c):
    return frozenset((k, v) for k, v in c.items() if v > 0)


def _sides(t, rooted):
    vec = _vectors(t)
    root = t.get_tree_root()
    total = vec[root]
    m = sum(total.values())
    out, n = Counter(), 0
    if rooted:
        for node in t.traverse():
            if node is root or node.is_leaf() or sum(vec[node].values()) == m:
                continue
            out[_fz(vec[node])] += 1
            n += 1
        return out, n
    nodes = [x for x in t.traverse() if x is not root]
    if len(root.children) == 2:
        nodes = [x for x in nodes if x is not root.children[1]]
    for node in nodes:
        k = sum(vec[node].values())
        if k >= 2 and m - k >= 2:
            out[_fz(vec[node])] += 1
            out[_fz(total - vec[node])] += 1
            n += 1
    return out, n


def exact_d_side(nwk1, nwk2, rooted=False):
    t1, t2 = _restrict(Tree(nwk1, format=1), Tree(nwk2, format=1))
    t1, t2 = _extend(t1, t2)
    s1, n1 = _sides(t1, rooted)
    s2, n2 = _sides(t2, rooted)
    common = sum((s1 & s2).values())
    return (n1 + n2 - (2 * common if rooted else common)), n1 + n2


def _labelled_splits(t, rooted):
    names = set(t.get_leaf_names())
    assert len(names) == len(t.get_leaf_names())
    root = t.get_tree_root()
    if rooted:
        return {frozenset(n.get_leaf_names()) for n in t.traverse()
                if n is not root and not n.is_leaf() and len(n.get_leaf_names()) < len(names)}
    ref = min(names)
    out = set()
    for n in t.traverse():
        if n is root:
            continue
        a = frozenset(n.get_leaf_names())
        b = frozenset(names - a)
        if len(a) >= 2 and len(b) >= 2:
            out.add(b if ref in a else a)
    return out


def labelled_rf(t1, t2, rooted):
    a, b = _labelled_splits(t1, rooted), _labelled_splits(t2, rooted)
    return len(a ^ b), len(a) + len(b)


def explicit_mulrf(gene, species, rooted=False):
    """Differentiate the gene tree, extend the restricted species tree with stars, labelled RF."""
    g = Tree(gene, format=1)
    s = Tree(species, format=1)
    in_s = set(s.get_leaf_names())
    keep = [lf for lf in g.get_leaves() if sp_of(lf.name) in in_s]
    if len(keep) < len(g.get_leaves()):
        g.prune(keep)
    g = _clean(g)
    count = Counter()
    for lf in g.get_leaves():
        x = sp_of(lf.name)
        count[x] += 1
        lf.name = f"{x}_{count[x]}"
    s.prune([lf for lf in s.get_leaves() if lf.name in count])
    s = _clean(s)
    for lf in s.get_leaves():
        x, k = lf.name, count[lf.name]
        if k == 1:
            lf.name = f"{x}_1"
        else:
            lf.name = ""
            for i in range(1, k + 1):
                lf.add_child(name=f"{x}_{i}")
    return labelled_rf(g, s, rooted)


def brute_force_mul_rf(nwk1, nwk2, rooted=False, cap=50000):
    """Ganapathy et al. 2006: minimum RF over consistent relabellings (same copy numbers only)."""
    t1, t2 = Tree(nwk1, format=1), Tree(nwk2, format=1)
    c1 = Counter(t1.get_leaf_names())
    if c1 != Counter(t2.get_leaf_names()):
        return None
    count = Counter()
    for lf in t1.get_leaves():
        count[lf.name] += 1
        lf.name = f"{lf.name}_{count[lf.name]}"
    sps = sorted(c1)
    total = 1
    for s in sps:
        for i in range(2, c1[s] + 1):
            total *= i
    if total > cap:
        return None
    best = None
    for combo in itertools.product(*[itertools.permutations(range(1, c1[s] + 1)) for s in sps]):
        t = t2.copy()
        leaves = {s: [lf for lf in t.get_leaves() if lf.name == s] for s in sps}
        for s, perm in zip(sps, combo):
            for lf, i in zip(leaves[s], perm):
                lf.name = f"{s}_{i}"
        d = labelled_rf(t1, t, rooted)[0]
        best = d if best is None else min(best, d)
    return best


def exact_species_level_rf(gene, species, rooted=False):
    """RF(S|X, G^X): species sets of the complete (species-pure) clusters / splits of G."""
    g, s = _restrict(Tree(gene, format=1), Tree(species, format=1))
    vec = _vectors(g)
    total = vec[g]
    xs = frozenset(total)
    root = g.get_tree_root()
    gx = set()
    for node in g.traverse():
        if node is root:
            continue
        c = vec[node]
        if any(c[x] != total[x] for x in c):
            continue                                  # not complete: a species on both sides
        part = frozenset(c)
        if rooted:
            if 2 <= len(part) < len(xs):
                gx.add(part)
        elif len(part) >= 2 and len(xs) - len(part) >= 2:
            gx.add(min(part, xs - part, key=sorted))
    sx = set()
    for node in s.traverse():
        if node is s or node.is_leaf():
            continue
        part = frozenset(node.get_leaf_names())
        if rooted:
            if len(part) < len(xs):
                sx.add(part)
        elif len(part) >= 2 and len(xs) - len(part) >= 2:
            sx.add(min(part, xs - part, key=sorted))
    return len(gx ^ sx)


# ------------------------------------------------------------------ random trees

def random_tree(labels, rng, polytomy=0.0):
    nodes = list(labels)
    while len(nodes) > 1:
        a = nodes.pop(rng.randrange(len(nodes)))
        b = nodes.pop(rng.randrange(len(nodes)))
        if polytomy and rng.random() < polytomy and nodes:
            c = nodes.pop(rng.randrange(len(nodes)))
            nodes.append(f"({a},{b},{c})")
        else:
            nodes.append(f"({a},{b})")
    return nodes[0] + ";"


def random_gene_tree(rng, species, p_single=0.5, max_copies=3, min_leaves=4, polytomy=0.0):
    leaves = []
    for s in species:
        copies = 1 if rng.random() < p_single else rng.randint(2, max_copies)
        for _ in range(copies):
            leaves.append(f"{s}_{len(leaves)}")
    while len(leaves) < min_leaves:
        leaves.append(f"{species[0]}_{len(leaves)}")
    return random_tree(leaves, rng, polytomy)


SPECIES = [f"s{i}" for i in range(12)]


# ------------------------------------------------------------------ hand cases (DESIGN.md section 2)

TOY_S = "(((A,B),C),D);"


def test_toy_1_single_copy_rf():
    t1, t2 = "(((A,B),C),(D,E));", "(((A,C),B),(D,E));"
    r = dist(t1, t2)
    assert (r["distance"], r["maximum_distance"], r["pair_type"], r["distance_definition"]) == (2, 4, "single/single", "RF")
    assert (r["shared_split_count"], r["shared_side_count"]) == (1, 2)
    r = dist(t1, t2, rooted=True)
    assert (r["distance"], r["maximum_distance"], r["shared_split_count"]) == (2, 6, 2)


def test_toy_2_duplication_without_conflict_scores_above_zero():
    g = "((((A_1,B_1),(A_2,B_2)),C_1),D_1);"
    r = vs_species(g, TOY_S)
    assert (r["distance"], r["maximum_distance"], r["pair_type"], r["distance_definition"]) == (4, 6, "MUL/single", "MulRF")
    assert (r["split_count_1"], r["split_count_2"], r["shared_split_count"]) == (3, 3, 1)
    assert (r["species_level_rf"], r["copy_structure_term"]) == (0, 4)
    r = vs_species(g, TOY_S, rooted=True)
    assert (r["distance"], r["maximum_distance"]) == (4, 8)


def test_toy_2b_terminal_triplicate():
    r = vs_species("((((A_1,A_2),A_3),B_1),(C_1,D_1));", "((A,B),(C,D));")
    assert (r["distance"], r["maximum_distance"]) == (1, 5)


def test_toy_2c_duplication_and_misplaced_copy():
    r = vs_species("((((A_1,B_1),(A_2,C_1)),B_2),D_1);", TOY_S)
    assert (r["distance"], r["maximum_distance"], r["shared_split_count"]) == (6, 6, 0)
    assert (r["species_level_rf"], r["copy_structure_term"]) == (1, 5)


def test_toy_3_and_4_mul_vs_mul():
    t1 = "((((A_1,B_1),(A_2,B_2)),C_1),D_1);"
    t2 = "((((A_1,A_2),(B_1,B_2)),C_1),D_1);"
    r = dist(t1, t2)
    assert (r["distance"], r["maximum_distance"], r["pair_type"]) == (4, 6, "MUL/MUL")
    assert r["distance_definition"] == "edge_side_multiset"
    assert (r["shared_split_count"], r["shared_side_count"]) == (None, 2)
    t4 = "(((((A_1,B_1),(A_2,B_2)),A_3),C_1),D_1);"
    r = dist(t1, t4)
    assert (r["distance"], r["maximum_distance"], r["shared_side_count"]) == (3, 7, 4)
    r = dist(t1, t4, rooted=True)
    assert (r["distance"], r["maximum_distance"], r["distance_definition"]) == (3, 9, "cluster_multiset")


@pytest.mark.parametrize("gene, expected", [
    ("((A_1,A_2),(B_1,B_2));", 0),
    ("((A_1,(A_2,A_3)),(B_1,B_2));", 1),
    ("((A_1,B_1),(A_2,B_2));", 2),
])
def test_two_species_edge_cases(gene, expected):
    # with two shared species both star splits of S* are one split (DESIGN 2.2)
    assert vs_species(gene, "((A,B),(C,D));")["distance"] == expected


def test_no_shared_species_and_one_shared_species():
    r = dist("((A_1,B_1),C_1);", "((D_1,E_1),F_1);")
    assert r == {"shared_species_count": 0}
    r = dist("((A_1,B_1),C_1);", "((A_1,E_1),F_1);")
    assert (r["shared_species_count"], r["distance"], r["maximum_distance"]) == (1, 0, 0)


# ------------------------------------------------------------------ random checks against oracles

def test_single_copy_pairs_equal_ete3_robinson_foulds():
    rng = random.Random(1)
    checked = 0
    while checked < 200:
        sp1 = rng.sample(SPECIES, rng.randint(4, 12))
        sp2 = rng.sample(SPECIES, rng.randint(4, 12))
        if len(set(sp1) & set(sp2)) < 4:
            continue
        n1, n2 = random_tree(sp1, rng), random_tree(sp2, rng)
        t1, t2 = Tree(n1), Tree(n2)
        rf_u, max_u = t1.robinson_foulds(t2, unrooted_trees=True)[:2]
        rf_r, max_r = t1.robinson_foulds(t2)[:2]
        r = dist(n1, n2)
        assert (r["distance"], r["maximum_distance"], r["pair_type"]) == (rf_u, max_u, "single/single"), (n1, n2)
        r = dist(n1, n2, rooted=True)
        assert (r["distance"], r["maximum_distance"]) == (rf_r, max_r), (n1, n2)
        checked += 1


@pytest.mark.parametrize("rooted", [False, True])
def test_mul_vs_species_tree_equals_explicit_mulrf(rooted):
    rng = random.Random(2 + rooted)
    for _ in range(200):
        species = rng.sample(SPECIES, rng.randint(4, 12))
        s = random_tree(species, rng, polytomy=0.1)
        present = rng.sample(species, rng.randint(2, len(species)))
        g = random_gene_tree(rng, present, polytomy=0.1)
        if rng.random() < 0.2:                         # a species that is not in the species tree
            g = f"({g[:-1]},Z_99);"
        r = vs_species(g, s, rooted)
        assert (r["distance"], r["maximum_distance"]) == explicit_mulrf(g, s, rooted), (g, s)
        assert r["pruned_gene_count"] == g.count("Z_99")


@pytest.mark.parametrize("rooted", [False, True])
def test_all_pair_types_equal_the_exact_side_multiset(rooted):
    rng = random.Random(4 + rooted)
    for _ in range(300):
        g1 = random_gene_tree(rng, rng.sample(SPECIES, rng.randint(2, 9)), p_single=rng.random(), polytomy=0.1)
        g2 = random_gene_tree(rng, rng.sample(SPECIES, rng.randint(2, 9)), p_single=rng.random(), polytomy=0.1)
        r = dist(g1, g2, rooted)
        if not r["shared_species_count"]:
            continue
        assert (r["distance"], r["maximum_distance"]) == exact_d_side(g1, g2, rooted), (g1, g2)


def test_d_side_equals_mulrf_on_mul_vs_single():
    rng = random.Random(6)
    for _ in range(100):
        species = rng.sample(SPECIES, rng.randint(4, 10))
        g = random_gene_tree(rng, species)
        single = random_gene_tree(rng, species, p_single=1.0)
        # the single-copy tree with species names as leaves is a species tree
        s = Tree(single, format=1)
        for lf in s.get_leaves():
            lf.name = sp_of(lf.name)
        s = s.write(format=9)
        assert dist(g, single)["distance"] == vs_species(g, s)["distance"], (g, s)
        multi = len(Tree(g, format=1)) > len(species)
        assert dist(g, single)["distance_definition"] == ("MulRF" if multi else "RF")


@pytest.mark.parametrize("rooted", [False, True])
def test_d_side_is_at_most_the_brute_force_mul_tree_rf(rooted):
    rng = random.Random(7 + rooted)
    checked = equal = 0
    for _ in range(300):
        species = rng.sample(["A", "B", "C", "D"], rng.randint(2, 4))
        labels = species + [rng.choice(species) for _ in range(rng.randint(2, 5))]
        t1 = random_tree(labels, rng)
        t2 = random_tree(rng.sample(labels, len(labels)), rng)
        exact = brute_force_mul_rf(t1, t2, rooted)
        if exact is None:
            continue
        d = dist(t1, t2, rooted)["distance"]
        assert d <= exact, (t1, t2, d, exact)
        checked += 1
        equal += d == exact
    assert checked >= 250 and equal >= 0.8 * checked


@pytest.mark.parametrize("rooted", [False, True])
def test_lemma_13_copy_structure_term_does_not_depend_on_the_species_tree(rooted):
    rng = random.Random(9 + rooted)
    for _ in range(100):
        species = rng.sample(SPECIES, rng.randint(4, 10))
        g = random_gene_tree(rng, species, p_single=0.3)
        terms = set()
        for _ in range(6):
            s = random_tree(rng.sample(species, len(species)) + ["Q"], rng)
            r = vs_species(g, s, rooted)
            assert r["species_level_rf"] == exact_species_level_rf(g, s, rooted), (g, s)
            assert r["species_level_rf"] + r["copy_structure_term"] == r["distance"]
            terms.add(r["copy_structure_term"])
        assert len(terms) == 1, (g, terms)


def _scorer_cases():
    with open(os.path.join(DATA, "mulrf_scorer_cases.tsv")) as handle:
        lines = [line.rstrip("\n").split("\t") for line in handle if not line.startswith("#")]
    return lines[1:]


def test_mulrf_equals_mulrfscorer_reference_values():
    cases = _scorer_cases()
    assert len(cases) >= 100
    for case_id, species_tree, gene_tree, expected in cases:
        r = vs_species(gene_tree, species_tree)
        assert r["distance"] == int(expected), (case_id, r["distance"], expected)


def test_invariances():
    rng = random.Random(11)
    for _ in range(100):
        g1 = random_gene_tree(rng, rng.sample(SPECIES, rng.randint(3, 8)), polytomy=0.1)
        g2 = random_gene_tree(rng, rng.sample(SPECIES, rng.randint(3, 8)), polytomy=0.1)
        assert dist(g1, g1)["distance"] == 0
        assert dist(g1, g1, rooted=True)["distance"] == 0
        a, b = dist(g1, g2), dist(g2, g1)
        if not a["shared_species_count"]:
            continue
        assert a["distance"] == b["distance"] and a["maximum_distance"] == b["maximum_distance"]
        # unrooted: re-rooting and child order do not matter
        t = Tree(g1, format=1)
        t.set_outgroup(rng.choice(t.get_leaves()))
        for node in t.traverse():
            node.children.reverse()
        assert dist(t.write(format=9), g2)["distance"] == a["distance"]


def test_species_level_rf_function_with_identical_trees_is_zero():
    index, keys = _universe("(((A_1,B_1),C_1),D_1);")
    g = _arrays("(((A_1,B_1),C_1),D_1);", index)
    s = _arrays("(((A,B),C),D);", index)
    assert species_level_rf(g, s, keys) == 0


# ------------------------------------------------------------------ command line

TREES = {
    "GF1": "((((A_1,B_1),(A_2,B_2)),C_1),D_1);",
    "GF2": "(((A_3,B_3),C_3),D_3);",
    "GF3": "((((A_4,B_4),(A_5,C_4)),B_5),D_4);",
    "GF4": "((F_1,G_1),H_1);",
}


def _cli_table(tmp_path, mode, *extra, out="out"):
    args = ["Tree_Comparator", "--mode", mode, "--metric", "mulrf", "--input_GF_list", "gf.txt",
            "--input_imap", "imap", "--output_dir", out, *extra]
    if mode == "2":
        args += ["--input_sps_tree", "sp.nwk"]
    p = cli(tmp_path, *args)
    assert p.returncode == 0, p.stderr[-1500:]
    data = (tmp_path / out / f"tree_comparator_mode{mode}.tsv").read_bytes()
    lines = data.decode().splitlines()
    header = lines[0].split("\t")
    return data, header, [dict(zip(header, line.split("\t"))) for line in lines[1:]]


def test_cli_mode_2(tmp_path):
    write_inputs(tmp_path, TREES, species_tree="(((A,B),C),D);")
    _, header, rows = _cli_table(tmp_path, "2")
    assert header == output_columns("2", "mulrf")
    rows = {r["tre_id"]: r for r in rows}
    assert [rows["GF1"][c] for c in ("distance", "maximum_distance", "normalized_distance",
                                     "species_level_rf", "copy_structure_term", "pair_type")] == [
        "4", "6", "0.666667", "0", "4", "MUL/single"]
    assert (rows["GF2"]["distance"], rows["GF2"]["distance_definition"]) == ("0", "RF")
    assert (rows["GF3"]["distance"], rows["GF3"]["normalized_distance"]) == ("6", "1.0")
    assert rows["GF4"]["shared_species_count"] == "0" and rows["GF4"]["distance"] == "NA"
    assert rows["GF4"]["pruned_gene_count"] == "3"
    assert all(r["metric"] == "mulrf" and r["rooted"] == "false" for r in rows.values())
    _, _, rooted = _cli_table(tmp_path, "2", "--rooted", out="rooted")
    rooted = {r["tre_id"]: r for r in rooted}
    assert (rooted["GF1"]["distance"], rooted["GF1"]["maximum_distance"], rooted["GF1"]["rooted"]) == ("4", "8", "true")


def test_cli_mode_1(tmp_path):
    write_inputs(tmp_path, TREES)
    _, header, rows = _cli_table(tmp_path, "1")
    assert header == output_columns("1", "mulrf")
    pairs = {(r["tre_id_1"], r["tre_id_2"]): r for r in rows}
    assert len(pairs) == 6
    assert (pairs[("GF1", "GF2")]["pair_type"], pairs[("GF1", "GF2")]["distance"]) == ("MUL/single", "4")
    mm = pairs[("GF1", "GF3")]
    assert (mm["pair_type"], mm["distance_definition"], mm["shared_split_count"]) == ("MUL/MUL", "edge_side_multiset", "NA")
    assert mm["shared_side_count"] != "NA"
    assert pairs[("GF1", "GF4")]["distance"] == "NA"


@pytest.mark.parametrize("mode", ["1", "2"])
def test_cli_output_is_byte_identical_for_any_number_of_threads(tmp_path, mode):
    rng = random.Random(13)
    trees = {f"GF{i}": random_gene_tree(rng, rng.sample(SPECIES, rng.randint(2, 10)), polytomy=0.1)
             for i in range(12)}
    # unique gene names across families
    trees = {k: v.replace("_", f"_{k}x") for k, v in trees.items()}
    write_inputs(tmp_path, trees, species_tree=random_tree(SPECIES, rng))
    one = _cli_table(tmp_path, mode, "--threads", "1", out="t1")[0]
    four = _cli_table(tmp_path, mode, "--threads", "4", out="t4")[0]
    assert one == four
