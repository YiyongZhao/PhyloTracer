"""Learning and applying root-edge weights."""

import csv
import json
import random

import numpy as np
from ete3 import PhyloTree, Tree

import phylotracer.Phylo_Rooter as PR
from phylotracer import rooter_ebc as EB
from _release_helpers import cli

SPECIES = "((O1,O2),((P1,P2),(F1,F2)));"


def _jitter(rng, nwk_template, k):
    """Fill ``{x}`` length slots of a template with value x * U(0.8, 1.25) and family index ``k``."""
    out, i = [], 0
    while i < len(nwk_template):
        j = nwk_template.find("<", i)
        if j < 0:
            out.append(nwk_template[i:])
            break
        e = nwk_template.find(">", j)
        out.append(nwk_template[i:j])
        out.append(f"{float(nwk_template[j + 1:e]) * rng.uniform(0.8, 1.25):.6f}")
        i = e + 1
    return "".join(out).replace("#", str(k))


# heights: root 4, WGD (shared) 3, Fabales split 2.5, Fabaceae WGD (clade) 2, species splits 1
SHARED_LOST = ("((O1_#o:<1>,O2_#o:<1>):<3>,(((P1_#a:<1>,P2_#a:<1>):<1.5>,(F1_#a:<1>,F2_#a:<1>):<1.5>):<0.5>,"
               "(F1_#b:<1>,F2_#b:<1>):<2>):<1>);")
SHARED_LOST_NO_O = "(((P1_#a:<1>,P2_#a:<1>):<1.5>,(F1_#a:<1>,F2_#a:<1>):<1.5>):<0.5>,(F1_#b:<1>,F2_#b:<1>):<2>);"
CLADE = ("((O1_#o:<1>,O2_#o:<1>):<3>,((P1_#a:<1>,P2_#a:<1>):<1.5>,((F1_#a:<1>,F2_#a:<1>):<1>,"
         "(F1_#b:<1>,F2_#b:<1>):<1>):<0.5>):<1.5>);")
CLADE_NO_O = "((P1_#a:<1>,P2_#a:<1>):<1.5>,((F1_#a:<1>,F2_#a:<1>):<1>,(F1_#b:<1>,F2_#b:<1>):<1>):<0.5>);"
SSD = "((O1_#o:<1>,O2_#o:<1>):<3>,((P1_#a:<1>,P2_#a:<1>):<1.5>,(F1_#a:<1>,F2_#a:<1>):<1.5>):<1.5>);"
SSD_NO_O = "((P1_#a:<1>,P2_#a:<1>):<1.5>,(F1_#a:<1>,F2_#a:<1>):<1.5>);"


def _write_run(tmp_path, families, imap_order=None):
    lines, genes = [], set()
    for name, nwk in families.items():
        (tmp_path / f"{name}.nwk").write_text(nwk + "\n")
        lines.append(f"{name}\t{tmp_path / (name + '.nwk')}")
        genes |= set(Tree(nwk).get_leaf_names())
    (tmp_path / "gf.txt").write_text("\n".join(lines) + "\n")
    rows = [f"{g}\t{g.split('_')[0]}\n" for g in sorted(genes)]
    if imap_order == "reversed":
        rows = rows[::-1]
    (tmp_path / "imap").write_text("".join(rows))
    (tmp_path / "sp.nwk").write_text(SPECIES + "\n")


def _families(train, test, n_train=30, n_test=6, seed="r45"):
    rng = random.Random(seed)
    fams = {f"T{k:02d}": _jitter(rng, train, k) for k in range(n_train)}
    fams.update({f"X{k:02d}": _jitter(rng, test, 100 + k) for k in range(n_test)})
    return fams


def _run(tmp_path, families, *extra, imap_order=None):
    _write_run(tmp_path, families, imap_order)
    p = cli(tmp_path, "Phylo_Rooter", "--input_GF_list", "gf.txt", "--input_imap", "imap",
            "--input_sps_tree", "sp.nwk", "--output_dir", "o", *extra)
    assert p.returncode == 0, p.stderr[-2000:]
    out = tmp_path / "o"
    with open(out / "root_basis.tsv") as fh:
        basis = {r["tree_id"]: r["root_basis"] for r in csv.DictReader(fh, delimiter="\t")}
    info = json.loads((out / "run_info.json").read_text())
    assert info["ebc_rooted_trees"] == list(basis.values()).count("ebc")
    assert info["ebc_used"] is ("ebc" in basis.values())
    assert info["ebc_min_families"] == EB.MIN_CONFIDENT_TREES
    return out, basis, p


def _root_sides(path):
    """The two root sides of a written tree, as a set of frozensets."""
    t = Tree(str(path), format=1)
    return {frozenset(c.get_leaf_names()) for c in t.children}


def test_sister_lost_shared_wgd_is_rooted_between_the_two_copies(tmp_path):
    out, basis, _p = _run(tmp_path, _families(SHARED_LOST, SHARED_LOST_NO_O))
    for k in range(6):
        fam = f"X{k:02d}"
        assert basis[fam] == "ebc"
        n = 100 + k
        copy_b = frozenset({f"F1_{n}b", f"F2_{n}b"})
        assert copy_b in _root_sides(out / f"{fam}.nwk")
    assert all(basis[f"T{k:02d}"] == "outgroup" for k in range(30))


def test_sister_lost_case_below_the_minimum_uses_the_earlier_rules(tmp_path):
    # fewer than MIN_CONFIDENT_TREES trees to learn from: no EBc; the earlier rules root P | F (documented failure)
    fams = _families(SHARED_LOST, SHARED_LOST_NO_O, n_train=EB.MIN_CONFIDENT_TREES - 1, n_test=2)
    out, basis, p = _run(tmp_path, fams)
    assert "ebc" not in basis.values()
    assert "EBc not used" in p.stderr
    assert "same study in a single run" in p.stderr and "--threads" in p.stderr
    info = json.loads((out / "run_info.json").read_text())
    assert info["ebc_eligible_families"] == 19 and info["ebc_training_examples"] == 0
    assert info["ebc_fitted"] is False and info["ebc_fallback_reason"] == "insufficient_eligible_families"
    n = 100
    assert frozenset({f"P1_{n}a", f"P2_{n}a"}) in _root_sides(out / "X00.nwk")


def test_fitted_model_can_be_unused_or_applied(tmp_path):
    for eligible, unresolved in [(20, 0), (21, 2)]:
        case = tmp_path / str(eligible)
        case.mkdir()
        out, _, _ = _run(case, _families(SHARED_LOST, SHARED_LOST_NO_O, eligible, unresolved), "--threads", "2")
        info = json.loads((out / "run_info.json").read_text())
        assert info["ebc_fitted"] is True and info["ebc_fallback_reason"] is None
        assert info["ebc_eligible_families"] == info["ebc_training_examples"] == eligible
        assert info["ebc_rooted_trees"] == unresolved


def test_nonbinary_reference_rejected_before_learning(tmp_path):
    _write_run(tmp_path, _families(SSD, SSD_NO_O, 3, 1))
    (tmp_path / "sp.nwk").write_text("(O1,O2,((P1,P2),(F1,F2)));")
    p = cli(tmp_path, "Phylo_Rooter", "--input_GF_list", "gf.txt", "--input_imap", "imap",
            "--input_sps_tree", "sp.nwk", "--output_dir", "o")
    assert p.returncode == 2 and "bifurcating species tree" in p.stderr
    assert not (tmp_path / "o" / "run_info.json").exists()
    # A direct library call bypasses CLI validation. No families were assessed.
    info = {}
    assert PR.learn_ebc_model({}, {}, Tree("(A,B,C);"), ebc_info=info) is None
    assert info["ebc_eligible_families"] is None and info["ebc_training_examples"] == 0
    assert info["ebc_fallback_reason"] == "nonbinary_species_tree_root"


def test_clade_wgd_and_ssd_families_are_rooted_between_p_and_f(tmp_path):
    for name, (train, test) in {"clade": (CLADE, CLADE_NO_O), "ssd": (SSD, SSD_NO_O)}.items():
        d = tmp_path / name
        d.mkdir()
        out, basis, _p = _run(d, _families(train, test, seed=name))
        for k in range(6):
            n = 100 + k
            assert basis[f"X{k:02d}"] == "ebc"
            assert frozenset({f"P1_{n}a", f"P2_{n}a"}) in _root_sides(out / f"X{k:02d}.nwk")


def _permute_children(nwk, seed):
    t = Tree(nwk, format=1)
    rng = random.Random(seed)
    for node in t.traverse():
        if node.children:
            rng.shuffle(node.children)
    return t.write(format=5, dist_formatter="%0.6f")


def test_output_does_not_depend_on_threads_imap_order_or_child_order(tmp_path):
    fams = _families(SHARED_LOST, SHARED_LOST_NO_O)
    fams["SYM"] = "((F1_s1:1,F2_s1:1):1,(F1_s2:1,F2_s2:1):1,(P1_s1:1,P2_s1:1):1);"   # tied candidate roots
    runs = {}
    for label, f, extra, order in (
            ("base", fams, (), None),
            ("threads", fams, ("--threads", "2"), None),
            ("permuted", {k: _permute_children(v, k) for k, v in fams.items()}, (), "reversed")):
        d = tmp_path / label
        d.mkdir()
        out, _basis, _p = _run(d, f, *extra, imap_order=order)
        runs[label] = {p.name: p.read_bytes() for p in sorted(out.iterdir()) if p.suffix in (".nwk", ".csv", ".tsv")}
    assert runs["base"] == runs["threads"] == runs["permuted"]


def test_fallback_ties_do_not_depend_on_imap_order(tmp_path):
    fams = {"SYM": "((A_1:1,B_1:1):1,(A_2:1,B_2:1):1,(C_1:1,C_2:1):1);",
            "POLY": "(O1_1:1,A_1:1,O1_2:1,(B_1:1,C_1:1):1,A_2:1);"}
    runs = []
    for order in (None, "reversed"):
        d = tmp_path / str(order)
        d.mkdir()
        lines = []
        for name, nwk in fams.items():
            (d / f"{name}.nwk").write_text(nwk + "\n")
            lines.append(f"{name}\t{d / (name + '.nwk')}")
        (d / "gf.txt").write_text("\n".join(lines) + "\n")
        genes = sorted({g for nwk in fams.values() for g in Tree(nwk).get_leaf_names()})
        rows = [f"{g}\t{g.split('_')[0]}\n" for g in genes]
        (d / "imap").write_text("".join(rows[::-1] if order else rows))
        (d / "sp.nwk").write_text("((O1,O2),(A,(B,C)));\n")
        p = cli(d, "Phylo_Rooter", "--input_GF_list", "gf.txt", "--input_imap", "imap",
                "--input_sps_tree", "sp.nwk", "--output_dir", "o")
        assert p.returncode == 0, p.stderr[-1500:]
        runs.append({q.name: q.read_bytes() for q in sorted((d / "o").iterdir()) if q.suffix in (".nwk", ".csv")})
    assert runs[0] == runs[1]


def test_root_with_a_single_child_is_collapsed(tmp_path):
    fams = {"UNARY": "(((A_1:1,B_1:1):1,(A_2:1,B_2:1):1,O_1:1):0.3);"}
    lines = []
    for name, nwk in fams.items():
        (tmp_path / f"{name}.nwk").write_text(nwk + "\n")
        lines.append(f"{name}\t{tmp_path / (name + '.nwk')}")
    (tmp_path / "gf.txt").write_text("\n".join(lines) + "\n")
    (tmp_path / "imap").write_text("".join(f"{g}\t{g.split('_')[0]}\n" for g in ("A_1", "A_2", "B_1", "B_2", "O_1")))
    (tmp_path / "sp.nwk").write_text("(O,(A,B));\n")
    p = cli(tmp_path, "Phylo_Rooter", "--input_GF_list", "gf.txt", "--input_imap", "imap",
            "--input_sps_tree", "sp.nwk", "--output_dir", "o")
    assert p.returncode == 0, p.stderr[-1500:]
    text = (tmp_path / "o" / "UNARY.nwk").read_text()
    assert ",:" not in text and "(:" not in text
    t = Tree(text, format=1)
    assert sorted(t.get_leaf_names()) == ["A_1", "A_2", "B_1", "B_2", "O_1"]
    assert sorted(len(c) for c in t.children) == [1, 4]           # rooted on the outgroup gene


# ----------------------------------------------------------------------------- components
def _random_gene_tree(rng, n):
    names = [f"{rng.choice(['O1', 'O2', 'P1', 'P2', 'F1', 'F2'])}_{k}" for k in range(n)]
    t = PhyloTree()
    t.populate(n, names_library=names, random_branches=True)
    return PR._unroot_keep_lengths(t)


def test_linear_time_branch_counts_equal_the_direct_reconciliation_and_2dl():
    rng = random.Random("counts")
    sp = Tree(SPECIES)
    spi = EB.SpeciesIndex(sp)
    for _ in range(40):
        t = _random_gene_tree(rng, rng.choice([4, 7, 15, 40]))
        g = EB.GeneGraph.from_tree(t)
        allc = EB.all_branch_counts(g, spi)
        for i, (a, b) in enumerate(g.edges):
            direct = EB._counts_array(EB.reconcile_counts(g, spi, a, b), spi.n)
            assert np.array_equal(allc[i], direct)
            side = g.side(a, b)
            rooted = PR._materialize_root_candidate(t, PR._candidate_from_leaf_names("x", sorted(side))) \
                if len(side) < len(t) else t
            if sorted(len(c) for c in rooted.children) != sorted([len(side), len(t) - len(side)]):
                rooted = PR._materialize_root_candidate(
                    t, PR._candidate_from_leaf_names("x", sorted(g.allnames - side)))
            assert 2 * allc[i][:, 0].sum() + allc[i][:, 3].sum() == PR._duplication_loss_cost(rooted, sp)


def test_clock_term_is_the_minimum_root_to_tip_variance():
    rng = random.Random("clock")
    for _ in range(20):
        t = _random_gene_tree(rng, rng.choice([4, 9, 20]))
        g = EB.GeneGraph.from_tree(t)
        n = len(g.leaves)
        got = EB.clock_feature(g)
        for i, (a, b) in enumerate(g.edges):
            L = g.length(a, b)
            dist_a = _distances(g, a, b)
            dist_b = _distances(g, b, a)
            best = min(np.var([d + x for d in dist_a] + [d + L - x for d in dist_b])
                       for x in np.linspace(0, L, 2001))
            assert got[i] >= -0.5 * n * np.log(best + 1e-12) - 1e-6
            assert abs(got[i] - (-0.5 * n * np.log(best + 1e-12))) < 0.05 * n


def _distances(g, start, avoid):
    out, stack = [], [(start, avoid, 0.0)]
    while stack:
        x, p, d = stack.pop()
        if g.name[x] is not None:
            out.append(d)
        for c, w in g.adj[x]:
            if c != p:
                stack.append((c, x, d + w))
    return out
