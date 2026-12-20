"""
Hybrid_Event: where did the two copies of a candidate polyploid come from?

Question. Given a candidate hybrid species H, two candidate parent species P1 and P2
and an outgroup species E, which history explains the gene families in which H has
at least two copies: an allopolyploid origin P1 x P2, an origin with one unsampled
parent, an autopolyploid origin, or no event specific to H (its copies come from
duplications shared with P1 and P2)?

Data unit. Families are selected by copy number only (H at least two genes; P1, P2
and E at least one gene each), never by gene-duplication nodes, because selecting by
duplication nodes truncates the data in a hypothesis-dependent way. From every
family all quintets (two H genes, one P1 gene, one P2 gene, one E gene) are taken
and the rooted topology of each quintet is recorded; each family has total weight 1.
With ``--subgenome_labels`` (for example from synteny) only quintets whose two H
genes carry different subgenome labels are used and the labels are kept in the
topology.

Model. Each hypothesis is a multi-labelled (MUL) species tree of gene slots with free
internal branch lengths in coalescent units: the event of H and one (or two)
duplications shared by P1, P2 and H. Which slots the sampled genes occupy is unknown
and is averaged uniformly. Rooted quintet topology probabilities are computed exactly
under the multispecies coalescent (``hybrid_event_msc``). The composite log-likelihood
(sum over families of the weighted quintet log-probabilities) is maximised for every
hypothesis (Nelder-Mead, several starts).

Support and call. Families (or, with ``--gene_blocks``, blocks of linked families)
are resampled with replacement ``--n_boot`` times at the fitted parameters; the
support of a hypothesis is the fraction of resamples in which it has the highest
composite log-likelihood. The support set is the smallest set of hypotheses, in
order of support, whose supports add up to at least 0.95. The call is the class of
the support set when all its members belong to one class, otherwise
"undetermined". (The resamples are not refitted and the set has no coverage
guarantee, so it is not called a confidence set; Duet R3-31.)

Not identifiable in principle (whatever the number of families):
- a duplication shared by P1, P2 and H in which P1 and P2 have lost the second copy
  gives the same topology distribution as an unsampled parent attached at the same
  point (the classes no_hybrid_specific_event and one_parent_unsampled);
- with unlabelled copies, which copy came from which parent.

Validated on simulated data only for the histories listed in the README
("Hybrid_Event"); it does not model introgression, gene conversion or gene-tree
estimation error.
"""
from __future__ import annotations

import logging
import math
import os
from collections import defaultdict
from itertools import combinations
from multiprocessing import Pool

import numpy as np
from scipy.optimize import minimize

from phylotracer import read_tree
from phylotracer.hybrid_event_msc import INF, gene_tree_dist, observed, pair, relabel_prune
from phylotracer.input_checks import (
    InputError,
    RunError,
    read_gene_to_species,
    read_two_column_map,
    read_two_columns,
    record_skipped_tree,
)

logger = logging.getLogger("phylotracer.Hybrid_Event")

SUPPORT_LEVEL = 0.95
MIN_FAMILIES = 20  # docs/limitations.rst: a call from fewer used families is unreliable (prereg R1, folder 55)
CLASSES = {
    "allo": "allopolyploid_P1xP2",
    "ghost1": "one_parent_unsampled",
    "ghost2": "one_parent_unsampled",
    "p1stem": "one_parent_unsampled",
    "p2stem": "one_parent_unsampled",
    "auto1": "autopolyploid",
    "auto2": "autopolyploid",
    "dip1": "no_hybrid_specific_event",
    "dip2": "no_hybrid_specific_event",
    "dip1_2w": "no_hybrid_specific_event",
    "dip2_2w": "no_hybrid_specific_event",
}
# X and Y name the two H copies of the oriented hypotheses (ORIENTED): X is the copy whose sister
# is P1 in allo, ghost1 and p1stem but P2 in ghost2 and p2stem (``_world``); with subgenome labels
# "[A=X]" means the copy labelled A is X (Duet R3-29).
DESCRIPTIONS = {
    "allo": "one copy (X) from the P1 lineage, the other (Y) from the P2 lineage; one shared duplication",
    "ghost1": "one copy (X) from the P1 lineage, the other (Y) from an unsampled lineage on the stem of (P1,P2); one shared duplication",
    "ghost2": "one copy (X) from the P2 lineage, the other (Y) from an unsampled lineage on the stem of (P1,P2); one shared duplication",
    "p1stem": "one copy (X) from the P1 lineage, the other (Y) from an unsampled lineage sister to (P1, X); one shared duplication",
    "p2stem": "one copy (X) from the P2 lineage, the other (Y) from an unsampled lineage sister to (P2, X); one shared duplication",
    "auto1": "both copies from one duplication of H; H sister to P1; one shared duplication",
    "auto2": "both copies from one duplication of H; H sister to P2; one shared duplication",
    "dip1": "no event of H; H sister to P1; copies from one shared duplication",
    "dip2": "no event of H; H sister to P2; copies from one shared duplication",
    "dip1_2w": "no event of H; H sister to P1; copies from two shared duplications",
    "dip2_2w": "no event of H; H sister to P2; copies from two shared duplications",
}
# number of free branch lengths; the last one is always c (oldest duplication -> outgroup split)
NPAR = {"allo": 4, "ghost1": 4, "ghost2": 4, "p1stem": 4, "p2stem": 4, "auto1": 4, "auto2": 4,
        "dip1": 3, "dip2": 3, "dip1_2w": 4, "dip2_2w": 4}
PARAM_NAMES = {
    "allo": "a(P1,X) b(P2,Y) W(PP->dup) c",
    "ghost1": "a(P1,X) h(PP->Y) dW(Y->dup) c", "ghost2": "a(P2,X) h(PP->Y) dW(Y->dup) c",
    "p1stem": "a1(P1,X) a2(->Y) W(PP->dup) c", "p2stem": "a1(P2,X) a2(->Y) W(PP->dup) c",
    "auto1": "d(X,Y) a(->P1) W(PP->dup) c", "auto2": "d(X,Y) a(->P2) W(PP->dup) c",
    "dip1": "a(P1,H) W(PP->dup) c", "dip2": "a(P2,H) W(PP->dup) c",
    "dip1_2w": "a(P1,H) w2(PP->dup2) W1(dup2->dup1) c", "dip2_2w": "a(P2,H) w2(PP->dup2) W1(dup2->dup1) c",
}
ORIENTED = ("allo", "ghost1", "ghost2", "p1stem", "p2stem")  # X and Y are not exchangeable


# ----------------------------------------------------------------------
# Hypotheses as slot trees
# ----------------------------------------------------------------------


def _world(h, p, s):
    P1, P2, X, Y, Hs = "P1" + s, "P2" + s, "X" + s, "Y" + s, "H_" + s
    if h == "allo":
        a, b, w = p[:3]
        return (w, (a, P1, X), (b, P2, Y))
    if h == "dip1":
        a, w = p[:2]
        return (w, (a, P1, Hs), P2)
    if h == "dip2":
        a, w = p[:2]
        return (w, (a, P2, Hs), P1)
    if h == "ghost1":
        a, hh, dw = p[:3]
        return (dw, (hh, (a, P1, X), P2), Y)
    if h == "ghost2":
        a, hh, dw = p[:3]
        return (dw, (hh, (a, P2, X), P1), Y)
    if h == "p1stem":
        a1, a2, w = p[:3]
        return (w, (a2, (a1, P1, X), Y), P2)
    if h == "p2stem":
        a1, a2, w = p[:3]
        return (w, (a2, (a1, P2, X), Y), P1)
    if h == "auto1":
        d, a, w = p[:3]
        return (w, (a, (d, X, Y), P1), P2)
    if h == "auto2":
        d, a, w = p[:3]
        return (w, (a, (d, X, Y), P2), P1)
    raise KeyError(h)


def _world2(h, p, s):
    """Two shared duplications: older duplication -> W1 -> younger duplication -> w2 -> (P1,P2) node."""
    a, w2, w1 = p[:3]
    if h == "dip1_2w":
        def sub(t):
            return (w2, (a, "P1" + t, "H_" + t), "P2" + t)
    else:
        def sub(t):
            return (w2, (a, "P2" + t, "H_" + t), "P1" + t)
    return (w1, sub(s + "a"), sub(s + "b"))


def _prune(n, keep):
    if isinstance(n, str):
        return n if n in keep else None
    length, a, b = n
    pa, pb = _prune(a, keep), _prune(b, keep)
    if pa is None and pb is None:
        return None
    if pa is None or pb is None:
        o = pa if pb is None else pb
        return o if isinstance(o, str) else (o[0] + length, o[1], o[2])
    return (length, pa, pb)


def _relabel(n, m):
    if isinstance(n, str):
        return m[n]
    return (n[0], _relabel(n[1], m), _relabel(n[2], m))


def _slots(h, p):
    """(full slot tree, H slots with their labels, P1 slots, P2 slots)."""
    c = p[-1]
    if h.endswith("_2w"):
        full = (INF, (c, _world2(h, p, "a"), _world2(h, p, "b")), "E")
        sub = ["aa", "ab", "ba", "bb"]
        # subgenome label = copy of the younger duplication
        hs = {"H_" + t: ("A" if t[1] == "a" else "B") for t in sub}
        return full, hs, ["P1" + t for t in sub], ["P2" + t for t in sub]
    full = (INF, (c, _world(h, p, "a"), _world(h, p, "b")), "E")
    if h.startswith("dip"):
        hs = {"H_a": "A", "H_b": "B"}
    else:
        hs = {"Xa": "A", "Xb": "A", "Ya": "B", "Yb": "B"}
    return full, hs, ["P1a", "P1b"], ["P2a", "P2b"]


def spectrum(h, p, labelled=False, swap=False):
    """{repr(observed rooted quintet topology): probability} under hypothesis h with lengths p.

    Unlabelled: H genes are observed as 'H'. Labelled: as 'A' / 'B' (the subgenome labels);
    ``swap`` exchanges the labels of the X and Y copies.
    """
    full, hs, p1s, p2s = _slots(h, p)
    names = sorted(hs)
    if labelled:
        lab = {s: ({"A": "B", "B": "A"}[v] if swap else v) for s, v in hs.items()}
        pairs = [(x, y) for x in names for y in names if lab[x] == "A" and lab[y] == "B"]
        canon = {"H1": "A", "H2": "B", "P1": "P1", "P2": "P2", "E": "E"}
    else:
        pairs = list(combinations(names, 2))
        canon = {"H1": "H", "H2": "H", "P1": "P1", "P2": "P2", "E": "E"}
    out = defaultdict(float)
    cache = {}
    n = 0
    for h1, h2 in pairs:
        for p1 in p1s:
            for p2 in p2s:
                t = _prune(full, {h1, h2, p1, p2, "E"})
                t = _relabel((INF, t[1], t[2]), {h1: "H1", h2: "H2", p1: "P1", p2: "P2", "E": "E"})
                k = repr(t)
                if k not in cache:
                    cache[k] = {repr(kk): v for kk, v in observed(gene_tree_dist(t), canon).items()}
                for kk, v in cache[k].items():
                    out[kk] += v
                n += 1
    return {k: v / n for k, v in out.items()}


def hypothesis_list(labelled):
    """[(name, base hypothesis, swap)]."""
    out = []
    for h in CLASSES:
        if labelled and h in ORIENTED:
            out.append((f"{h}[A=X]", h, False))
            out.append((f"{h}[B=X]", h, True))
        else:
            out.append((h, h, False))
    return out


# ----------------------------------------------------------------------
# Data: quintet topologies per family
# ----------------------------------------------------------------------


def _to_tuple(node):
    if node.is_leaf():
        return node.name
    a, b = node.children
    return pair(_to_tuple(a), _to_tuple(b))


def _root(tree, gene2sp, root_species):
    """Return (rooted tree, None) or (None, reason)."""
    if root_species is None:
        if len(tree.children) != 2:
            return None, "unrooted (root has %d children); root the trees or give --root_species" % len(tree.children)
        return tree, None
    outs = [leaf for leaf in tree.get_leaves() if gene2sp[leaf.name] == root_species]
    if not outs:
        return None, "no gene of --root_species"
    if len(outs) == 1:
        tree.set_outgroup(outs[0])
        return tree, None
    others = [leaf for leaf in tree.get_leaves() if gene2sp[leaf.name] != root_species]
    if not others:
        return tree, None  # only --root_species genes: skipped by the copy-number rule
    # root on another gene first, so that the --root_species genes can form a clade below the root
    tree.set_outgroup(others[0])
    anc = tree.get_common_ancestor(outs)
    if len(anc) != len(outs):
        return None, "--root_species genes not monophyletic"
    tree.set_outgroup(anc)
    return tree, None


def skip_category(reason):
    """``skipped_trees.tsv`` category of a family that cannot be used whatever its copy numbers.

    Families left out by the selection rule (copy number, --max_copies, no labelled pair) are not
    skipped trees: they are listed in hybrid_event_families.tsv only. Before Duet R3-32 the
    structural reasons below were not in skipped_trees.tsv and the log said "Skipped 0".
    """
    if reason.startswith("unrooted"):
        return "unrooted_gene_tree"
    return {
        "polytomy": "polytomy_in_gene_tree",
        "no gene of --root_species": "no_root_species_gene",
        "--root_species genes not monophyletic": "root_species_not_monophyletic",
    }.get(reason)


def family_quintets(tree, gene2sp, hybrid, parent1, parent2, outgroup, root_species=None, labels=None,
                    max_copies=None):
    """(list of repr(topology) of all quintets, None) or ([], reason)."""
    if any(len(n.children) == 1 for n in tree.traverse()):
        return [], "node with one child"
    tree, why = _root(tree, gene2sp, root_species)
    if tree is None:
        return [], why
    by = defaultdict(list)
    for leaf in tree.get_leaves():
        by[gene2sp[leaf.name]].append(leaf.name)
    hs = sorted(by[hybrid])
    if labels is not None:
        hs = [g for g in hs if g in labels]
    if len(hs) < 2 or not by[parent1] or not by[parent2] or not by[outgroup]:
        return [], "copy number (needs >= 2 %s%s genes and >= 1 gene of each parent and the outgroup)" % (
            hybrid, " labelled" if labels is not None else "")
    if max_copies is not None and max(len(by[hybrid]), len(by[parent1]), len(by[parent2]),
                                      len(by[outgroup])) > max_copies:
        return [], "copy number above --max_copies (%d)" % max_copies
    if any(len(n.children) > 2 for n in tree.traverse()):
        return [], "polytomy"
    full = _to_tuple(tree)
    genes = set(tree.get_leaf_names())
    if labels is None:
        hpairs = [(x, y, "H", "H") for x, y in combinations(hs, 2)]
    else:
        hpairs = [(x, y, "A", "B") for x in hs for y in hs if labels[x] == "A" and labels[y] == "B"]
        if not hpairs:
            return [], "no pair of %s genes with different subgenome labels" % hybrid
    out = []
    for x, y, lx, ly in hpairs:
        for p1 in sorted(by[parent1]):
            for p2 in sorted(by[parent2]):
                for e in sorted(by[outgroup]):
                    keep = {x, y, p1, p2, e}
                    lab = {x: lx, y: ly, p1: "P1", p2: "P2", e: "E"}
                    out.append(repr(relabel_prune(full, lab, genes - keep)))
    return out, None


# ----------------------------------------------------------------------
# Fitting, support, call
# ----------------------------------------------------------------------


# Preserve the original per-model random streams even when evaluation order changes.
_MODEL_SEEDS = {labelled: {name: i for i, (name, _, _) in enumerate(hypothesis_list(labelled))}
                for labelled in (False, True)}


def _fit(args):
    name, h, swap, labelled, weights, seed, starts = args
    keys = list(weights)
    w = np.array([weights[k] for k in keys])
    rng = np.random.default_rng(seed)

    def nll(x):
        s = spectrum(h, np.exp(np.clip(x, -7, 3)), labelled, swap)
        return -float(np.sum(w * np.log(np.maximum([s.get(k, 0.0) for k in keys], 1e-300))))

    best = (math.inf, None)
    successes = iterations = 0
    for _ in range(starts):
        x0 = rng.normal(math.log(0.6), 1.0, NPAR[h])
        r = minimize(nll, x0, method="Nelder-Mead", options={"maxiter": 3000, "xatol": 1e-4, "fatol": 1e-7})
        iterations += r.nit
        if not (r.success and np.isfinite(r.fun) and np.isfinite(r.x).all()):
            continue
        successes += 1
        if r.fun < best[0]:
            best = (r.fun, r.x)
    if successes == 0:
        raise RunError(f"Hybrid_Event: {name} failed to converge in all {starts} starts "
                       f"({iterations} iterations). No origin call.")
    p = np.exp(np.clip(best[1], -7, 3))
    return name, -best[0], [float(v) for v in p], spectrum(h, p, labelled, swap), (successes, starts-successes, iterations)


def confidence_set(support, cll, level=SUPPORT_LEVEL):
    order = sorted(support, key=lambda n: (-support[n], -cll[n], n))
    out, total = [], 0.0
    for n in order:
        if out and total >= level - 1e-12:
            last = out[-1]
            if (abs(support[n] - support[last]) > 1e-12
                    or not math.isclose(cll[n], cll[last], rel_tol=1e-12, abs_tol=1e-10)):
                break
        out.append(n)
        total += support[n]
    return out


def base_of(name):
    return name.split("[")[0]


def make_call(conf):
    classes = {CLASSES[base_of(n)] for n in conf}
    return classes.pop() if len(classes) == 1 else "undetermined"


def analyse(families, labelled=False, blocks=None, n_boot=500, seed=1, starts=6, threads=1):
    """families: {family_id: [repr(topology), ...]} (non-empty lists only).

    Returns a dict with the per-hypothesis fits, supports, confidence set and call.
    """
    fams = sorted(families)
    perfam = {}
    weights = defaultdict(float)
    for f in fams:
        v = families[f]
        d = defaultdict(float)
        for k in v:
            d[k] += 1.0 / len(v)
        perfam[f] = dict(d)
        for k, x in d.items():
            weights[k] += x
    hyps = hypothesis_list(labelled)
    jobs = [(name, h, swap, labelled, dict(weights), [seed, _MODEL_SEEDS[labelled][name]], starts)
            for name, h, swap in hyps]
    if threads > 1:
        with Pool(threads) as pool:
            fits = pool.map(_fit, jobs)
    else:
        fits = [_fit(j) for j in jobs]
    names = [f[0] for f in fits]
    cll = {f[0]: f[1] for f in fits}
    params = {f[0]: f[2] for f in fits}
    m = np.array([[sum(x * math.log(max(spec.get(k, 0.0), 1e-300)) for k, x in perfam[f].items()) for f in fams]
                  for _, _, _, spec, _ in fits])
    if blocks:
        units = sorted({blocks[f] for f in fams})
        idx = {u: i for i, u in enumerate(units)}
        mu = np.zeros((len(names), len(units)))
        for j, f in enumerate(fams):
            mu[:, idx[blocks[f]]] += m[:, j]
        m = mu
    rng = np.random.default_rng(seed)
    wins = np.zeros(len(names))
    n_units = m.shape[1]
    ties = 0
    for _ in range(n_boot):
        pick = rng.integers(0, n_units, n_units)
        scores = m[:, pick].sum(1)
        top = np.isclose(scores, scores.max(), rtol=1e-12, atol=1e-10)
        count = int(top.sum())
        wins[top] += 1.0 / count
        ties += int(count > 1)
    support = {n: wins[i] / n_boot for i, n in enumerate(names)}
    conf = confidence_set(support, cll)
    return {"diagnostics": {f[0]: f[4] for f in fits}, "tied_resamples": ties,
            "names": names, "cll": cll, "params": params, "support": support,
            "confidence_set": conf, "call": make_call(conf), "n_families": len(fams), "n_units": n_units}


# ----------------------------------------------------------------------
# Command
# ----------------------------------------------------------------------


def _read_labels(path, hybrid, gene2sp):
    rows = read_two_column_map(path, "--subgenome_labels", "gene_id<TAB>subgenome_label", "gene", "label")
    raw = {g: lab for g, lab in rows.items() if gene2sp.get(g) == hybrid}
    unknown = sorted(g for g in rows if g not in gene2sp)
    other = sorted(g for g in rows if g in gene2sp and gene2sp[g] != hybrid)
    if unknown or other:
        # these lines were ignored without a message (Duet R3-33)
        logger.warning(
            "--subgenome_labels: %d of %d listed genes are ignored: %d are genes of other species than %s "
            "(e.g. %s) and %d are not in --input_imap (e.g. %s). Only genes of --hybrid carry labels.",
            len(unknown) + len(other), len(rows), len(other), hybrid, ", ".join(other[:3]) or "-",
            len(unknown), ", ".join(unknown[:3]) or "-")
    values = sorted(set(raw.values()))
    if len(values) != 2:
        raise InputError(
            f"--subgenome_labels: {path}: genes of {hybrid} must carry exactly two labels, found {len(values)} "
            f"({', '.join(values[:5]) or 'none'})")
    internal = {values[0]: "A", values[1]: "B"}
    return {g: internal[v] for g, v in raw.items()}, values


def _read_blocks(path):
    return read_two_column_map(path, "--gene_blocks", "gene_id<TAB>block_id", "gene", "block")


def hybrid_event_main(gf_list, imap, hybrid, parent1, parent2, outgroup, output_dir, root_species=None,
                      subgenome_labels=None, gene_blocks=None, max_copies=4, n_boot=500, seed=1, threads=1):
    names = [hybrid, parent1, parent2, outgroup]
    if len(set(names)) != len(names):
        raise InputError("Hybrid_Event: --hybrid, --parents and --outgroup_species must be four different species")
    if root_species in (hybrid, parent1, parent2):
        raise InputError("Hybrid_Event: --root_species must differ from --hybrid and --parents")
    if root_species:
        names.append(root_species)
    gene2sp = read_gene_to_species(imap)
    species = set(gene2sp.values())
    missing = [s for s in names if s not in species]
    if missing:
        raise InputError(f"Hybrid_Event: species not in --input_imap: {', '.join(missing)}")
    tree_rows = read_two_columns(gf_list, "--input_GF_list", "GF_ID<TAB>gene_tree_path", path_column=True)
    labels, label_values = (None, None)
    if subgenome_labels:
        labels, label_values = _read_labels(subgenome_labels, hybrid, gene2sp)
    blocks_by_gene = _read_blocks(gene_blocks) if gene_blocks else None

    families, status, fam_block = {}, {}, {}
    no_block = 0
    for _, fam, path in tree_rows:
        tree = read_tree(path)
        unmapped = [n for n in tree.get_leaf_names() if n not in gene2sp]
        if unmapped:
            raise InputError(f"Hybrid_Event: tree {fam} ({path}) has genes missing from --input_imap: "
                             f"{', '.join(unmapped[:5])}")
        q, why = family_quintets(tree, gene2sp, hybrid, parent1, parent2, outgroup, root_species, labels,
                                 max_copies)
        if q:
            families[fam] = q
            status[fam] = ("used", len(q))
            if blocks_by_gene is not None:
                hgenes = sorted(n for n in tree.get_leaf_names() if gene2sp[n] == hybrid and
                                (labels is None or n in labels))
                b = blocks_by_gene.get(hgenes[0])
                fam_block[fam] = b if b is not None else "family:" + fam
                no_block += b is None
        else:
            status[fam] = (why, 0)
            category = skip_category(why)
            if category is not None:
                record_skipped_tree(fam, path, "Hybrid_Event", why, category=category)
    if not families:
        reasons = defaultdict(int)
        for why, _ in status.values():
            reasons[why] += 1
        summary = "; ".join("%d %s" % (reasons[w], w) for w in sorted(reasons))
        raise InputError("Hybrid_Event: no gene family can be used; nothing to analyse "
                         "(families skipped: %s)" % summary)
    if blocks_by_gene is not None:
        if no_block == len(families):
            raise InputError(f"--gene_blocks: {gene_blocks}: the first {hybrid} gene of none of the "
                             f"{no_block} used families is in the file; check the gene IDs")
        if no_block:
            logger.warning("Hybrid_Event --gene_blocks: the first %s gene of %d of %d used families is not in %s; "
                           "each of these families is its own resampling unit", hybrid, no_block, len(families),
                           gene_blocks)
    # the bootstrap resamples blocks with --gene_blocks, else families: warn on the number of resampling units
    n_units = len(set(fam_block.values())) if fam_block else len(families)
    if n_units < MIN_FAMILIES:
        if fam_block:
            logger.warning("Hybrid_Event: only %d resampling units (blocks) for %d used families; "
                           "treat a call from fewer than about %d resampling units as unreliable (see the "
                           "limitations in the documentation)", n_units, len(families), MIN_FAMILIES)
        else:
            logger.warning("Hybrid_Event: only %d used families; treat a call from fewer than about %d used "
                           "families as unreliable (see the limitations in the documentation)", len(families),
                           MIN_FAMILIES)
    res = analyse(families, labelled=labels is not None, blocks=fam_block or None, n_boot=n_boot, seed=seed,
                  threads=threads)
    _write(output_dir, res, status, fam_block, labels is not None, label_values,
           dict(hybrid=hybrid, parent1=parent1, parent2=parent2, outgroup=outgroup, n_boot=n_boot, seed=seed,
                blocks=bool(fam_block)))
    return res


def _write(output_dir, res, status, fam_block, labelled, label_values, meta):
    os.makedirs(output_dir, exist_ok=True)
    names, cll, sup = res["names"], res["cll"], res["support"]
    best = max(cll.values())
    order = sorted(names, key=lambda n: (-sup[n], -cll[n], n))
    conf = set(res["confidence_set"])
    with open(os.path.join(output_dir, "hybrid_event_fits.tsv"), "w") as fh:
        print("hypothesis", "converged", "failed", "total_iterations", "tied_resamples", sep="\t", file=fh)
        for name in order:
            print(name, *res["diagnostics"][name], res["tied_resamples"], sep="\t", file=fh)
    with open(os.path.join(output_dir, "hybrid_event_hypotheses.tsv"), "w") as fh:
        fh.write("rank\thypothesis\tclass\tsupport\tin_support_set\tcomposite_loglik\tdelta_loglik\t"
                 "parameters\tparameter_values\tdescription\n")
        for i, n in enumerate(order, 1):
            h = base_of(n)
            fh.write("%d\t%s\t%s\t%.3f\t%s\t%.4f\t%.4f\t%s\t%s\t%s\n" % (
                i, n, CLASSES[h], sup[n], "yes" if n in conf else "no", cll[n], cll[n] - best, PARAM_NAMES[h],
                ",".join("%.4g" % v for v in res["params"][n]), DESCRIPTIONS[h]))
    with open(os.path.join(output_dir, "hybrid_event_families.tsv"), "w") as fh:
        fh.write("family\tstatus\tn_quintets\tresampling_unit\n")
        for f in sorted(status):
            st, n = status[f]
            fh.write("%s\t%s\t%d\t%s\n" % (f, st, n, fam_block.get(f, f) if st == "used" else "NA"))
    skipped = defaultdict(int)
    for st, _ in status.values():
        if st != "used":
            skipped[st] += 1
    with open(os.path.join(output_dir, "hybrid_event_call.txt"), "w") as fh:
        fh.write("call\t%s\n" % res["call"])
        fh.write("support_set\t%s\t(cumulative support >= %.2f)\n" % (",".join(res["confidence_set"]), SUPPORT_LEVEL))
        leaders = [n for n in order if abs(sup[n] - sup[order[0]]) <= 1e-12
                   and math.isclose(cll[n], cll[order[0]], rel_tol=1e-12, abs_tol=1e-10)]
        fh.write("best_hypothesis\t%s\n" % ",".join(leaders))
        fh.write("hybrid\t%s\nparent1\t%s\nparent2\t%s\noutgroup\t%s\n" % (
            meta["hybrid"], meta["parent1"], meta["parent2"], meta["outgroup"]))
        if labelled:
            fh.write("subgenome_labels\tA = %s, B = %s; [A=X] means the copy labelled A is X in the description\n"
                     % tuple(label_values))
        fh.write("families_used\t%d\n" % res["n_families"])
        if res["n_units"] < MIN_FAMILIES:
            if meta["blocks"]:
                fh.write("warning\tfewer than about %d resampling units (blocks): treat the call as unreliable\n"
                         % MIN_FAMILIES)
            else:
                fh.write("warning\tfewer than about %d used families: treat the call as unreliable\n"
                         % MIN_FAMILIES)
        fh.write("resampling_units\t%d (%s)\n" % (res["n_units"], "blocks" if meta["blocks"] else "families"))
        for st in sorted(skipped):
            fh.write("families_skipped\t%d\t%s\n" % (skipped[st], st))
        fh.write("bootstrap\t%d resamples, seed %d, support level %.2f\n" % (meta["n_boot"], meta["seed"],
                                                                              SUPPORT_LEVEL))
        fh.write("note\tA duplication shared by P1, P2 and H with the second copy lost in P1 and P2 cannot be told "
                 "apart from an unsampled parent attached at the same point (classes no_hybrid_specific_event and "
                 "one_parent_unsampled).\n")
    logger.info("Hybrid_Event call: %s (support set, cumulative support >= %.2f: %s; %d families)", res["call"],
                SUPPORT_LEVEL,
                ", ".join(res["confidence_set"]), res["n_families"])


def focal_origin(families, units, *, n_boot, seed, threads):
    """Compare models within a single focal direction, never across different H.

    All original families passing family_quintets enter this comparison, even
    when no duplication or complete quartet was found. A support set fitted
    from fewer than MIN_FAMILIES independent units is too unstable to call.
    """
    blocks = {f: units[f] for f in families}
    count = len(set(blocks.values()))
    if count < MIN_FAMILIES:
        return dict(call="insufficient_data", n_families=len(families), n_units=count,
                    support={}, confidence_set=[], cll={})
    return analyse(families, blocks=blocks, n_boot=n_boot, seed=seed,
                   threads=min(threads, len(hypothesis_list(False))))
