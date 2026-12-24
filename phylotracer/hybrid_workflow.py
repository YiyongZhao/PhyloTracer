"""Shared family blocking, partitioning and inference helpers."""
import hashlib
import math
from collections import defaultdict
import numpy as np
from phylotracer.input_checks import InputError



def family_units(genes_by_family, blocks):
    """Join families connected by linkage blocks, rejecting duplicate evidence."""
    parent = {f: f for f in genes_by_family}

    def root(x):
        while x != parent[x]:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    owners = {}
    seen = {}
    matched = False
    for fam, genes in genes_by_family.items():
        for gene in genes:
            previous = seen.setdefault(gene, fam)
            if previous != fam:
                raise InputError(f"Gene {gene} is repeated across families {previous} and {fam}")
            if gene in blocks:
                matched = True
                key = blocks[gene]
            else:
                continue
            a, b = root(fam), root(owners.setdefault(key, fam))
            parent[max(a, b)] = min(a, b)
    if blocks and not matched:
        raise InputError("--gene_blocks has no gene IDs from the retained trees")
    return {f: root(f) for f in genes_by_family}


def partition(weights, units, k, seed):
    sizes = defaultdict(int)
    for f, w in weights.items():
        if w:
            sizes[units[f]] += w

    def order(u):
        return -sizes[u], hashlib.sha256(f"{seed}:{u}".encode()).digest()

    loads = [0] * k
    group = {}
    for u in sorted(sizes, key=order):
        i = min(range(k), key=loads.__getitem__)
        loads[i] += sizes[u]
        group[u] = i + 1
    return {f: group.get(u) for f, u in units.items()}


def valid(t):
    return (t is not None and math.isfinite(t["Zscore"]) and 0 <= t["Pvalue"] <= 1
            and abs(t["Zscore"]) != 99999.9 and 0 < t["Gamma"] < 1)


def tail_probability(t):
    """Recover a rounded zero only for a valid, positive HyDe Z score."""
    if not valid(t):
        return None
    if t["Pvalue"] == 0 and t["Zscore"] > 0:
        return .5 * math.erfc(t["Zscore"] / math.sqrt(2))
    return t["Pvalue"]


def combine(tests):
    """Bonferroni partial conjunction for a pre-specified strict majority."""
    k = len(tests)
    r = k // 2 + 1
    good = [t for t in tests if valid(t)]
    ps = sorted(tail_probability(t) if valid(t) and t["Zscore"] > 0 else 1.0 for t in tests)
    gamma = [t["Gamma"] for t in good]
    quartiles = np.percentile(gamma, [25, 50, 75]) if gamma else None
    return dict(groups=k, valid_groups=len(good), nominal_groups=sum(p < .05 for p in ps),
                gamma_median=quartiles[1] if gamma else None,
                gamma_iqr=quartiles[2]-quartiles[0] if len(gamma) > 1 else None,
                p_rep=min(1., (k-r+1)*ps[r-1]) if len(good) >= r else None)


def holm(rows):
    """Keep all planned directions in the multiplicity correction."""
    bound = 0.
    ordered = sorted(rows, key=lambda x: x["p_rep"] if x["p_rep"] is not None else 1.)
    for i, row in enumerate(ordered):
        p = row["p_rep"]
        if p is None:
            row["p_adjusted"] = None
        else:
            bound = max(bound, min(1., (len(rows)-i)*p))
            row["p_adjusted"] = bound
