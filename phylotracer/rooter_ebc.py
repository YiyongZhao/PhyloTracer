"""
Empirical-Bayes rooting score (EBc) of Phylo_Rooter.

Every branch of an unrooted gene tree is scored as a root by

    score = w_rec * log P(LCA reconciliation rooted there) + w_clock * clock

and the highest score wins. Both terms and both weights are learned from the
gene trees of the same run, in one pass before the trees are rooted:

* "Confident" trees have genes on both sides of the species-tree root split
  and one branch that separates them exactly. Their LCA reconciliation at that
  branch gives, for every species-tree branch, the counts of duplications,
  lineages reaching the end of the branch, losses of single entering lineages,
  and, for two or more entering lineages, whether none, some or all of them
  were lost (fractionation after a duplication). The per-branch probabilities
  are these counts shrunk towards the values pooled over all branches with
  ``PSEUDOCOUNT`` pseudo-observations.
* ``clock`` is -(n/2) log of the smallest variance of the root-to-tip distances
  with the root on that branch (the MinVar criterion as a Gaussian log-likelihood).
* The weights (w_rec, w_clock >= 0) maximise a conditional-logit likelihood over
  training examples made from the confident trees: the genes of the smaller
  root side are removed and the branch where they were attached is the answer.
  The reconciliation rates for these examples come from the other half of the
  confident trees (two halves by sorted tree ID), so an example never sets its
  own rates.

Prototype and evaluation: 5_revision/45_rooting_with_wgd (lab45.py, arm EBc).
"""

import math
from collections import defaultdict

import numpy as np

MIN_CONFIDENT_TREES = 20     # fewer confident trees in a run: EBc is not used (release rules, documented)
MIN_TRAINING_EXAMPLES = 10   # fewer training examples: w = (1, 0) (reconciliation term only)
PSEUDOCOUNT = 5.0            # pseudo-observations towards the pooled rates (fixed, not tuned)
MAX_TRAINING_LEAVES = 300    # larger trees do not enter the learning pass (memory: all-branch counts are kept)


def _species(name: str) -> str:
    return name.split("_")[0] if "_" in name else name


class SpeciesIndex:
    """Species tree as integer nodes (preorder), leaf bit masks and an LCA cache."""

    def __init__(self, species_tree):
        nodes = list(species_tree.traverse("preorder"))
        index = {node: i for i, node in enumerate(nodes)}
        leaves = sorted(leaf.name for leaf in species_tree.get_leaves())
        self.bit = {name: 1 << i for i, name in enumerate(leaves)}
        self.n = len(nodes)
        self.children = [[index[c] for c in node.children] for node in nodes]
        self.parent = [index[node.up] if node.up is not None else -1 for node in nodes]
        self.mask = [0] * self.n
        for node in reversed(nodes):
            i = index[node]
            self.mask[i] = self.bit[node.name] if node.is_leaf() else 0
            for c in self.children[i]:
                self.mask[i] |= self.mask[c]
        self.leaf_node = {node.name: index[node] for node in nodes if node.is_leaf()}
        self.root_sides = ([frozenset(c.get_leaf_names()) for c in species_tree.children]
                           if len(species_tree.children) == 2 else [])
        self._lca = {}

    def lca(self, m: int) -> int:
        found = self._lca.get(m)
        if found is None:
            found = 0
            while True:
                below = [c for c in self.children[found] if self.mask[c] & m == m]
                if not below:
                    break
                found = below[0]
            self._lca[m] = found
        return found


class GeneGraph:
    """Unrooted gene tree: adjacency lists with branch lengths.

    Built from an ete3 tree whose root has three or more children (an unrooted
    tree; Phylo_Rooter passes ``_unroot_keep_lengths`` of the tree), or from
    explicit node names and edges.
    """

    def __init__(self, names, edges):
        self.name = list(names)
        self.adj = [[] for _ in self.name]
        self.edges = []
        for a, b, w in edges:
            self.adj[a].append((b, w))
            self.adj[b].append((a, w))
            self.edges.append((a, b))
        self.leaves = [i for i, n in enumerate(self.name) if n is not None]
        self.allnames = frozenset(self.name[i] for i in self.leaves)
        self._side = {}
        self._map = {}

    @classmethod
    def from_tree(cls, tree):
        nodes = list(tree.traverse("preorder"))
        index = {node: i for i, node in enumerate(nodes)}
        names = [node.name if node.is_leaf() else None for node in nodes]
        edges = [(index[node.up], index[node], float(node.dist)) for node in nodes if node.up is not None]
        return cls(names, edges)

    def nbrs(self, x, p):
        return [c for c, _w in self.adj[x] if c != p]

    def side(self, p, x):
        """Leaf names of the part containing ``x`` when the edge (p, x) is cut."""
        key = (p, x)
        found = self._side.get(key)
        if found is None:
            if self.name[x] is not None:
                found = frozenset([self.name[x]])
            else:
                found = frozenset().union(*[self.side(x, c) for c in self.nbrs(x, p)])
            self._side[key] = found
        return found

    def length(self, a, b):
        return next(w for c, w in self.adj[a] if c == b)

    def directed_map(self, spi, p, x):
        """(species mask, LCA species node) of the part containing ``x`` when (p, x) is cut."""
        key = (p, x)
        found = self._map.get(key)
        if found is None:
            if self.name[x] is not None:
                sp = _species(self.name[x])
                found = (spi.bit[sp], spi.leaf_node[sp])
            else:
                m = 0
                for c in self.nbrs(x, p):
                    m |= self.directed_map(spi, x, c)[0]
                found = (m, spi.lca(m))
            self._map[key] = found
        return found


def reconcile_counts(g: GeneGraph, spi: SpeciesIndex, a: int, b: int) -> dict:
    """Per species-tree node e: [duplications, lineages reaching the end of e, entering lineages that survived,
    entering lineages that were lost] of the LCA reconciliation of ``g`` rooted on the edge (a, b)."""
    cnt = defaultdict(lambda: [0, 0, 0, 0])
    par = spi.parent

    def path_down(top, bottom):
        out = []
        x = bottom
        while x != top:
            out.append(x)
            x = par[x]
        return out[::-1]

    def walk(start_kind, e, v_map, v_isdup):
        if start_kind == "enter":
            cnt[e][2] += 1
        for nxt in path_down(e, v_map):
            cnt[e][1] += 1
            for c in spi.children[e]:
                if c == nxt:
                    cnt[c][2] += 1
                else:
                    cnt[c][3] += 1
            e = nxt
        if v_isdup:
            cnt[e][0] += 1
        else:
            cnt[e][1] += 1

    ra, rb = g.directed_map(spi, b, a), g.directed_map(spi, a, b)
    rmap = spi.lca(ra[0] | rb[0])
    rdup = ra[1] == rmap or rb[1] == rmap
    walk("enter", rmap, rmap, rdup)
    stack = [(rmap, rdup, b, a), (rmap, rdup, a, b)]
    while stack:
        umap, udup, p, x = stack.pop()
        xm = g.directed_map(spi, p, x)
        if g.name[x] is not None:
            xdup = False
        else:
            xdup = any(g.directed_map(spi, x, c)[1] == xm[1] for c in g.nbrs(x, p))
        if udup:
            walk("dup", umap, xm[1], xdup)
        else:
            walk("enter", path_down(umap, xm[1])[0], xm[1], xdup)
        if g.name[x] is None:
            for c in g.nbrs(x, p):
                stack.append((xm[1], xdup, x, c))
    return dict(cnt)


def _walk_into(arr, spi, start_kind, e, v_map, v_isdup):
    """Add one gene lineage (as ``reconcile_counts``'s walk) to the count array ``arr`` (species nodes x 4)."""
    path = []
    x = v_map
    while x != e:
        path.append(x)
        x = spi.parent[x]
    if start_kind == "enter":
        arr[e, 2] += 1
    for nxt in reversed(path):
        arr[e, 1] += 1
        for c in spi.children[e]:
            arr[c, 2 if c == nxt else 3] += 1
        e = nxt
    arr[e, 0 if v_isdup else 1] += 1


def all_branch_counts(g: GeneGraph, spi: SpeciesIndex) -> np.ndarray:
    """``reconcile_counts`` for every edge of ``g.edges`` at once: array (edges, species nodes, 4).

    Rerooting recursion: S(q, p) = counts of all lineages below p when p hangs from q (sum over the other
    neighbours x of p of the lineage p -> x and S(p, x)); the counts of the tree rooted on (a, b) are the root
    lineage, the lineages to a and to b, S(b, a) and S(a, b). Linear in the tree size (times the species-tree
    size) instead of quadratic.
    """
    n_sp = spi.n
    dup = {}

    def is_dup(p, x):
        key = (p, x)
        found = dup.get(key)
        if found is None:
            if g.name[x] is not None:
                found = False
            else:
                xm = g.directed_map(spi, p, x)[1]
                found = any(g.directed_map(spi, x, c)[1] == xm for c in g.nbrs(x, p))
            dup[key] = found
        return found

    def edge_lineage(umap, udup, p, x):
        arr = np.zeros((n_sp, 4), dtype=np.int64)
        xm = g.directed_map(spi, p, x)[1]
        if udup:
            _walk_into(arr, spi, "dup", umap, xm, is_dup(p, x))
        else:
            path_top = xm
            while spi.parent[path_top] != umap:
                path_top = spi.parent[path_top]
            _walk_into(arr, spi, "enter", path_top, xm, is_dup(p, x))
        return arr

    S = {}
    # orientation from an internal start node; postorder for S(parent, child), preorder for S(child, parent)
    start = next((i for i in range(len(g.name)) if g.name[i] is None), 0)
    order, parent = [], {start: -1}
    stack = [start]
    while stack:
        x = stack.pop()
        order.append(x)
        for c, _w in g.adj[x]:
            if c != parent[x]:
                parent[c] = x
                stack.append(c)

    def s_value(q, p):
        total = np.zeros((n_sp, 4), dtype=np.int64)
        if g.name[p] is not None:
            return total
        umap = g.directed_map(spi, q, p)[1]
        udup = is_dup(q, p)
        for x in g.nbrs(p, q):
            total += edge_lineage(umap, udup, p, x)
            total += S[(p, x)]
        return total
    for x in reversed(order):
        if parent[x] != -1:
            S[(parent[x], x)] = s_value(parent[x], x)
    for x in order:
        for c, _w in g.adj[x]:
            if c != parent[x]:
                S[(c, x)] = s_value(c, x)
    out = np.zeros((len(g.edges), n_sp, 4), dtype=np.int64)
    for i, (a, b) in enumerate(g.edges):
        ra, rb = g.directed_map(spi, b, a), g.directed_map(spi, a, b)
        rmap = spi.lca(ra[0] | rb[0])
        rdup = ra[1] == rmap or rb[1] == rmap
        arr = out[i]
        _walk_into(arr, spi, "enter", rmap, rmap, rdup)
        arr += edge_lineage(rmap, rdup, b, a) + edge_lineage(rmap, rdup, a, b) + S[(b, a)] + S[(a, b)]
    return out


def _counts_array(cnt: dict, n_sp: int) -> np.ndarray:
    arr = np.zeros((n_sp, 4), dtype=np.int64)
    for e, v in cnt.items():
        arr[e] = v
    return arr


def log_probabilities(counts: np.ndarray, P: np.ndarray) -> np.ndarray:
    """log P of reconciliations: count arrays (..., species nodes, 4) under rates P (species nodes, 5).

    Per species node e with P[e] = (pD, pL1, pi_none, pi_some, pi_all) and counts (D, N, entering survived,
    entering lost): D log pD + N log(1 - pD); one entering lineage: log pL1 if lost, else log(1 - pL1); two or
    more: log pi_none / pi_some / pi_all by how many of them were lost.
    """
    D, N, es, el = counts[..., 0], counts[..., 1], counts[..., 2], counts[..., 3]
    L = np.log(P)
    L1 = np.log1p(-P[:, :2])
    k = es + el
    s = D * L[:, 0] + N * L1[:, 0]
    s = s + np.where(k == 1, np.where(el > 0, L[:, 1], L1[:, 1]), 0.0)
    many = np.where(el == 0, L[:, 2], np.where(es == 0, L[:, 4], L[:, 3]))
    s = s + np.where(k >= 2, many, 0.0)
    return s.sum(axis=-1)


def clock_feature(g: GeneGraph) -> list:
    """Per edge of ``g.edges``: -(n/2) log(minimum variance of root-to-tip distances, root on that edge)."""
    memo = {}

    def st(p, x):
        key = (p, x)
        found = memo.get(key)
        if found is None:
            if g.name[x] is not None:
                found = (1.0, 0.0, 0.0)
            else:
                s0 = s1 = s2 = 0.0
                for c, w in g.adj[x]:
                    if c == p:
                        continue
                    c0, c1, c2 = st(x, c)
                    s0 += c0
                    s1 += c1 + w * c0
                    s2 += c2 + 2 * w * c1 + w * w * c0
                found = (s0, s1, s2)
            memo[key] = found
        return found

    n = float(len(g.leaves))
    out = []
    for a, b in g.edges:
        L = g.length(a, b)
        A, B = st(b, a), st(a, b)
        v0, vh, v1 = (_root_to_tip_variance(x, L, n, A, B) for x in (0.0, L / 2, L))
        best = min(v0, v1)
        if L > 0:
            al = 2 * (v0 - 2 * vh + v1) / (L * L)
            be = (v1 - v0) / L - al * L
            if al > 0:
                xs = -be / (2 * al)
                if 0 < xs < L:
                    best = min(best, _root_to_tip_variance(xs, L, n, A, B))
        out.append(-0.5 * n * math.log(max(best, 0.0) + 1e-12))
    return out


def _root_to_tip_variance(x, L, n, A, B):
    """Variance of the root-to-tip distances with the root at distance x from the A end of a branch of length L.

    A, B: (leaf count, sum of distances, sum of squared distances) of the two sides, from the branch ends.
    """
    A0, A1, A2 = A
    B0, B1, B2 = B
    y = L - x
    sm = A1 + A0 * x + B1 + B0 * y
    sq = A2 + 2 * x * A1 + A0 * x * x + B2 + 2 * y * B1 + B0 * y * y
    return sq / n - (sm / n) ** 2


def _edge_of_side(g: GeneGraph, side: frozenset):
    for a, b in g.edges:
        s = g.side(a, b)
        if s == side or g.allnames - s == side:
            return a, b
    return None


def confident_record(g: GeneGraph, spi: SpeciesIndex):
    """``(counts, example_graph)`` of a confident tree, or ``None``.

    ``counts``: reconciliation counts (array) at the branch that separates the genes of the two species-tree
    root sides. ``example_graph``: the tree without the genes of the smaller root side (fewer species; ties:
    fewer genes), with ``label`` = index of the edge where they were attached, when the rest keeps >= 4 genes
    of >= 2 species and its attachment node is binary; else ``None``.
    """
    sides = spi.root_sides
    if len(sides) != 2 or len(g.leaves) > MAX_TRAINING_LEAVES:
        return None
    present = [frozenset(n for n in g.allnames if _species(n) in s) for s in sides]
    if not present[0] or not present[1]:
        return None
    edge = _edge_of_side(g, present[0])
    if edge is None:
        return None
    a, b = edge
    counts = _counts_array(reconcile_counts(g, spi, a, b), spi.n)
    order = sorted(range(2), key=lambda i: (len(sides[i]), len(present[i]), i))
    ingroup = present[order[1]]
    example = None
    if len(ingroup) >= 4 and len({_species(n) for n in ingroup}) >= 2:
        p, x = (a, b) if g.side(a, b) == ingroup else (b, a)
        kids = g.nbrs(x, p)
        if g.name[x] is None and len(kids) == 2:
            example = _ingroup_graph(g, p, x, kids)
    return counts, example


def example_features(sub: GeneGraph, spi: SpeciesIndex, P: np.ndarray):
    """(reconciliation log-probabilities, clock values, label) of a training example under rates P."""
    return log_probabilities(all_branch_counts(sub, spi), P), np.array(clock_feature(sub)), sub.label


def _ingroup_graph(g: GeneGraph, p: int, x: int, kids: list) -> GeneGraph:
    """The part of ``g`` containing ``x`` after cutting (p, x), with the degree-2 node ``x`` merged away."""
    keep, stack = [], list(kids)
    seen = {x, p}
    while stack:
        y = stack.pop()
        if y in seen:
            continue
        seen.add(y)
        keep.append(y)
        stack.extend(c for c, _w in g.adj[y] if c not in seen)
    keep.sort()
    new = {old: i for i, old in enumerate(keep)}
    edges = [(new[kids[0]], new[kids[1]], g.length(x, kids[0]) + g.length(x, kids[1]))]
    for y in keep:
        for c, w in g.adj[y]:
            if c in new and new[y] < new[c]:
                edges.append((new[y], new[c], w))
    sub = GeneGraph([g.name[y] for y in keep], edges)
    sub.label = 0
    return sub


def estimate_rates(counts_list: list, n_nodes: int, a: float = PSEUDOCOUNT) -> np.ndarray:
    """Per species node e: (pD, pL1, pi_none, pi_some, pi_all), shrunk towards the pooled values.

    ``counts_list``: count arrays (species nodes x 4) of reconciliations.
    """
    T = np.zeros((n_nodes, 7))
    for arr in counts_list:
        D, N, es, el = arr[:, 0], arr[:, 1], arr[:, 2], arr[:, 3]
        k = es + el
        T[:, 0] += D
        T[:, 1] += N
        T[:, 2] += np.where(k == 1, es, 0)
        T[:, 3] += np.where(k == 1, el, 0)
        T[:, 4] += (k >= 2) & (el == 0)
        T[:, 5] += (k >= 2) & (el > 0) & (es > 0)
        T[:, 6] += (k >= 2) & (es == 0)
    S = T.sum(axis=0)
    gD = (S[0] + 0.5) / (S[0] + S[1] + 1)
    g1 = (S[3] + 0.5) / (S[2] + S[3] + 1)
    gp = [(S[4 + j] + 0.5) / (S[4] + S[5] + S[6] + 1.5) for j in range(3)]
    m = T[:, 4] + T[:, 5] + T[:, 6]
    P = np.column_stack([
        (T[:, 0] + a * gD) / (T[:, 0] + T[:, 1] + a),
        (T[:, 3] + a * g1) / (T[:, 2] + T[:, 3] + a),
    ] + [(T[:, 4 + j] + a * gp[j]) / (m + a) for j in range(3)])
    return np.clip(P, 1e-6, 1 - 1e-6)


def fit_weights(features: list):
    """(w_rec, w_clock) >= 0 maximising the conditional-logit likelihood of the training examples.

    ``features``: (reconciliation log-probabilities, clock values, label) per example; fewer than
    MIN_TRAINING_EXAMPLES examples give w = (1, 0).
    """
    from scipy.optimize import minimize
    if len(features) < MIN_TRAINING_EXAMPLES:
        return (1.0, 0.0)
    F = [(f1 - f1.max(), f2 - f2.max(), j) for f1, f2, j in features]

    def nll(w):
        s = 0.0
        for f1, f2, j in F:
            z = w[0] * f1 + w[1] * f2
            m = z.max()
            s -= z[j] - (m + math.log(np.exp(z - m).sum()))
        return s
    res = minimize(nll, x0=[1.0, 0.1], bounds=[(0, 20), (0, 20)], method="L-BFGS-B")
    return (float(res.x[0]), float(res.x[1]))


def score_branches(g: GeneGraph, spi: SpeciesIndex, model: dict) -> list:
    """EBc score of every edge of ``g.edges``."""
    P, (w1, w2) = model["rates"], model["weights"]
    score = w1 * log_probabilities(all_branch_counts(g, spi), P)
    if w2:
        score = score + w2 * np.array(clock_feature(g))
    return [float(v) for v in score]


def best_branch(g: GeneGraph, spi: SpeciesIndex, model: dict, original=None):
    """(leaf names of one side of the best edge, margin to the second best, number of edges tied with the best).

    Ties are broken by the sorted ORIGINAL gene names (``original``: internal name -> input gene name) of the
    side of each edge that does not hold the smallest original name, so the choice depends only on the tree and
    the input gene names (not on the imap line order or the Newick child order).
    """
    original = original or {}
    orig = {n: original.get(n, n) for n in g.allnames}
    first = min(g.allnames, key=lambda n: orig[n])
    ranked = []
    for (a, b), s in zip(g.edges, score_branches(g, spi, model)):
        side = g.side(a, b)
        canon = g.allnames - side if first in side else side
        ranked.append((-s, sorted(orig[n] for n in canon), canon))
    # scores equal to 1e-9 are ties (the same score can differ in the last bits with the summation order)
    ranked.sort(key=lambda r: (round(r[0], 9), r[1]))
    best = -ranked[0][0]
    tied = sum(1 for r in ranked if -r[0] >= best - 1e-9)
    margin = best + ranked[1][0] if len(ranked) > 1 else float("nan")
    return ranked[0][2], margin, tied
