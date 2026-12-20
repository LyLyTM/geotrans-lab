"""Edge geodesic transversals: exact small-graph laboratory.

A *geodesic* is a shortest path.  It is *maximal* when it is not a
sub-path of any other geodesic.  The edge geodesic transversal number
``gte(G)`` is the size of a smallest set of edges meeting every maximal
geodesic (Prabha, Sandhiya & Manuel, arXiv:2612.28229).

Everything here is exact and standard-library only:

* maximal geodesics are enumerated through their endpoint pairs
  (a shortest ``u``-``v`` path is maximal iff neither end can be
  extended by a neighbour that is one step farther from the other
  end), then all shortest paths between such pairs are listed;
* the transversal optimum is proved by branch-and-bound over the
  uncovered maximal geodesics, pruned by two lower bounds: greedy
  edge-disjoint packing and the value of a fractional packing
  (the LP dual of the fractional transversal), restricted to the
  still-uncovered geodesics;
* the fractional packing itself is solved with a revised simplex
  method written for this set-covering shape.
"""

from collections import Counter, deque
from fractions import Fraction
import itertools
import random

__all__ = [
    "Graph", "path_graph", "cycle_graph", "grid_graph", "cylinder_graph",
    "torus_graph", "hypercube_graph", "complete_graph",
    "complete_bipartite_graph", "wheel_graph", "star_graph",
    "petersen_graph", "prism_graph", "mobius_ladder_graph",
    "cartesian_product", "random_graph", "random_tree",
    "distances", "diameter", "maximal_pairs", "maximal_geodesics",
    "maximal_geodesic_paths", "is_maximal_geodesic_path",
    "greedy_hitting_set", "packing_lower_bound", "exact_packing",
    "fractional_packing", "exact_hitting_set", "count_optima",
    "gte", "vertex_transversal_number", "hits_all",
    "cylinder_formula_paper", "cylinder_formula", "torus_formula",
    "cylinder_construction", "torus_construction",
    "cycle_formula", "hypercube_formula", "grid_formula",
    "edge_criticality", "tree_leaf_path_number", "exact_hitting_set_lp",
]


# ---------------------------------------------------------------- graphs

class Graph:
    """Simple undirected graph; vertices are hashable, edges indexed."""

    def __init__(self, vertices, edges):
        self.vertices = list(vertices)
        index = {v: i for i, v in enumerate(self.vertices)}
        if len(index) != len(self.vertices):
            raise ValueError("duplicate vertices")
        seen = set()
        self.edges = []
        self.adj = {v: [] for v in self.vertices}
        for a, b in edges:
            if a == b:
                continue
            key = (index[a], index[b]) if index[a] < index[b] else (index[b], index[a])
            if key in seen:
                continue
            seen.add(key)
            self.edges.append((self.vertices[key[0]], self.vertices[key[1]]))
            self.adj[a].append(b)
            self.adj[b].append(a)
        self._edge_index = {
            (index[a], index[b]): i for i, (a, b) in enumerate(self.edges)
        }
        self._index = index

    def __repr__(self):
        return f"Graph(n={len(self.vertices)}, m={len(self.edges)})"

    @property
    def n(self):
        return len(self.vertices)

    @property
    def m(self):
        return len(self.edges)

    def edge_index(self, a, b):
        ia, ib = self._index[a], self._index[b]
        return self._edge_index[(ia, ib) if ia < ib else (ib, ia)]

    def without_edge(self, i):
        return Graph(self.vertices,
                     [e for j, e in enumerate(self.edges) if j != i])

    def without_vertex(self, v):
        return Graph([x for x in self.vertices if x != v],
                     [(a, b) for a, b in self.edges if a != v and b != v])

    def with_edge(self, a, b):
        return Graph(self.vertices, list(self.edges) + [(a, b)])


def path_graph(n):
    return Graph(list(range(n)), [(i, i + 1) for i in range(n - 1)])


def cycle_graph(n):
    return Graph(list(range(n)), [(i, (i + 1) % n) for i in range(n)])


def grid_graph(r, s):
    """P_r □ P_s."""
    V = [(i, j) for i in range(r) for j in range(s)]
    E = []
    for i, j in V:
        if i + 1 < r:
            E.append(((i, j), (i + 1, j)))
        if j + 1 < s:
            E.append(((i, j), (i, j + 1)))
    return Graph(V, E)


def cylinder_graph(r, s):
    """P_r □ C_s: r rows (path direction), s columns (cycle direction)."""
    V = [(i, j) for i in range(r) for j in range(s)]
    E = []
    for i, j in V:
        E.append(((i, j), (i, (j + 1) % s)))
        if i + 1 < r:
            E.append(((i, j), (i + 1, j)))
    return Graph(V, E)


def torus_graph(r, s):
    """C_r □ C_s."""
    V = [(i, j) for i in range(r) for j in range(s)]
    E = []
    for i, j in V:
        E.append(((i, j), (i, (j + 1) % s)))
        E.append(((i, j), ((i + 1) % r, j)))
    return Graph(V, E)


def hypercube_graph(d):
    V = list(itertools.product((0, 1), repeat=d))
    E = []
    for v in V:
        for k in range(d):
            if v[k] == 0:
                w = list(v)
                w[k] = 1
                E.append((v, tuple(w)))
    return Graph(V, E)


def complete_graph(n):
    return Graph(list(range(n)),
                 [(i, j) for i in range(n) for j in range(i + 1, n)])


def complete_bipartite_graph(a, b):
    V = [("L", i) for i in range(a)] + [("R", j) for j in range(b)]
    E = [(("L", i), ("R", j)) for i in range(a) for j in range(b)]
    return Graph(V, E)


def wheel_graph(n):
    """Hub 0 plus rim cycle 1..n-1 (n vertices total)."""
    V = list(range(n))
    E = [(0, i) for i in range(1, n)]
    E += [(i, i + 1) for i in range(1, n - 1)] + [(n - 1, 1)]
    return Graph(V, E)


def star_graph(n):
    return Graph(list(range(n)), [(0, i) for i in range(1, n)])


def petersen_graph():
    V = list(range(10))
    E = [(i, (i + 1) % 5) for i in range(5)]
    E += [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
    E += [(i, 5 + i) for i in range(5)]
    return Graph(V, E)


def prism_graph(s):
    """C_s □ P_2 (circular ladder)."""
    return cylinder_graph(2, s)


def mobius_ladder_graph(s):
    """Cycle C_{2s} plus antipodal chords."""
    n = 2 * s
    E = [(i, (i + 1) % n) for i in range(n)]
    E += [(i, i + s) for i in range(s)]
    return Graph(list(range(n)), E)


def cartesian_product(G, H):
    V = [(g, h) for g in G.vertices for h in H.vertices]
    E = []
    for g, h in V:
        for g2 in G.adj[g]:
            E.append(((g, h), (g2, h)))
        for h2 in H.adj[h]:
            E.append(((g, h), (g, h2)))
    return Graph(V, E)


def random_graph(n, p, seed):
    rng = random.Random(seed)
    E = [(i, j) for i in range(n) for j in range(i + 1, n)
         if rng.random() < p]
    return Graph(list(range(n)), E)


def random_tree(n, seed):
    """Uniform labelled tree via a Pruefer sequence."""
    rng = random.Random(seed)
    if n == 1:
        return Graph([0], [])
    pruefer = [rng.randrange(n) for _ in range(n - 2)]
    degree = [1] * n
    for x in pruefer:
        degree[x] += 1
    import heapq
    leaves = [i for i in range(n) if degree[i] == 1]
    heapq.heapify(leaves)
    E = []
    for x in pruefer:
        leaf = heapq.heappop(leaves)
        E.append((leaf, x))
        degree[leaf] -= 1
        degree[x] -= 1
        if degree[x] == 1:
            heapq.heappush(leaves, x)
    a = heapq.heappop(leaves)
    b = heapq.heappop(leaves)
    E.append((a, b))
    return Graph(list(range(n)), E)


# ------------------------------------------------------- maximal geodesics

def distances(G):
    """All-pairs BFS distances as dict of dicts (connected graphs)."""
    D = {}
    for src in G.vertices:
        d = {src: 0}
        q = deque([src])
        while q:
            x = q.popleft()
            for y in G.adj[x]:
                if y not in d:
                    d[y] = d[x] + 1
                    q.append(y)
        if len(d) != G.n:
            raise ValueError("graph is not connected")
        D[src] = d
    return D


def diameter(G, D=None):
    D = D or distances(G)
    return max(max(d.values()) for d in D.values())


def maximal_pairs(G, D=None):
    """Endpoint pairs (u, v, d(u,v)) of maximal geodesics.

    A shortest u-v path can be extended at the u end iff some neighbour
    x of u has d(x, v) = d(u, v) + 1 (then x + path is a longer
    geodesic), and symmetrically at the v end.  Maximality depends
    only on the endpoints, so every shortest path between a maximal
    pair is a maximal geodesic and vice versa.
    """
    D = D or distances(G)
    pairs = []
    V = G.vertices
    for iu, u in enumerate(V):
        for v in V[iu + 1:]:
            k = D[u][v]
            if any(D[x][v] == k + 1 for x in G.adj[u]):
                continue
            if any(D[u][y] == k + 1 for y in G.adj[v]):
                continue
            pairs.append((u, v, k))
    return pairs


def maximal_geodesic_paths(G, D=None):
    """All maximal geodesics as vertex tuples (canonical orientation)."""
    D = D or distances(G)
    out = set()
    for u, v, k in maximal_pairs(G, D):
        stack = [(u, (u,))]
        while stack:
            x, path = stack.pop()
            if x == v:
                rev = path[::-1]
                out.add(min(path, rev, key=repr))
                continue
            for nb in G.adj[x]:
                if D[u][nb] == D[u][x] + 1 and D[nb][v] == D[x][v] - 1:
                    stack.append((nb, path + (nb,)))
    return sorted(out, key=lambda p: (len(p), repr(p)))


def maximal_geodesics(G, D=None):
    """All maximal geodesics as frozensets of edge indices."""
    paths = maximal_geodesic_paths(G, D)
    geos = set()
    for p in paths:
        geos.add(frozenset(G.edge_index(p[i], p[i + 1])
                           for i in range(len(p) - 1)))
    return sorted(geos, key=lambda g: (len(g), sorted(g)))


def is_maximal_geodesic_path(G, path, D=None):
    D = D or distances(G)
    if len(path) < 2:
        return False
    if any(path[i + 1] not in G.adj[path[i]] for i in range(len(path) - 1)):
        return False
    u, v, k = path[0], path[-1], len(path) - 1
    if D[u][v] != k:
        return False
    return (not any(D[x][v] == k + 1 for x in G.adj[u])
            and not any(D[u][y] == k + 1 for y in G.adj[v]))


def hits_all(geos, chosen):
    chosen = set(chosen)
    return all(g & chosen for g in geos)


# ------------------------------------------------------------ hitting sets

def _coverage(geos):
    cnt = Counter()
    for g in geos:
        cnt.update(g)
    return cnt


def greedy_hitting_set(geos, rng=None):
    """Greedy set cover; with rng, random tie-breaking / jitter."""
    unc = list(geos)
    chosen = []
    while unc:
        cnt = _coverage(unc)
        if rng is None:
            e = max(cnt, key=lambda e: (cnt[e], -e))
        else:
            e = max(cnt, key=lambda e: cnt[e] * (0.5 + rng.random()))
        chosen.append(e)
        unc = [g for g in unc if e not in g]
    return chosen


def packing_lower_bound(geos, orders=8, seed=0):
    """Largest greedy edge-disjoint subfamily found (a lower bound)."""
    best = []
    variants = [list(geos), sorted(geos, key=len), list(reversed(geos))]
    rng = random.Random(seed)
    for _ in range(max(0, orders - len(variants))):
        o = list(geos)
        rng.shuffle(o)
        variants.append(o)
    for order in variants:
        used = set()
        pack = []
        for g in order:
            if g.isdisjoint(used):
                used |= g
                pack.append(g)
        if len(pack) > len(best):
            best = pack
    return best


def exact_packing(geos):
    """Maximum set of pairwise disjoint geodesics (branch and bound)."""
    geos = list(geos)
    best = [packing_lower_bound(geos, orders=24)]

    def rec(i, used, pack):
        # bound: even taking everything left cannot beat best
        if len(pack) + (len(geos) - i) <= len(best[0]):
            return
        if i == len(geos):
            if len(pack) > len(best[0]):
                best[0] = list(pack)
            return
        g = geos[i]
        if g.isdisjoint(used):
            pack.append(g)
            rec(i + 1, used | g, pack)
            pack.pop()
        rec(i + 1, used, pack)

    rec(0, frozenset(), [])
    return best[0]


def fractional_packing(geos, m):
    """LP: max sum_g y_g s.t. for each element e, sum_{g ni e} y_g <= 1.

    Revised simplex (Dantzig pricing, sparse columns).  Returns
    (value, y list aligned with geos, x list of dual prices per
    element); x is an optimal fractional transversal.
    """
    G = len(geos)
    if G == 0:
        return 0.0, [], [0.0] * m
    # basis: slack variables, encoded as -(e+1); structural vars 0..G-1
    basis = [-(e + 1) for e in range(m)]
    in_basis = set(basis)
    # Binv as list of rows
    Binv = [[1.0 if i == j else 0.0 for j in range(m)] for i in range(m)]
    xB = [1.0] * m
    cost = [1.0] * G

    def column(j):
        """A[:, j] as dict row->value for structural var j."""
        return {e: 1.0 for e in geos[j]}

    for _ in range(100000):
        # dual prices pi = c_B Binv
        pi = [0.0] * m
        for i, b in enumerate(basis):
            cb = cost[b] if b >= 0 else 0.0
            if cb:
                row = Binv[i]
                for j in range(m):
                    pi[j] += cb * row[j]
        # pricing: reduced cost 1 - sum_{e in g} pi_e
        enter = -1
        best_rc = 1e-9
        for j in range(G):
            if j in in_basis:
                continue
            rc = 1.0
            for e in geos[j]:
                rc -= pi[e]
            if rc > best_rc:
                best_rc = rc
                enter = j
        if enter < 0:
            y = [0.0] * G
            for i, b in enumerate(basis):
                if b >= 0:
                    y[b] = xB[i]
            return sum(y), y, pi
        col = column(enter)
        # direction d = Binv A_enter
        d = [0.0] * m
        for e in col:
            for i in range(m):
                d[i] += Binv[i][e]
        # ratio test
        leave = -1
        best_ratio = None
        for i in range(m):
            if d[i] > 1e-11:
                ratio = xB[i] / d[i]
                if best_ratio is None or ratio < best_ratio - 1e-12:
                    best_ratio = ratio
                    leave = i
        if leave < 0:
            raise ArithmeticError("fractional packing LP is unbounded")
        # pivot: update Binv and xB (eta update)
        piv = d[leave]
        prow = Binv[leave]
        step = xB[leave] / piv
        for i in range(m):
            if i == leave:
                continue
            factor = d[i] / piv
            if factor:
                row = Binv[i]
                for j in range(m):
                    row[j] -= factor * prow[j]
                xB[i] -= factor * xB[leave]
        for j in range(m):
            prow[j] /= piv
        xB[leave] = step
        in_basis.discard(basis[leave])
        basis[leave] = enter
        in_basis.add(enter)
    raise ArithmeticError("simplex did not converge")


def exact_hitting_set(geos, m, upper=None, count=False, node_limit=None):
    """Exact minimum hitting set by branch-and-bound.

    Pruning: greedy packing bound and fractional-packing bound
    (root LP weights restricted to uncovered sets).  Returns
    (size, chosen list, nodes).  With count=True also returns the
    number of optimal solutions as a fourth element (slower: the
    search then proves optimality of every branch it counts).
    """
    geos = [frozenset(g) for g in geos]
    if not geos:
        return (0, [], 0, 1) if count else (0, [], 0)
    # drop dominated sets: if g1 <= g2, hitting g1 hits g2
    geos_sorted = sorted(set(geos), key=len)
    minimal = []
    for g in geos_sorted:
        if not any(h <= g for h in minimal):
            minimal.append(g)
    geos = minimal
    greedy = greedy_hitting_set(geos)
    best = [len(greedy) if upper is None else min(upper, len(greedy))]
    best_set = [list(greedy) if len(greedy) == best[0] else None]
    lp_value, y, _x = fractional_packing(geos, m)
    import math
    root_lb = max(len(packing_lower_bound(geos, orders=16)),
                  math.ceil(lp_value - 1e-7))
    nodes = [0]
    optima = [0]
    seen = {}
    global_cov = _coverage(geos)

    def rec(unc, chosen):
        nodes[0] += 1
        if node_limit is not None and nodes[0] > node_limit:
            raise ArithmeticError("node limit exceeded")
        if not unc:
            if len(chosen) < best[0]:
                best[0] = len(chosen)
                best_set[0] = list(chosen)
                optima[0] = 1
            elif len(chosen) == best[0]:
                optima[0] += 1
                if best_set[0] is None:
                    best_set[0] = list(chosen)
            return
        # lower bounds
        frac = sum(y[i] for i in unc)
        lb = math.ceil(frac - 1e-7)
        if len(chosen) + lb > best[0] or (
                len(chosen) + lb == best[0] and not count):
            return
        unc_geos = [geos[i] for i in unc]
        pack = packing_lower_bound(unc_geos, orders=3)
        if len(chosen) + len(pack) > best[0] or (
                len(chosen) + len(pack) == best[0] and not count):
            return
        key = frozenset(unc)
        if seen.get(key, 10 ** 9) < len(chosen):
            return
        if not count:
            seen[key] = min(seen.get(key, 10 ** 9), len(chosen))
        # branch on a shortest uncovered geodesic, edges by coverage
        gi = min(unc, key=lambda i: len(geos[i]))
        for e in sorted(geos[gi], key=lambda e: -global_cov[e]):
            rec([i for i in unc if e not in geos[i]], chosen + [e])

    if root_lb < best[0] or count or best_set[0] is None:
        rec(list(range(len(geos))), [])
    if count:
        return best[0], best_set[0], nodes[0], optima[0]
    return best[0], best_set[0], nodes[0]


def count_optima(geos, m):
    size, _chosen, _nodes, total = exact_hitting_set(geos, m, count=True)
    return size, total


def gte(G, **kw):
    """Edge geodesic transversal number, with the optimal set."""
    geos = maximal_geodesics(G)
    size, chosen, nodes = exact_hitting_set(geos, G.m, **kw)
    return size, chosen, geos, nodes


def vertex_transversal_number(G):
    """gt(G): smallest vertex set meeting every maximal geodesic."""
    paths = maximal_geodesic_paths(G)
    index = {v: i for i, v in enumerate(G.vertices)}
    sets = [frozenset(index[v] for v in p) for p in paths]
    size, chosen, nodes = exact_hitting_set(sets, G.n)
    return size, [G.vertices[i] for i in chosen], nodes


def edge_criticality(G):
    """For each edge: in some / all / no minimum transversal."""
    geos = maximal_geodesics(G)
    opt, _c, _n = exact_hitting_set(geos, G.m)
    out = []
    for e in range(G.m):
        rest = [g for g in geos if e not in g]
        with_e = 1 + exact_hitting_set(rest, G.m)[0]
        without = [g - {e} for g in geos]
        if any(len(g) == 0 for g in without):
            without_e = None
        else:
            without_e = exact_hitting_set(without, G.m)[0]
        out.append({
            "edge": G.edges[e],
            "in_some": with_e == opt,
            "in_all": without_e is None or without_e > opt,
            "opt_with": with_e,
            "opt_without": without_e,
        })
    return opt, out


# ---------------------------------------------------------------- formulas

def cylinder_formula_paper(r, s):
    """Value stated for P_r □ C_s in arXiv:2612.28229 (see review)."""
    return s


def cylinder_formula(r, s):
    """Corrected value found by the oracle: min(s, 2r / 3r)."""
    return min(s, 2 * r if s % 2 == 0 else 3 * r)


def torus_formula(r, s):
    """Theorem 6.6 of arXiv:2612.28229, symmetrised in r and s."""
    if r % 2 == 0 and s % 2 == 0:
        return 2 * min(r, s)
    if r % 2 == 1 and s % 2 == 1:
        return 3 * min(r, s)
    even, odd = (r, s) if r % 2 == 0 else (s, r)
    return min(2 * odd, 3 * even)


def cycle_formula(n):
    return 2 if n % 2 == 0 else 3


def hypercube_formula(d):
    return 2 ** (d - 1)


def grid_formula(r, s):
    """gte(P_r □ P_s) = min(4, r, s) for r, s >= 2 (oracle-checked).

    Maximal geodesics are exactly the corner-to-corner monotone
    paths; the two edges at each of two opposite corners hit them
    all, and min(4, r, s) pairwise disjoint such paths exist.
    """
    return min(4, r, s)


def _cycle_cut_edges(G, r, s, columns, row_range):
    """Cycle-direction edges crossing the given column cuts."""
    chosen = []
    for i in row_range:
        for j in columns:
            chosen.append(G.edge_index((i, j), (i, (j + 1) % s)))
    return chosen


def cylinder_construction(r, s):
    """Explicit transversal of size cylinder_formula(r, s) for P_r □ C_s.

    Two competing constructions: all s rungs of one layer (every
    maximal geodesic runs from row 0 to row r-1), or the cycle edges
    crossing 2 (s even) / 3 (s odd) antipodal cuts in every row
    (the cycle projection of a maximal geodesic is a maximal
    geodesic of C_s, which meets every such cut family).
    """
    G = cylinder_graph(r, s)
    rungs = [G.edge_index((0, j), (1, j)) for j in range(s)] if r >= 2 else []
    if s % 2 == 0:
        cuts = [0, s // 2]
    else:
        cuts = [0, (s - 1) // 2, s - 1]
    cut_edges = _cycle_cut_edges(G, r, s, cuts, range(r))
    if rungs and len(rungs) <= len(cut_edges):
        return rungs
    return cut_edges


def torus_construction(r, s):
    """Explicit transversal of size torus_formula(r, s) for C_r □ C_s."""
    G = torus_graph(r, s)

    def cuts_for(n):
        if n % 2 == 0:
            return [0, n // 2]
        return [0, (n - 1) // 2, n - 1]

    # option A: cycle edges (second coordinate) crossing cuts of C_s,
    # in every row: |cuts(s)| * r edges
    opt_a = _cycle_cut_edges(G, r, s, cuts_for(s), range(r))
    # option B: path-direction edges crossing cuts of C_r, in every
    # column: |cuts(r)| * s edges
    opt_b = []
    for j in range(s):
        for i in cuts_for(r):
            opt_b.append(G.edge_index((i, j), ((i + 1) % r, j)))
    return opt_a if len(opt_a) <= len(opt_b) else opt_b


def tree_leaf_path_number(G):
    """gte of a tree via DP over leaf-to-leaf paths.

    Maximal geodesics of a tree are exactly the leaf-to-leaf paths.
    Removing the transversal edges must leave at most one original
    leaf per component; equivalently we choose a maximum set of
    edges to *keep* such that every component contains at most one
    leaf.  DP rooting the tree: for each node, the component
    containing it either already holds a leaf from its subtree
    (state 1) or not (state 0); keeping the edge to a child merges
    the child's component, allowed only if leaf counts sum to <= 1.
    Returns (gte, leaves).
    """
    leaves = [v for v in G.vertices if len(G.adj[v]) == 1] or list(G.vertices)
    leaf_set = set(leaves)
    root = G.vertices[0]
    parent = {root: None}
    order = [root]
    for x in order:
        for y in G.adj[x]:
            if y not in parent:
                parent[y] = x
                order.append(y)
    # dp[x][state] = max kept edges in subtree of x
    dp = {}
    for x in reversed(order):
        children = [y for y in G.adj[x] if parent[y] == x]
        base = [0, 0]  # component of x holds 0 / 1 leaf so far
        if x in leaf_set:
            base = [None, 0]
        for y in children:
            new = [None, None]
            for state in (0, 1):
                if base[state] is None:
                    continue
                # cut edge x-y: child's component is closed
                best_cut = max(v for v in dp[y] if v is not None)
                cand = base[state] + best_cut
                if new[state] is None or cand > new[state]:
                    new[state] = cand
                # keep edge x-y: merge, leaf counts must stay <= 1
                for cs in (0, 1):
                    if dp[y][cs] is None or state + cs > 1:
                        continue
                    cand = base[state] + dp[y][cs] + 1
                    ns = state + cs
                    if new[ns] is None or cand > new[ns]:
                        new[ns] = cand
            base = new
        dp[x] = base
    kept = max(v for v in dp[root] if v is not None)
    return G.m - kept, leaves


def exact_hitting_set_lp(geos, m, upper=None, node_limit=None):
    """Exact minimum hitting set by LP branch-and-bound.

    Each node solves the fractional packing LP; branching picks the
    element whose fractional transversal price is closest to 1/2 and
    splits include/exclude.  This is far stronger than geodesic
    branching when the integrality gap is large (odd cycles), at the
    cost of one simplex solve per node.  Returns (size, chosen, nodes).
    """
    import math
    geos = [frozenset(g) for g in geos]
    if not geos:
        return 0, [], 0
    greedy = greedy_hitting_set(geos)
    best = [len(greedy) if upper is None else min(upper, len(greedy))]
    best_set = [list(greedy) if len(greedy) == best[0] else None]
    nodes = [0]
    seen = {}

    def rec(unc, chosen):
        nodes[0] += 1
        if node_limit is not None and nodes[0] > node_limit:
            raise ArithmeticError("node limit exceeded")
        if not unc:
            if len(chosen) < best[0]:
                best[0] = len(chosen)
                best_set[0] = list(chosen)
            elif best_set[0] is None and len(chosen) == best[0]:
                best_set[0] = list(chosen)
            return
        if len(chosen) + len(packing_lower_bound(unc, orders=3)) >= best[0]:
            return
        lp_value, _y, x = fractional_packing(unc, m)
        if len(chosen) + math.ceil(lp_value - 1e-7) >= best[0]:
            return
        key = frozenset(unc)
        if seen.get(key, 10 ** 9) <= len(chosen):
            return
        seen[key] = len(chosen)
        elements = set()
        for g in unc:
            elements |= g
        e = min(elements, key=lambda e: abs(min(max(x[e], 0.0), 1.0) - 0.5))
        # include e first (usually the better side)
        rec([g for g in unc if e not in g], chosen + [e])
        excluded = [g - {e} for g in unc]
        if all(excluded):
            rec(excluded, chosen)

    rec(geos, [])
    return best[0], best_set[0], nodes[0]
