"""Tests for geotrans-lab (standard library only, exact oracle)."""
import random
import unittest
from fractions import Fraction

from geotrans_lab import *


def brute_maximal_geodesics(G):
    """Independent enumeration: every simple path, keep geodesics that
    are not a sub-path of another geodesic (the paper's definition)."""
    D = distances(G)
    geos = []  # vertex tuples, canonical orientation
    for u in G.vertices:
        stack = [(u, (u,))]
        while stack:
            x, path = stack.pop()
            if len(path) >= 2 and D[path[0]][path[-1]] == len(path) - 1:
                geos.append(min(path, path[::-1], key=repr))
            for nb in G.adj[x]:
                if nb not in path:
                    stack.append((nb, path + (nb,)))
    geos = sorted(set(geos))
    maximal = []
    for p in geos:
        contained = False
        for q in geos:
            if len(q) <= len(p):
                continue
            for cand in (q, q[::-1]):
                for i in range(len(cand) - len(p) + 1):
                    if cand[i:i + len(p)] == p:
                        contained = True
        if not contained:
            maximal.append(p)
    return sorted(maximal, key=lambda p: (len(p), repr(p)))


class TestMaximalGeodesics(unittest.TestCase):
    def test_endpoint_criterion_matches_definition(self):
        graphs = [path_graph(6), cycle_graph(7), cycle_graph(8),
                  grid_graph(3, 4), cylinder_graph(3, 5), torus_graph(3, 4),
                  petersen_graph(), wheel_graph(7), hypercube_graph(3),
                  complete_graph(5), complete_bipartite_graph(3, 4),
                  random_tree(9, seed=3), mobius_ladder_graph(4)]
        for G in graphs:
            self.assertEqual(maximal_geodesic_paths(G),
                             brute_maximal_geodesics(G), G)

    def test_uniform_length_cylinder_torus(self):
        for r in range(2, 7):
            for s in range(3, 10):
                geos = maximal_geodesics(cylinder_graph(r, s))
                self.assertEqual({len(g) for g in geos},
                                 {(r - 1) + s // 2})
        for r in range(3, 8):
            for s in range(3, 8):
                geos = maximal_geodesics(torus_graph(r, s))
                self.assertEqual({len(g) for g in geos},
                                 {r // 2 + s // 2})

    def test_is_maximal_geodesic_path(self):
        G = torus_graph(4, 6)
        for p in maximal_geodesic_paths(G):
            self.assertTrue(is_maximal_geodesic_path(G, p))
            if len(p) > 2:
                self.assertFalse(is_maximal_geodesic_path(G, p[1:]))


class TestFormulas(unittest.TestCase):
    def test_cycle_path(self):
        for n in range(3, 15):
            self.assertEqual(gte(cycle_graph(n))[0], cycle_formula(n))
        for n in range(2, 10):
            self.assertEqual(gte(path_graph(n))[0], 1)

    def test_cylinder_corrected_formula(self):
        # includes cases where the paper's stated value s fails
        for r in range(2, 7):
            for s in range(3, 11):
                G = cylinder_graph(r, s)
                geos = maximal_geodesics(G)
                opt, chosen, _ = exact_hitting_set_lp(
                    geos, G.m, upper=cylinder_formula(r, s))
                self.assertEqual(opt, cylinder_formula(r, s), (r, s))
                self.assertTrue(hits_all(geos, cylinder_construction(r, s)))

    def test_cylinder_paper_value_counterexamples(self):
        for r, s, opt in [(2, 6, 4), (2, 8, 4), (3, 8, 6), (2, 7, 6),
                          (3, 10, 6), (4, 10, 8)]:
            self.assertEqual(gte(cylinder_graph(r, s))[0], opt)
            self.assertLess(opt, cylinder_formula_paper(r, s))

    def test_torus_formula(self):
        for r in range(3, 7):
            for s in range(3, 7):
                G = torus_graph(r, s)
                geos = maximal_geodesics(G)
                opt, chosen, _ = exact_hitting_set_lp(
                    geos, G.m, upper=torus_formula(r, s))
                self.assertEqual(opt, torus_formula(r, s), (r, s))
                self.assertTrue(hits_all(geos, torus_construction(r, s)))

    def test_torus_symmetry(self):
        for r in range(3, 12):
            for s in range(3, 12):
                self.assertEqual(torus_formula(r, s), torus_formula(s, r))

    def test_other_families(self):
        for d in range(1, 6):
            self.assertEqual(gte(hypercube_graph(d))[0],
                             hypercube_formula(d))
        for r in range(2, 6):
            for s in range(2, 6):
                self.assertEqual(gte(grid_graph(r, s))[0], grid_formula(r, s))
        for n in range(3, 8):
            # maximal geodesics of K_n are single edges: take them all
            self.assertEqual(gte(complete_graph(n))[0], n * (n - 1) // 2)
        self.assertEqual(gte(petersen_graph())[0], 10)


class TestSolvers(unittest.TestCase):
    def test_fractional_packing_duality(self):
        for G in [cylinder_graph(3, 7), torus_graph(4, 5),
                   petersen_graph(), grid_graph(3, 4)]:
            geos = maximal_geodesics(G)
            value, y, x = fractional_packing(geos, G.m)
            # y is a fractional packing
            for e in range(G.m):
                self.assertLessEqual(
                    sum(y[i] for i, g in enumerate(geos) if e in g),
                    1 + 1e-7)
            # x is a fractional transversal of the same value
            for g in geos:
                self.assertGreaterEqual(sum(x[e] for e in g), 1 - 1e-7)
            self.assertAlmostEqual(sum(x), value, places=6)
            self.assertLessEqual(value, gte(G)[0] + 1e-7)

    def test_lp_closed_forms(self):
        # cylinder LP optimum = min(s, r*s/floor(s/2))
        for r in range(2, 7):
            for s in range(3, 12):
                G = cylinder_graph(r, s)
                value, _y, _x = fractional_packing(
                    maximal_geodesics(G), G.m)
                expected = min(Fraction(s), Fraction(r * s, s // 2))
                self.assertAlmostEqual(value, float(expected), places=7,
                                       msg=(r, s))

    def test_packing_never_beats_optimum(self):
        for G in [torus_graph(5, 5), cylinder_graph(2, 7),
                  random_graph(10, 0.4, seed=1)]:
            geos = maximal_geodesics(G)
            pack = packing_lower_bound(geos, orders=24)
            used = set()
            for g in pack:
                self.assertTrue(g.isdisjoint(used))
                used |= g
            self.assertLessEqual(len(pack), gte(G)[0])

    def test_greedy_is_valid_and_sometimes_bad(self):
        G = cylinder_graph(4, 9)
        geos = maximal_geodesics(G)
        greedy = greedy_hitting_set(geos)
        self.assertTrue(hits_all(geos, greedy))
        self.assertGreater(len(greedy), cylinder_formula(4, 9))

    def test_count_optima_cycle(self):
        # C_6: minimum transversals are the 3 antipodal edge pairs
        size, total = count_optima(maximal_geodesics(cycle_graph(6)), 6)
        self.assertEqual((size, total), (2, 3))
        # C_5: 5 rotations of the 3-edge pattern (gaps 1,1,2?) -- oracle
        size, total = count_optima(maximal_geodesics(cycle_graph(5)), 5)
        self.assertEqual(size, 3)
        self.assertGreaterEqual(total, 5)


class TestTreesAndVertex(unittest.TestCase):
    def test_tree_dp_matches_oracle(self):
        for seed in range(30):
            n = 4 + seed % 12
            G = random_tree(n, seed=seed)
            dp_value, leaves = tree_leaf_path_number(G)
            self.assertEqual(dp_value, gte(G)[0], (n, seed))
            self.assertGreaterEqual(dp_value, 1)

    def test_star(self):
        for n in range(3, 12):
            self.assertEqual(gte(star_graph(n))[0], n - 2)
            self.assertEqual(tree_leaf_path_number(star_graph(n))[0], n - 2)

    def test_vertex_vs_edge(self):
        # a tree's centre hits every leaf path; edges cannot
        G = star_graph(8)
        self.assertEqual(vertex_transversal_number(G)[0], 1)
        self.assertEqual(gte(G)[0], 6)
        for G in [cycle_graph(6), torus_graph(4, 4), grid_graph(3, 3)]:
            self.assertLessEqual(vertex_transversal_number(G)[0],
                                 gte(G)[0] + 2)


class TestCriticality(unittest.TestCase):
    def test_torus_edge_symmetry(self):
        G = torus_graph(4, 6)
        opt, crit = edge_criticality(G)
        self.assertEqual(opt, torus_formula(4, 6))
        # only cycle-direction edges can appear in an optimum:
        # every minimum transversal lives inside the s-edge rows
        for (a, b), c in zip(G.edges, crit):
            self.assertEqual(c["in_some"], a[0] == b[0], (a, b))
            self.assertFalse(c["in_all"])


class TestFindings(unittest.TestCase):
    def test_grid_formula(self):
        for r in range(2, 8):
            for s in range(2, 8):
                self.assertEqual(gte(grid_graph(r, s))[0],
                                 min(4, r, s), (r, s))

    def test_tree_gte_is_leaves_minus_one(self):
        for seed in range(40):
            G = random_tree(5 + seed % 14, seed=100 + seed)
            value, leaves = tree_leaf_path_number(G)
            self.assertEqual(value, len(leaves) - 1)

    def test_torus_lp_closed_form(self):
        for r in range(3, 8):
            for s in range(3, 8):
                G = torus_graph(r, s)
                value, _y, _x = fractional_packing(
                    maximal_geodesics(G), G.m)
                expected = Fraction(r * s, max(r // 2, s // 2))
                self.assertAlmostEqual(value, float(expected), places=7,
                                       msg=(r, s))

    def test_delete_row_edge_raises_torus_gte(self):
        G = torus_graph(4, 6)
        base = gte(G)[0]
        for i, (a, b) in enumerate(G.edges):
            H = G.without_edge(i)
            delta = gte(H)[0] - base
            self.assertEqual(delta, -1 if a[0] == b[0] else 2, (a, b))

    def test_count_optima_odd_cycle(self):
        self.assertEqual(count_optima(maximal_geodesics(cycle_graph(9)), 9),
                         (3, 50))
        self.assertEqual(count_optima(maximal_geodesics(cycle_graph(11)), 11),
                         (3, 95))

    def test_construction_sizes(self):
        for r in range(2, 9):
            for s in range(3, 14):
                self.assertEqual(len(cylinder_construction(r, s)),
                                 cylinder_formula(r, s))
        for r in range(3, 10):
            for s in range(3, 10):
                self.assertEqual(len(torus_construction(r, s)),
                                 torus_formula(r, s))


if __name__ == "__main__":
    unittest.main()
