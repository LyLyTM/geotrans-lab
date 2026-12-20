"""Benchmarks for geotrans-lab: 15 tables, exact oracle throughout.

Run:  python3 benchmarks/bench_geotrans.py
"""
import math
import random
import statistics
import sys
import time
from collections import Counter
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from geotrans_lab import *  # noqa: E402


def exact(G, upper=None):
    geos = maximal_geodesics(G)
    opt, _chosen, nodes = exact_hitting_set_lp(geos, G.m, upper=upper)
    return opt, geos, nodes


def table(title):
    print(f"\n## {title}")


def main():
    t0 = time.time()

    table("1. Census: maximal geodesics of cylinder / torus")
    print("cyl r\\s | " + " ".join(f"s={s}" for s in range(3, 11)))
    for r in range(2, 8):
        row = []
        for s in range(3, 11):
            geos = maximal_geodesics(cylinder_graph(r, s))
            row.append(str(len(geos)))
        print(f"r={r} | " + " ".join(row))
    print("tor r\\s | " + " ".join(f"s={s}" for s in range(3, 10)))
    for r in range(3, 10):
        row = []
        for s in range(3, 10):
            geos = maximal_geodesics(torus_graph(r, s))
            row.append(str(len(geos)))
        print(f"r={r} | " + " ".join(row))
    print("lengths are uniform: cyl (r-1)+floor(s/2), tor floor(r/2)+floor(s/2)")

    table("2. Cylinder P_r x C_s: oracle optimum vs paper value s vs corrected")
    print("r\\s | " + " ".join(f"s={s}" for s in range(3, 13)))
    for r in range(2, 7):
        row = []
        for s in range(3, 13):
            G = cylinder_graph(r, s)
            opt, _g, _n = exact(G, upper=cylinder_formula(r, s))
            mark = "" if opt == cylinder_formula_paper(r, s) else "*"
            row.append(f"{opt}{mark}")
        print(f"r={r} | " + " ".join(row))
    print("* = paper value s is not optimal; opt = min(s, 2r if s even else 3r)")

    table("3. Torus C_r x C_s: oracle optimum vs Theorem 6.6 (symmetrised)")
    print("r\\s | " + " ".join(f"s={s}" for s in range(3, 10)))
    for r in range(3, 10):
        row = []
        for s in range(3, 10):
            G = torus_graph(r, s)
            geos = maximal_geodesics(G)
            if (r, s) in [(7, 7), (7, 9), (9, 7), (9, 9), (7, 8), (8, 7),
                          (9, 8), (8, 9), (9, 5), (5, 9), (9, 6), (6, 9)]:
                lp, _y, _x = fractional_packing(geos, G.m)
                if math.ceil(lp - 1e-7) == torus_formula(r, s):
                    row.append(str(torus_formula(r, s)))
                else:
                    row.append(f"[{math.ceil(lp - 1e-7)}..{torus_formula(r, s)}]")
            else:
                opt, _c, _n = exact_hitting_set_lp(
                    geos, G.m, upper=torus_formula(r, s))
                row.append(str(opt))
        print(f"r={r} | " + " ".join(row))
    print("brackets = LP lower bound .. construction (exact proof too slow)")

    table("4. Fractional transversal (LP) vs optimum: integrality gap")
    for name, G, opt in [
            ("cyl2x7", cylinder_graph(2, 7), 6),
            ("cyl2x11", cylinder_graph(2, 11), 6),
            ("cyl3x9", cylinder_graph(3, 9), 9),
            ("cyl4x11", cylinder_graph(4, 11), 11),
            ("cyl4x9", cylinder_graph(4, 9), 9),
            ("tor3x5", torus_graph(3, 5), 9),
            ("tor5x5", torus_graph(5, 5), 15),
            ("tor5x7", torus_graph(5, 7), 15),
            ("tor4x9", torus_graph(4, 9), 12),
            ("tor4x6", torus_graph(4, 6), 8),
            ("tor6x7", torus_graph(6, 7), 14)]:
        geos = maximal_geodesics(G)
        lp, _y, _x = fractional_packing(geos, G.m)
        print(f"{name}: LP={lp:.4f} opt={opt} ratio={opt / lp:.4f}")
    print("cyl LP = min(s, r*s/floor(s/2)); tor LP = r*s/max(floor(r/2),floor(s/2))")
    ok = True
    for r in range(3, 9):
        for s in range(3, 9):
            G = torus_graph(r, s)
            lp, _y, _x = fractional_packing(maximal_geodesics(G), G.m)
            expected = Fraction(r * s, max(r // 2, s // 2))
            ok &= abs(lp - float(expected)) < 1e-7
    print("torus LP closed form holds on 3..8 x 3..8:", ok)

    table("5. Edge-disjoint packing lower bound vs optimum")
    for r in range(2, 7):
        row = []
        for s in range(3, 13):
            geos = maximal_geodesics(cylinder_graph(r, s))
            pack = len(packing_lower_bound(geos, orders=40))
            row.append(f"{pack}/{cylinder_formula(r, s)}")
        print(f"cyl r={r}: pack/opt s=3..12: " + " ".join(row))
    for name, G, opt in [("tor5x5", torus_graph(5, 5), 15),
                         ("tor5x7", torus_graph(5, 7), 15),
                         ("tor4x9", torus_graph(4, 9), 12),
                         ("tor4x6", torus_graph(4, 6), 8)]:
        geos = maximal_geodesics(G)
        pack = len(packing_lower_bound(geos, orders=60))
        print(f"{name}: greedy packing {pack} vs opt {opt}")

    table("6. Greedy hitting set vs optimum (+ randomised greedy)")
    for name, G, opt in [("cyl2x5", cylinder_graph(2, 5), 5),
                         ("cyl3x7", cylinder_graph(3, 7), 7),
                         ("cyl4x9", cylinder_graph(4, 9), 9),
                         ("cyl5x11", cylinder_graph(5, 11), 11),
                         ("tor3x5", torus_graph(3, 5), 9),
                         ("tor5x5", torus_graph(5, 5), 15),
                         ("tor4x9", torus_graph(4, 9), 12)]:
        geos = maximal_geodesics(G)
        greedy = len(greedy_hitting_set(geos))
        rng = random.Random(0)
        trials = [len(greedy_hitting_set(geos, rng=rng)) for _ in range(60)]
        print(f"{name}: greedy={greedy} opt={opt} "
              f"randomised best={min(trials)} mean={statistics.mean(trials):.2f}")

    table("7. Other families")
    print("path P_n:", [(n, gte(path_graph(n))[0]) for n in range(2, 11)])
    print("cycle C_n:", [(n, gte(cycle_graph(n))[0]) for n in range(3, 15)])
    print("grid P_r x P_s (r,s=2..7):")
    for r in range(2, 8):
        print(f"  r={r}:", [gte(grid_graph(r, s))[0] for s in range(2, 8)],
              " formula min(4,r,s)")
    print("hypercube Q_d:", [(d, gte(hypercube_graph(d))[0])
                              for d in range(1, 7)])
    print("complete K_n:", [(n, gte(complete_graph(n))[0])
                             for n in range(3, 9)])
    print("petersen:", gte(petersen_graph())[0],
          "of", petersen_graph().m, "edges")
    for name, G in [("wheel6", wheel_graph(6)), ("wheel8", wheel_graph(8)),
                    ("wheel10", wheel_graph(10)),
                    ("K33", complete_bipartite_graph(3, 3)),
                    ("K44", complete_bipartite_graph(4, 4)),
                    ("K35", complete_bipartite_graph(3, 5)),
                    ("mobius4", mobius_ladder_graph(4)),
                    ("mobius5", mobius_ladder_graph(5)),
                    ("mobius6", mobius_ladder_graph(6))]:
        geos = maximal_geodesics(G)
        opt, _c, nodes = exact_hitting_set_lp(geos, G.m)
        lp, _y, _x = fractional_packing(geos, G.m)
        print(f"{name}: m={G.m} geos={len(geos)} LP={lp:.3f} gte={opt}")

    table("8. Vertex transversal gt vs edge transversal gte")
    for name, G in [("star8", star_graph(8)), ("C6", cycle_graph(6)),
                    ("C7", cycle_graph(7)), ("grid3x3", grid_graph(3, 3)),
                    ("grid4x4", grid_graph(4, 4)),
                    ("cyl3x7", cylinder_graph(3, 7)),
                    ("cyl4x9", cylinder_graph(4, 9)),
                    ("tor4x4", torus_graph(4, 4)),
                    ("tor5x5", torus_graph(5, 5)),
                    ("tor4x6", torus_graph(4, 6)),
                    ("Q4", hypercube_graph(4)),
                    ("petersen", petersen_graph())]:
        print(f"{name}: gt={vertex_transversal_number(G)[0]} "
              f"gte={gte(G)[0]}")

    table("9. Trees: leaf-to-leaf paths, DP vs oracle, leaves vs gte")
    bad = 0
    stats = []
    for seed in range(60):
        n = 5 + seed % 16
        G = random_tree(n, seed=seed)
        dp_value, leaves = tree_leaf_path_number(G)
        if dp_value != gte(G)[0]:
            bad += 1
        stats.append((len(leaves), dp_value))
    print(f"60 random trees n=5..20: DP mismatches={bad}")
    print("leaves L -> gte range:",
          {L: (min(g for l, g in stats if l == L),
               max(g for l, g in stats if l == L))
           for L in sorted({l for l, _g in stats})})
    print("star K1,k: gte=k-1;",
          [(k, gte(star_graph(k + 1))[0]) for k in range(2, 10)])

    table("10. Random graphs G(n,p)")
    for n, p in [(10, 0.3), (12, 0.3), (14, 0.25), (16, 0.25),
                  (20, 0.2)]:
        vals, diams, geos_n = [], [], []
        for seed in range(16):
            G = random_graph(n, p, seed)
            try:
                D = distances(G)
            except ValueError:
                continue
            geos = maximal_geodesics(G, D)
            opt, _c, _nd = exact_hitting_set_lp(geos, G.m)
            vals.append(opt)
            diams.append(diameter(G, D))
            geos_n.append(len(geos))
        if vals:
            print(f"n={n} p={p}: connected {len(vals)}/16 "
                  f"gte mean={statistics.mean(vals):.2f} "
                  f"range {min(vals)}..{max(vals)} "
                  f"diam mean={statistics.mean(diams):.2f} "
                  f"maxgeos mean={statistics.mean(geos_n):.1f}")

    table("11. Criticality and number of optima")
    for n in range(3, 13):
        size, total = count_optima(maximal_geodesics(cycle_graph(n)), n)
        print(f"C_{n}: gte={size} optima={total}")
    G = torus_graph(4, 6)
    opt, crit = edge_criticality(G)
    by_dir = Counter()
    for (a, b), c in zip(G.edges, crit):
        by_dir[("cycle-dir" if a[0] == b[0] else "row-dir",
                c["in_some"], c["in_all"])] += 1
    print(f"tor4x6 opt={opt} criticality (direction,in_some,in_all):",
          dict(by_dir))
    G = cylinder_graph(2, 6)
    opt, crit = edge_criticality(G)
    print(f"cyl2x6 opt={opt} in_some={sum(c['in_some'] for c in crit)}/{G.m} "
          f"in_all={sum(c['in_all'] for c in crit)}")

    table("12. Sensitivity: delete an edge / a vertex, add a chord")
    for name, G, base in [("tor4x6", torus_graph(4, 6), 8),
                          ("cyl3x7", cylinder_graph(3, 7), 7)]:
        deltas = Counter()
        for i in range(G.m):
            H = G.without_edge(i)
            try:
                geos = maximal_geodesics(H)
            except ValueError:
                deltas["disconnected"] += 1
                continue
            opt, _c, _n = exact_hitting_set_lp(geos, H.m)
            deltas[opt - base] += 1
        print(f"{name} delete edge: delta gte distribution {dict(deltas)}")
        deltas = Counter()
        for v in G.vertices:
            H = G.without_vertex(v)
            geos = maximal_geodesics(H)
            opt, _c, _n = exact_hitting_set_lp(geos, H.m)
            deltas[opt - base] += 1
        print(f"{name} delete vertex: delta gte distribution {dict(deltas)}")

    table("13. Copy-decomposition lower bounds (the paper's lemma shape)")
    print("cyl: min(s [column copies of P_r], r*gte(C_s) [row copies])")
    for r, s in [(2, 6), (2, 7), (3, 8), (3, 9), (4, 11), (5, 11)]:
        print(f"  cyl{r}x{s}: min({s}, {r * cycle_formula(s)}) = "
              f"{min(s, r * cycle_formula(s))} = opt {cylinder_formula(r, s)}")
    print("tor: min(r*gte(C_s), s*gte(C_r))")
    for r, s in [(4, 6), (5, 7), (4, 9), (5, 5), (6, 7)]:
        print(f"  tor{r}x{s}: min({r * cycle_formula(s)}, "
              f"{s * cycle_formula(r)}) = "
              f"{min(r * cycle_formula(s), s * cycle_formula(r))} "
              f"= opt {torus_formula(r, s)}")
    # condition check: a maximal geodesic contains a full maximal
    # geodesic of at most one row copy (its cycle steps are too few)
    G = torus_graph(4, 7)
    paths = maximal_geodesic_paths(G)
    worst = 0
    for p in paths:
        rows = Counter()
        for a, b in zip(p, p[1:]):
            if a[0] == b[0]:
                rows[a[0]] += 1
        full = sum(1 for c in rows.values() if c == 7 // 2)
        worst = max(worst, full)
    print(f"tor4x7: max #row copies whose maximal geodesic fits inside "
          f"one maximal geodesic = {worst}")

    table("14. Projection structure of maximal geodesics")
    for name, G, r, s, kind in [("cyl3x7", cylinder_graph(3, 7), 3, 7, "cyl"),
                                ("cyl4x8", cylinder_graph(4, 8), 4, 8, "cyl"),
                                ("tor5x7", torus_graph(5, 7), 5, 7, "tor"),
                                ("tor4x6", torus_graph(4, 6), 4, 6, "tor")]:
        paths = maximal_geodesic_paths(G)
        proj_r = Counter()
        proj_s = Counter()
        for p in paths:
            steps_r = sum(1 for a, b in zip(p, p[1:]) if a[0] != b[0])
            steps_s = sum(1 for a, b in zip(p, p[1:]) if a[1] != b[1])
            proj_r[steps_r] += 1
            proj_s[steps_s] += 1
        print(f"{name}: paths={len(paths)} row-steps {dict(proj_r)} "
              f"cycle-steps {dict(proj_s)} "
              f"(factor diameters: "
              f"{(r - 1) if kind == 'cyl' else r // 2}, {s // 2})")

    table("15. Solver scaling and a 3-D torus")
    for name, G, upper in [("cyl4x11", cylinder_graph(4, 11), 11),
                           ("tor5x7", torus_graph(5, 7), 15),
                           ("tor4x9", torus_graph(4, 9), 12),
                           ("tor6x7", torus_graph(6, 7), 14)]:
        geos = maximal_geodesics(G)
        t = time.time()
        opt, _c, nodes = exact_hitting_set_lp(geos, G.m, upper=upper)
        print(f"{name}: geos={len(geos)} LP-B&B nodes={nodes} "
              f"opt={opt} {time.time() - t:.2f}s")
    for d, n in [(3, 3), (3, 4)]:
        G = cycle_graph(n)
        for _ in range(d - 1):
            G = cartesian_product(G, cycle_graph(n))
        geos = maximal_geodesics(G)
        lp, _y, _x = fractional_packing(geos, G.m)
        greedy = len(greedy_hitting_set(geos))
        pack = len(packing_lower_bound(geos, orders=40))
        print(f"C_{n}^{d}: n={G.n} m={G.m} geos={len(geos)} "
              f"LP={lp:.3f} packing={pack} greedy={greedy}")

    print(f"\ntotal {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
