"""Benchmarks for carowei-lab.  Run: python3 -m benchmarks.bench

All arithmetic is exact (integers and Fractions).  Random graphs use
fixed seeds.  The census covers every labelled graph on 6 vertices.
"""

import random
import time
from collections import Counter
from fractions import Fraction
from itertools import permutations

from carowei.core import (
    alpha_k, alpha_k_complete_bipartite, alpha_k_value, all_graphs,
    best_greedy_order, clique, complete_bipartite, component_shapes,
    cw_bound, cycle, degree_greedy, delete_vertices, delta_bound,
    dummy_threshold_order, greedy_order, hypercube, is_k_independent,
    order_rule_stats, path, petersen, random_graph, ratio, repair,
    scaled_classical_bound, star, threshold_order, turan_bound,
)


def fmt(fr):
    return f"{fr} ({float(fr):.4f})" if isinstance(fr, Fraction) else str(fr)


def table1_census():
    print("== 1. Census: all 32768 labelled graphs on n=6 ==")
    for k in range(4):
        viol = eq = 0
        ratios, slacks = [], []
        for adj in all_graphs(6):
            a, b = alpha_k_value(adj, k), cw_bound(adj, k)
            viol += a < b
            eq += a == b
            ratios.append(Fraction(a, 1) / b)
            slacks.append(a - b)
        print(f"k={k}: violations={viol} equality={eq} "
              f"min_ratio={fmt(min(ratios))} max_ratio={fmt(max(ratios))} "
              f"mean_ratio={float(sum(ratios) / len(ratios)):.4f} "
              f"mean_slack={float(sum(slacks) / len(slacks)):.4f}")


def table2_equality_shapes():
    print("\n== 2. Equality cases by component shapes (n=6 census) ==")
    for k in range(3):
        shapes = Counter()
        for adj in all_graphs(6):
            if alpha_k_value(adj, k) == cw_bound(adj, k):
                shapes[component_shapes(adj)] += 1
        print(f"k={k}: {sum(shapes.values())} graphs, "
              f"{len(shapes)} component shapes")
        for shape, count in sorted(shapes.items()):
            print(f"   {shape}: {count}")


def table3_families():
    print("\n== 3. Structured families: alpha_k / bound / ratio ==")
    fams = [("K8", clique(8)), ("C9", cycle(9)), ("P9", path(9)),
            ("star9", star(9)), ("K4,4", complete_bipartite(4, 4)),
            ("K2,7", complete_bipartite(2, 7)), ("Petersen", petersen()),
            ("Q4", hypercube(4))]
    for name, g in fams:
        cells = []
        for k in range(4):
            cells.append(f"k={k}: {alpha_k_value(g, k)}/"
                         f"{cw_bound(g, k)}={float(ratio(g, k)):.3f}")
        print(f"{name:9s} " + "  ".join(cells))


def table4_bipartite():
    print("\n== 4. Complete bipartite K_{a,b}: equality scan a,b<=14 ==")
    for k in range(4):
        eq = [(a, b) for a in range(1, 15) for b in range(a, 15)
              if alpha_k_complete_bipartite(a, b, k)
              == cw_bound(complete_bipartite(a, b), k)]
        print(f"k={k}: equality at {eq}")
    print("ratio alpha_1/bound for K_{a,a}, a=1..10:",
          [round(float(ratio(complete_bipartite(a, a), 1)), 3)
           for a in range(1, 11)])


def table5_scaling():
    # Closed forms for alpha_1 (verified vs brute force in the tests);
    # branch and bound is not used at n=48.
    from carowei.core import alpha_k_clique, alpha_k_cycle, alpha_k_path
    print("\n== 5. Scaling in n (k=1): alpha / bound / ratio ==")
    fams = [("clique", clique, lambda n: alpha_k_clique(n, 1)),
            ("cycle", cycle, lambda n: alpha_k_cycle(n, 1)),
            ("path", path, lambda n: alpha_k_path(n, 1)),
            ("star", star, lambda n: n - 1)]
    for name, make, alpha1 in fams:
        cells = []
        for n in (6, 12, 24, 48):
            g = make(n)
            b = cw_bound(g, 1)
            cells.append(f"n={n}: {alpha1(n)}/"
                         f"{float(b):.2f}="
                         f"{float(Fraction(alpha1(n), 1) / b):.3f}")
        print(f"{name:7s} " + "  ".join(cells))


def table6_random_order():
    print("\n== 6. Random-order rules, exact over all permutations ==")
    print("(greedy = feasible greedy; threshold = <=k earlier neighbours;"
          " dummy = threshold with k dummy tokens, expectation = bound;"
          " repair = dummy set with max-degree deletions)")
    for name, g in [("star6", star(6)), ("C6", cycle(6)),
                    ("K3,3", complete_bipartite(3, 3)),
                    ("K6", clique(6)), ("P6", path(6))]:
        for k in (1, 2):
            gs = order_rule_stats(g, k, greedy_order)
            ts = order_rule_stats(g, k, threshold_order)
            items = list(range(6)) + [-d for d in range(1, k + 1)]
            feas = tot = 0
            rep = Fraction(0)
            for order in permutations(items):
                m = dummy_threshold_order(g, k, order)
                tot += 1
                feas += is_k_independent(g, m, k)
                rep += bin(repair(g, k, m)).count("1")
            print(f"{name} k={k}: alpha={alpha_k_value(g, k)} "
                  f"bound={fmt(cw_bound(g, k))} "
                  f"greedy_mean={fmt(gs['mean'])} "
                  f"greedy_min={gs['min']} greedy_max={gs['max']} "
                  f"threshold_mean={fmt(ts['mean'])} "
                  f"threshold_feasible={fmt(ts['feasible_fraction'])} "
                  f"dummy_feasible={fmt(Fraction(feas, tot))} "
                  f"repair_mean={fmt(rep / tot)}")


def table7_ablation():
    print("\n== 7. Ablations on the n=6 census ==")
    for k in range(3):
        scaled_viol = deg_below = deg_fail = 0
        turan_gap = delta_gap = Fraction(0)
        for adj in all_graphs(6):
            a, b = alpha_k_value(adj, k), cw_bound(adj, k)
            scaled_viol += a < scaled_classical_bound(adj, k)
            g = bin(degree_greedy(adj, k)).count("1")
            deg_below += g < b
            deg_fail += g < a
            turan_gap = max(turan_gap, b - turan_bound(adj, k))
            delta_gap = max(delta_gap, b - delta_bound(adj, k))
        print(f"k={k}: scaled-classical bound false on {scaled_viol}/32768; "
              f"degree-greedy below CW bound on {deg_below}, "
              f"below alpha_k on {deg_fail}; "
              f"max CW-Turan gap {fmt(turan_gap)}, "
              f"max CW-Delta gap {fmt(delta_gap)}")


def table8_induction():
    print("\n== 8. Closed-neighbourhood deletion induction (n=6 census) ==")
    print("alpha_k(G) >= 1 + alpha_k(G - N[v]); the induction step needs"
          " some v with bound(G) - bound(G - N[v]) <= 1.")
    for k in range(3):
        worst = Fraction(0)
        ok = 0
        for adj in all_graphs(6):
            b = cw_bound(adj, k)
            drops = []
            for v in range(6):
                removed = {v} | {u for u in range(6) if adj[v] >> u & 1}
                drops.append(b - cw_bound(delete_vertices(adj, removed), k))
            worst = max(worst, min(drops))
            ok += min(drops) <= 1
        print(f"k={k}: graphs where some v works: {ok}/32768; "
              f"worst-case min drop {fmt(worst)}")


def table9_random():
    print("\n== 9. Random graphs G(n,p), 60 seeded samples each ==")
    rng = random.Random(42)
    for n, p in [(12, 0.2), (12, 0.5), (12, 0.8), (16, 0.3)]:
        for k in (1, 2):
            rs = [ratio(random_graph(n, p, rng), k) for _ in range(60)]
            print(f"G({n},{p}) k={k}: mean ratio "
                  f"{float(sum(rs) / len(rs)):.3f}, "
                  f"min {float(min(rs)):.3f}, max {float(max(rs)):.3f}")


def table10_increments_and_solver():
    print("\n== 10. Increments in k and solver effort ==")
    for k in range(3):
        c = Counter()
        mult_eq = 0
        for adj in all_graphs(6):
            c[alpha_k_value(adj, k + 1) - alpha_k_value(adj, k)] += 1
            mult_eq += (alpha_k_value(adj, k + 1)
                        == (k + 2) * alpha_k_value(adj, 0))
        print(f"alpha_{k + 1}-alpha_{k} distribution: {sorted(c.items())}; "
              f"alpha_{k + 1}=(k+2)*alpha_0 on {mult_eq}/32768")
    for name, g in [("Petersen", petersen()), ("Q4", hypercube(4)),
                    ("K8,8", complete_bipartite(8, 8)), ("C20", cycle(20))]:
        for k in (1, 2):
            value, nodes = alpha_k(g, k)
            print(f"{name} k={k}: alpha={value}, branch-and-bound nodes "
                  f"{nodes} vs 2^n={2 ** len(g)}; "
                  f"best greedy order (n<=8 only) "
                  f"{best_greedy_order(g, k) if len(g) <= 8 else '-'}")


def main():
    start = time.time()
    table1_census()
    table2_equality_shapes()
    table3_families()
    table4_bipartite()
    table5_scaling()
    table6_random_order()
    table7_ablation()
    table8_induction()
    table9_random()
    table10_increments_and_solver()
    print(f"\nTotal: {time.time() - start:.1f}s")


if __name__ == "__main__":
    main()
