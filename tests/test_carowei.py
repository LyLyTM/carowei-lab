import random
import unittest
from fractions import Fraction
from itertools import permutations

from carowei.core import (
    alpha_k, alpha_k_bruteforce, alpha_k_clique,
    alpha_k_complete_bipartite, alpha_k_cycle, alpha_k_path,
    alpha_k_value, all_graphs, best_greedy_order, clique, complete_bipartite,
    cw_bound, cycle, degree_greedy, delete_vertices, disjoint_union,
    dummy_threshold_order, empty_graph, greedy_order, hypercube,
    is_k_independent, max_k_independent_sets, path, petersen, random_graph,
    ratio, repair, scaled_classical_bound, star, threshold_order,
    threshold_selection_probability, turan_bound, delta_bound,
)


class TestAlphaK(unittest.TestCase):
    def test_branch_and_bound_matches_bruteforce(self):
        rng = random.Random(7)
        for n in range(1, 11):
            for _ in range(30):
                adj = random_graph(n, rng.random(), rng)
                for k in range(4):
                    self.assertEqual(alpha_k_value(adj, k),
                                     alpha_k_bruteforce(adj, k))

    def test_clique(self):
        for n in range(1, 10):
            for k in range(5):
                self.assertEqual(alpha_k_value(clique(n), k),
                                 alpha_k_clique(n, k))

    def test_complete_bipartite_formula(self):
        for a in range(1, 8):
            for b in range(1, 8):
                for k in range(5):
                    self.assertEqual(
                        alpha_k_value(complete_bipartite(a, b), k),
                        alpha_k_complete_bipartite(a, b, k))

    def test_path_cycle_formulas(self):
        for n in range(1, 13):
            for k in range(4):
                self.assertEqual(alpha_k_value(path(n), k),
                                 alpha_k_path(n, k))
                if n >= 3:
                    self.assertEqual(alpha_k_value(cycle(n), k),
                                     alpha_k_cycle(n, k))

    def test_known_values(self):
        self.assertEqual([alpha_k_value(petersen(), k) for k in range(4)],
                         [4, 6, 7, 10])
        self.assertEqual([alpha_k_value(hypercube(4), k) for k in range(4)],
                         [8, 8, 9, 12])
        self.assertEqual(alpha_k_value(star(9), 1), 8)
        self.assertEqual(alpha_k_value(empty_graph(5), 0), 5)

    def test_max_sets_are_feasible_and_maximum(self):
        adj = petersen()
        for k in range(3):
            sets = max_k_independent_sets(adj, k)
            self.assertTrue(sets)
            for mask in sets:
                self.assertTrue(is_k_independent(adj, mask, k))
                self.assertEqual(bin(mask).count("1"), alpha_k_value(adj, k))

    def test_disjoint_union_additive(self):
        g = disjoint_union([cycle(5), clique(4), star(6)])
        for k in range(4):
            self.assertEqual(
                alpha_k_value(g, k),
                alpha_k_value(cycle(5), k) + alpha_k_value(clique(4), k)
                + alpha_k_value(star(6), k))
            self.assertEqual(
                cw_bound(g, k),
                cw_bound(cycle(5), k) + cw_bound(clique(4), k)
                + cw_bound(star(6), k))


class TestBound(unittest.TestCase):
    def test_census_n6_no_violations(self):
        for k in range(4):
            for adj in all_graphs(6):
                self.assertGreaterEqual(alpha_k_value(adj, k),
                                        cw_bound(adj, k))

    def test_equality_examples(self):
        # C4 and the octahedral graph K_{2,2,2} meet the k=1 bound.
        self.assertEqual(alpha_k_value(cycle(4), 1), cw_bound(cycle(4), 1))
        # K_{2,2,2}: clique minus a perfect matching
        from carowei.core import graph_from_edges
        edges = [(u, v) for u in range(6) for v in range(u + 1, 6)
                 if u // 2 != v // 2]
        octa = graph_from_edges(6, edges)
        self.assertEqual(alpha_k_value(octa, 1), 2)
        self.assertEqual(cw_bound(octa, 1), 2)
        # Empty graph: equality for every k.
        for k in range(4):
            self.assertEqual(cw_bound(empty_graph(6), k), 6)

    def test_classical_k0_equality_is_clique_union(self):
        g = disjoint_union([clique(3), clique(2), clique(1)])
        self.assertEqual(alpha_k_value(g, 0), 3)
        self.assertEqual(cw_bound(g, 0), 3)

    def test_scaled_classical_bound_is_false(self):
        # (k+1) * sum 1/(deg+1) can exceed alpha_k (star, k=1).
        adj = star(7)
        self.assertGreater(scaled_classical_bound(adj, 1),
                           alpha_k_value(adj, 1))

    def test_weaker_bounds_below_cw(self):
        rng = random.Random(3)
        for _ in range(200):
            adj = random_graph(9, rng.random(), rng)
            for k in range(3):
                self.assertGreaterEqual(cw_bound(adj, k),
                                        turan_bound(adj, k))
                self.assertGreaterEqual(turan_bound(adj, k),
                                        delta_bound(adj, k))

    def test_alpha_k_at_most_k_plus_1_alpha_0(self):
        for adj in all_graphs(6):
            a0 = alpha_k_value(adj, 0)
            for k in range(4):
                self.assertLessEqual(alpha_k_value(adj, k), (k + 1) * a0)

    def test_bound_monotone_in_k(self):
        rng = random.Random(5)
        for _ in range(100):
            adj = random_graph(8, rng.random(), rng)
            bounds = [cw_bound(adj, k) for k in range(6)]
            self.assertEqual(bounds, sorted(bounds))


class TestRandomOrderRules(unittest.TestCase):
    def test_threshold_expectation_is_scaled_classical(self):
        adj = complete_bipartite(3, 4)
        for k in (1, 2):
            total = Fraction(0)
            for order in permutations(range(7)):
                total += bin(threshold_order(adj, k, order)).count("1")
            mean = total / 5040
            self.assertEqual(mean, scaled_classical_bound(adj, k))
            self.assertEqual(
                mean,
                sum(threshold_selection_probability(adj, k, v)
                    for v in range(7)))

    def test_threshold_set_can_be_infeasible(self):
        # Centre first: every leaf has one earlier neighbour, so the
        # whole star is selected and the centre has degree 6 > k=1.
        adj = star(7)
        mask = threshold_order(adj, 1, list(range(7)))
        self.assertEqual(mask, (1 << 7) - 1)
        self.assertFalse(is_k_independent(adj, mask, 1))

    def test_dummy_threshold_expectation_is_cw_bound(self):
        adj = complete_bipartite(3, 4)
        k = 1
        items = list(range(7)) + [-1]
        total = Fraction(0)
        count = 0
        for order in permutations(items):
            total += bin(dummy_threshold_order(adj, k, order)).count("1")
            count += 1
        self.assertEqual(total / count, cw_bound(adj, k))

    def test_greedy_always_feasible_but_can_miss_bound(self):
        # On most graphs random-order greedy beats the bound in
        # expectation (star K_{1,6}, k=1: mean 34/7 > bound 17/4), but
        # not always: for the tree below at k=2 the exact mean over
        # all 720 orders is 22/5, below the bound 31/7 (alpha_2 = 5),
        # so this algorithm alone does not prove the bound.
        from carowei.core import graph_from_edges
        adj = graph_from_edges(6, [(0, 1), (1, 3), (1, 4), (1, 5)])
        total = Fraction(0)
        for order in permutations(range(6)):
            mask = greedy_order(adj, 2, order)
            self.assertTrue(is_k_independent(adj, mask, 2))
            total += bin(mask).count("1")
        self.assertEqual(total / 720, Fraction(22, 5))
        self.assertEqual(cw_bound(adj, 2), Fraction(31, 7))
        self.assertLess(total / 720, cw_bound(adj, 2))
        self.assertEqual(alpha_k_value(adj, 2), 5)

    def test_repair_makes_feasible(self):
        rng = random.Random(11)
        for _ in range(100):
            adj = random_graph(9, 0.5, rng)
            order = list(range(9))
            rng.shuffle(order)
            for k in range(3):
                mask = repair(adj, k, threshold_order(adj, k, order))
                self.assertTrue(is_k_independent(adj, mask, k))

    def test_degree_greedy_feasible(self):
        rng = random.Random(13)
        for _ in range(100):
            adj = random_graph(10, rng.random(), rng)
            for k in range(3):
                self.assertTrue(is_k_independent(
                    adj, degree_greedy(adj, k), k))


if __name__ == "__main__":
    unittest.main()
