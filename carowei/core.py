"""Exact laboratory for the Caro--Wei bound for k-independence.

Inspired by Yair Caro and Raphael Yuster, "A Caro--Wei bound for
k-independence" (arXiv:2612.41282, submitted 24 Dec 2026).  Only the
abstract was read.  It defines alpha_k(G) as the maximum cardinality of
a vertex subset inducing a subgraph of maximum degree at most k, and
claims alpha_k(G) >= sum_v (k+1)/(deg(v)+k+1), settling a conjecture
of Bojilov, Caro, Hansberg and Nenov.  This lab does not reproduce the
proof; it formalises the definitions from the abstract and studies the
bound exactly (integers and Fractions, standard library only) on
censuses, structured families, random-order algorithms and ablations.

Graphs are simple undirected, stored as a list of adjacency bitmasks.
"""

from fractions import Fraction
from itertools import combinations, permutations
import random


# ---------------------------------------------------------------- graphs

def graph_from_edges(n, edges):
    adj = [0] * n
    for u, v in edges:
        if u == v:
            raise ValueError("loops are not allowed")
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    return adj


def degrees(adj):
    return [bin(a).count("1") for a in adj]


def edge_list(adj):
    return [(u, v) for u in range(len(adj)) for v in range(u + 1, len(adj))
            if adj[u] >> v & 1]


def all_graphs(n):
    """Yield every labelled graph on n vertices as adjacency bitmasks."""
    pairs = [(u, v) for u in range(n) for v in range(u + 1, n)]
    for mask in range(1 << len(pairs)):
        adj = [0] * n
        for i, (u, v) in enumerate(pairs):
            if mask >> i & 1:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
        yield adj


def empty_graph(n):
    return [0] * n


def clique(n):
    return [((1 << n) - 1) ^ (1 << v) for v in range(n)]


def path(n):
    return graph_from_edges(n, [(i, i + 1) for i in range(n - 1)])


def cycle(n):
    return graph_from_edges(n, [(i, (i + 1) % n) for i in range(n)])


def star(n):
    """K_{1,n-1} with centre 0."""
    return graph_from_edges(n, [(0, i) for i in range(1, n)])


def complete_bipartite(a, b):
    return graph_from_edges(a + b, [(u, a + v) for u in range(a)
                                     for v in range(b)])


def petersen():
    edges = [(i, (i + 1) % 5) for i in range(5)]
    edges += [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
    edges += [(i, 5 + i) for i in range(5)]
    return graph_from_edges(10, edges)


def hypercube(d):
    n = 1 << d
    return graph_from_edges(n, [(v, v ^ (1 << i)) for v in range(n)
                                 for i in range(d) if v < v ^ (1 << i)])


def disjoint_union(graphs):
    adj = []
    offset = 0
    for g in graphs:
        adj.extend(a << offset for a in g)
        offset += len(g)
    return adj


def random_graph(n, p, rng):
    return graph_from_edges(n, [(u, v) for u in range(n)
                                 for v in range(u + 1, n)
                                 if rng.random() < p])


def induced_degrees(adj, subset_mask):
    return {v: bin(adj[v] & subset_mask).count("1")
            for v in range(len(adj)) if subset_mask >> v & 1}


def is_k_independent(adj, subset_mask, k):
    return all(d <= k for d in induced_degrees(adj, subset_mask).values())


# ------------------------------------------------------------- alpha_k

def alpha_k_bruteforce(adj, k):
    """Exact alpha_k by subset enumeration, largest first."""
    n = len(adj)
    for size in range(n, -1, -1):
        for subset in combinations(range(n), size):
            mask = 0
            for v in subset:
                mask |= 1 << v
            if is_k_independent(adj, mask, k):
                return size
    return 0


def alpha_k(adj, k):
    """Exact alpha_k by branch and bound.

    Vertices are decided in a fixed order; a vertex may join the set
    only if neither it nor any already-chosen neighbour would exceed
    induced degree k.  Returns (value, nodes_visited).
    """
    n = len(adj)
    order = sorted(range(n), key=lambda v: -bin(adj[v]).count("1"))
    chosen_deg = [0] * n
    best = [0]
    nodes = [0]

    def rec(i, chosen_count):
        nodes[0] += 1
        if chosen_count + (n - i) <= best[0]:
            return
        if i == n:
            best[0] = max(best[0], chosen_count)
            return
        v = order[i]
        nbrs = [u for u in range(n) if adj[v] >> u & 1]
        # feasibility: v's induced degree after joining is the number
        # of chosen neighbours; each chosen neighbour gains one.
        chosen_nbrs = [u for u in nbrs if _is_chosen(u)]
        if len(chosen_nbrs) <= k and all(chosen_deg[u] < k
                                          for u in chosen_nbrs):
            _set_chosen(v, True)
            chosen_deg[v] = len(chosen_nbrs)
            for u in chosen_nbrs:
                chosen_deg[u] += 1
            rec(i + 1, chosen_count + 1)
            for u in chosen_nbrs:
                chosen_deg[u] -= 1
            chosen_deg[v] = 0
            _set_chosen(v, False)
        rec(i + 1, chosen_count)

    chosen = [False] * n

    def _is_chosen(u):
        return chosen[u]

    def _set_chosen(v, flag):
        chosen[v] = flag

    rec(0, 0)
    return best[0], nodes[0]


_alpha_cache = {}


def alpha_k_value(adj, k):
    """Memoised alpha_k value (census tables revisit every graph)."""
    key = (tuple(adj), k)
    if key not in _alpha_cache:
        _alpha_cache[key] = alpha_k(adj, k)[0]
    return _alpha_cache[key]


def max_k_independent_sets(adj, k):
    """All maximum k-independent sets (as masks), by enumeration."""
    n = len(adj)
    target = alpha_k_value(adj, k)
    out = []
    for subset in combinations(range(n), target):
        mask = 0
        for v in subset:
            mask |= 1 << v
        if is_k_independent(adj, mask, k):
            out.append(mask)
    return out


# ---------------------------------------------------------------- bounds

def cw_bound(adj, k):
    """The Caro--Wei type bound sum_v (k+1)/(deg(v)+k+1), exact."""
    return sum((Fraction(k + 1, d + k + 1) for d in degrees(adj)),
               Fraction(0))


def slack(adj, k):
    return alpha_k_value(adj, k) - cw_bound(adj, k)


def ratio(adj, k):
    b = cw_bound(adj, k)
    return Fraction(alpha_k_value(adj, k), 1) / b if b else None


def turan_bound(adj, k):
    """n(k+1)/(avg_deg + k + 1): Jensen weakening of the CW bound."""
    n = len(adj)
    if n == 0:
        return Fraction(0)
    avg = Fraction(sum(degrees(adj)), n)
    return Fraction(n * (k + 1), 1) / (avg + k + 1)


def delta_bound(adj, k):
    """n(k+1)/(Delta + k + 1): cruder still."""
    n = len(adj)
    if n == 0:
        return Fraction(0)
    return Fraction(n * (k + 1), max(degrees(adj)) + k + 1)


def scaled_classical_bound(adj, k):
    """(k+1) * sum_v 1/(deg(v)+1): naive scaling of classical CW."""
    return (k + 1) * sum((Fraction(1, d + 1) for d in degrees(adj)),
                          Fraction(0))


# ------------------------------------------------- random-order rules

def greedy_order(adj, k, order):
    """Feasible greedy: add v (in order) if the set stays k-independent."""
    chosen = 0
    for v in order:
        cand = chosen | (1 << v)
        if is_k_independent(adj, cand, k):
            chosen = cand
    return chosen


def threshold_order(adj, k, order):
    """Rule B: select v iff at most k neighbours precede v.

    This is the direct generalisation of the classical Caro--Wei
    random-ordering proof.  The selected set need not be k-independent
    for k >= 1 (a vertex early in the order can collect arbitrarily
    many selected neighbours later).
    """
    position = {v: i for i, v in enumerate(order)}
    chosen = 0
    for v in range(len(adj)):
        earlier = sum(1 for u in range(len(adj))
                      if adj[v] >> u & 1 and position[u] < position[v])
        if earlier <= k:
            chosen |= 1 << v
    return chosen


def threshold_selection_probability(adj, k, v):
    """P(v selected by rule B) = (k+1)/(deg(v)+1), exact.

    Among the deg(v)+1 vertices of the closed neighbourhood, v's rank
    is uniform, and v is selected iff its rank is at most k+1.  Hence
    the expected size of the rule-B set is the naively scaled classical
    bound (k+1) * sum_v 1/(deg(v)+1), which can exceed alpha_k: the
    set is infeasible in general, so this expectation proves nothing.
    The true bound has deg(v)+k+1 in the denominator instead.
    """
    d = bin(adj[v]).count("1")
    return Fraction(min(k + 1, d + 1), d + 1)


def dummy_threshold_order(adj, k, order):
    """Rule C: threshold rule with k dummy tokens in the ordering.

    ``order`` is a permutation of range(n) plus the dummy tokens
    -1, ..., -k.  Vertex v is selected iff the number of earlier
    neighbours plus earlier dummies is at most k.  Among the
    deg(v)+1+k items of N[v] plus dummies, v's rank is uniform, so
    P(v selected) = (k+1)/(deg(v)+k+1) exactly and the expected size
    of the selected set equals the Caro--Wei bound.  The set is still
    not always k-independent (an early vertex can collect many later
    selected neighbours), so expectation alone does not prove the
    bound; the lab measures how often it is feasible.
    """
    position = {v: i for i, v in enumerate(order)}
    dummies_before = {v: sum(1 for d in range(1, k + 1)
                              if position[-d] < position[v])
                      for v in range(len(adj))}
    chosen = 0
    for v in range(len(adj)):
        earlier = sum(1 for u in range(len(adj))
                      if adj[v] >> u & 1 and position[u] < position[v])
        if earlier + dummies_before[v] <= k:
            chosen |= 1 << v
    return chosen


def repair(adj, k, mask):
    """Delete max-induced-degree vertices until k-independent.

    Ties break by smallest index.  Returns the repaired mask.
    """
    while True:
        degs = induced_degrees(adj, mask)
        bad = [v for v, d in degs.items() if d > k]
        if not bad:
            return mask
        victim = max(bad, key=lambda v: (degs[v], -v))
        mask &= ~(1 << victim)


def degree_greedy(adj, k):
    """Feasible greedy in nondecreasing degree order."""
    order = sorted(range(len(adj)),
                   key=lambda v: (bin(adj[v]).count("1"), v))
    return greedy_order(adj, k, order)


def order_rule_stats(adj, k, rule):
    """Exact stats of a rule over all permutations (n <= 8)."""
    n = len(adj)
    sizes = []
    feasible = 0
    total = 0
    for order in permutations(range(n)):
        mask = rule(adj, k, order)
        sizes.append(bin(mask).count("1"))
        feasible += is_k_independent(adj, mask, k)
        total += 1
    return {
        "mean": Fraction(sum(sizes), total),
        "min": min(sizes),
        "max": max(sizes),
        "feasible_fraction": Fraction(feasible, total),
        "permutations": total,
    }


def best_greedy_order(adj, k):
    n = len(adj)
    return max(bin(greedy_order(adj, k, order)).count("1")
               for order in permutations(range(n)))


# ------------------------------------------------------- closed forms

def alpha_k_complete_bipartite(a, b, k):
    """Closed form, verified against brute force in the tests.

    Choosing x vertices on the a-side and y on the b-side forces
    x <= k or y = 0, and y <= k or x = 0.
    """
    return max(a, b, min(a, k) + min(b, k))


def alpha_k_clique(n, k):
    return min(n, k + 1)


def alpha_k_path(n, k):
    # k >= 2: whole path has max degree 2.  k = 1: delete every third
    # vertex pattern gives ceil(2n/3)... verified by brute force.
    if k >= 2:
        return n
    if k == 0:
        return (n + 1) // 2
    return n - n // 3 if n % 3 != 2 else n - n // 3


def alpha_k_cycle(n, k):
    if k >= 2:
        return n
    if k == 0:
        return n // 2
    return (2 * n) // 3


def is_disjoint_union_of_small_cliques(adj, k):
    """True iff every component is a clique of size <= k+1.

    Then alpha_k = n (the whole graph is k-independent), but the bound
    is strictly below n unless the graph is empty, so these are not
    equality cases in general.  The census characterises the actual
    equality cases by component shapes.
    """
    n = len(adj)
    seen = [False] * n
    for s in range(n):
        if seen[s]:
            continue
        comp = []
        stack = [s]
        seen[s] = True
        while stack:
            v = stack.pop()
            comp.append(v)
            for u in range(n):
                if adj[v] >> u & 1 and not seen[u]:
                    seen[u] = True
                    stack.append(u)
        if len(comp) > k + 1:
            return False
        for v in comp:
            if bin(adj[v]).count("1") != len(comp) - 1:
                return False
    return True


def colour_classes(adj, subset_mask):
    """Greedy colouring of the induced subgraph; returns colour count.

    A k-independent set is (k+1)-colourable greedily, hence
    alpha_k <= (k+1) * alpha_0.
    """
    colour = {}
    for v in range(len(adj)):
        if not (subset_mask >> v & 1):
            continue
        used = {colour[u] for u in range(len(adj))
                if adj[v] >> u & 1 and u in colour}
        c = 0
        while c in used:
            c += 1
        colour[v] = c
    return max(colour.values()) + 1 if colour else 0


def component_shapes(adj):
    """Sorted tuple of (size, edges) per connected component."""
    n = len(adj)
    seen = [False] * n
    shapes = []
    for s in range(n):
        if seen[s]:
            continue
        comp = []
        stack = [s]
        seen[s] = True
        while stack:
            v = stack.pop()
            comp.append(v)
            for u in range(n):
                if adj[v] >> u & 1 and not seen[u]:
                    seen[u] = True
                    stack.append(u)
        edges = sum(bin(adj[v]).count("1") for v in comp) // 2
        shapes.append((len(comp), edges))
    return tuple(sorted(shapes))


def delete_vertices(adj, removed):
    """Induced subgraph on the complement of ``removed`` (a set)."""
    keep = [v for v in range(len(adj)) if v not in removed]
    index = {v: i for i, v in enumerate(keep)}
    return graph_from_edges(len(keep),
                            [(index[u], index[v]) for u, v in edge_list(adj)
                             if u in index and v in index])
