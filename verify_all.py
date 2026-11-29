"""Independent finite checks for the NSC minimum and stability manuscript.

Run: python3 -m pip install networkx
     python3 verify_all.py

All arithmetic is exact. Passing finite tests is *not* a mathematical proof.
The official proof is in main.tex.
"""

import argparse
from collections import defaultdict
from itertools import combinations
import networkx as nx


def h(s, n):
    return s * (n - s)


def greedy_values(n, p):
    values = [0] * (n + 1)
    for s in range(n - 1, -1, -1):
        values[s] = h(s, n) + values[min(s + p, n)]
    return values


def minimum_nsc(n, p):
    q, r = divmod(n - 1, p)
    base = p * q * (q + 1) // 2 + p * p * (q**3 - q) // 6
    return base + r * (q + 1) * (2 + p * q) // 2 - (q + 1 if r == 1 else 0)


def tree_profile(T):
    eccentricities = nx.eccentricity(T)
    radius = min(eccentricities.values())
    centers = [v for v, e in eccentricities.items() if e == radius]
    distance = nx.multi_source_dijkstra_path_length(T, centers)
    layers = [0] * (max(distance.values()) + 1)
    for level in distance.values():
        layers[level] += 1
    cumulative = []
    running = 0
    for count in layers:
        running += count
        cumulative.append(running)
    return centers, layers, cumulative, eccentricities


def expected_extremal_trees(n, p):
    """Construct exactly one representative of each predicted isomorphism class."""
    q, r = divmod(n - 1, p)
    if r != 1:
        T = nx.Graph()
        T.add_node(0)
        next_vertex = 1
        for arm in range(p):
            parent = 0
            for _ in range(q + (arm < r)):
                T.add_edge(parent, next_vertex)
                parent = next_vertex
                next_vertex += 1
        return [T]

    family = []
    for a in range((p + 1) // 2, p):
        T = nx.Graph([(0, 1)])
        next_vertex = 2
        for root, number_of_arms in ((0, a), (1, p - a)):
            for _ in range(number_of_arms):
                parent = root
                for _ in range(q):
                    T.add_edge(parent, next_vertex)
                    parent = next_vertex
                    next_vertex += 1
        family.append(T)
    return family


def check_algebra_and_unique_greedy(max_n):
    states = separation = 0
    for n in range(3, max_n + 1):
        for p in range(2, n):
            g = greedy_values(n, p)
            f = minimum_nsc(n, p)
            assert f == min(g[1], g[2]), (n, p, 'F = min(G(1), G(2))')

            a, b = divmod(n, p)
            for x in range(p + 1):
                formula = ((a + 1) * x * (b - x) if x <= b
                           else a * (x - b) * (p - x))
                assert g[x] - g[0] == formula, (n, p, x, 'quadratic formula')
            for s in range(p, n):
                K = (n - s + p - 1) // p
                t = n - s - (K - 1) * p
                assert g[s + 1] - g[s] == K * (t - s - 1), (n, p, s, 'difference')
            q, r = divmod(n - 1, p)
            expected = q * (p - 2) if r == 0 else (-(q + 1) if r == 1 else (q + 1) * (r - 2))
            assert g[2] - g[1] == expected, (n, p, 'center comparison')

            for u in range(1, n):
                for v in range(max(u + 1, p + 1), n + 1):
                    assert g[u] - g[v] >= v - u, (n, p, u, v, 'linear separation')
                    separation += 1

            optimum = [0] * (n + 1)
            count = [0] * (n + 1)
            count[n] = 1
            for s in range(n - 1, 0, -1):
                choices = [(h(s, n) + optimum[v], count[v]) for v in range(s + 1, min(s + p, n) + 1)]
                lowest = min(cost for cost, _ in choices)
                number = sum(number for cost, number in choices if cost == lowest)
                assert (lowest, number) == (g[s], 1), (n, p, s, 'unique greedy optimum')
                optimum[s], count[s] = lowest, number
                states += 1
    return states, separation


def check_trees(max_order):
    all_trees = extremal_trees = sharp = categories = 0
    for n in range(3, max_order + 1):
        actual_minimizers = defaultdict(list)
        found_p = set()
        for T in nx.nonisomorphic_trees(n):
            p = sum(T.degree(v) == 1 for v in T)
            found_p.add(p)
            c, layers, S, ecc = tree_profile(T)
            csize = len(c)
            assert csize in (1, 2)
            assert layers[0] == csize
            assert S[-1] == n
            assert all(2 <= x <= p for x in layers[1:]), (n, p, layers)

            f = minimum_nsc(n, p)
            g = greedy_values(n, p)
            value = sum(abs(x - y) for x, y in combinations(ecc.values(), 2))
            assert value == sum(s * (n - s) for s in S[:-1]), (n, p, 'cut identity')
            assert value >= f, (n, p, 'minimum bound')

            L = len(S) - 1
            capacity = [min(S[i] + p, n) for i in range(L)]
            D = sum(capacity[i] - S[i + 1] for i in range(L))
            alpha = g[csize] - f
            defect_sum = sum(g[S[i + 1]] - g[capacity[i]] for i in range(L))
            assert D >= 0 and alpha >= 0
            assert value - f == alpha + defect_sum, (n, p, 'exact decomposition')
            assert value - f >= alpha + D, (n, p, 'stability bound')
            for i in range(L):
                if S[i + 1] == capacity[i]:
                    assert g[S[i + 1]] - g[capacity[i]] == 0
                else:
                    assert S[i + 1] < capacity[i]
                    assert g[S[i + 1]] - g[capacity[i]] >= capacity[i] - S[i + 1]
            nongreedy = sum(S[i + 1] < capacity[i] for i in range(L))
            assert nongreedy <= D
            min_layers = (n - csize + p - 1) // p
            assert min_layers <= L <= min_layers + D
            assert nx.diameter(T) == 2 * L + csize - 1
            k = value - f
            assert L <= min_layers + k - alpha
            assert nx.diameter(T) <= 2 * min_layers + csize - 1 + 2 * (k - alpha)
            q, r = divmod(n - 1, p)
            if r == 1 and k < q + 1:
                assert csize == 2
            if r == 0 and p > 2 and k < q * (p - 2):
                assert csize == 1
            if r >= 3 and k < (q + 1) * (r - 2):
                assert csize == 1

            if D > 0 and k == alpha + D:
                sharp += 1
            if value == f:
                actual_minimizers[p].append(T)
                assert layers[1] == p
                assert all(T.degree(v) <= 2 for v in T if v not in c), (n, p, 'rigidity')
                assert csize == (2 if r == 1 else 1)
            all_trees += 1

        assert found_p == set(range(2, n)), (n, 'missing leaf count', found_p)
        for p in range(2, n):
            predicted = expected_extremal_trees(n, p)
            actual = actual_minimizers[p]
            q, r = divmod(n - 1, p)
            assert len(predicted) == (p // 2 if r == 1 else 1)
            assert len(actual) == len(predicted), (n, p, 'equality iff: count')
            for i, example in enumerate(predicted):
                assert example.number_of_nodes() == n
                assert sum(example.degree(v) == 1 for v in example) == p
                assert not any(nx.is_isomorphic(example, other) for other in predicted[i + 1:])
                assert sum(nx.is_isomorphic(example, T) for T in actual) == 1, (n, p, 'predicted class missing')
            for T in actual:
                assert sum(nx.is_isomorphic(T, example) for example in predicted) == 1, (n, p, 'unexpected equality class')
            categories += 1
            extremal_trees += len(actual)

    example = nx.Graph([(0, 1), (0, 4), (1, 2), (1, 3), (4, 5)])
    C, layers, S, ecc = tree_profile(example)
    assert (len(C), layers) == (1, [1, 2, 3])
    f = minimum_nsc(6, 3)
    value = sum(abs(x - y) for x, y in combinations(ecc.values(), 2))
    D = sum(min(S[i] + 3, 6) - S[i + 1] for i in range(len(S) - 1))
    assert (value, f, D) == (14, 13, 1), 'sharpness example'
    return all_trees, categories, extremal_trees, sharp


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--max-n', type=int, default=60, help='Max n for algebra/DP tests (default: 60)')
    parser.add_argument('--trees-up-to', type=int, default=15, help='Largest tree order for exhaustive tests (default: 15)')
    args = parser.parse_args()
    if args.max_n < 3 or args.trees_up_to < 3:
        parser.error('Both maxima must be at least 3')
    states, separation = check_algebra_and_unique_greedy(args.max_n)
    trees, classes, minimizers, sharp = check_trees(args.trees_up_to)
    print('PASS: exact-integer verification (not a proof)')
    print(f'Algebra/unique-greedy DP states: {states}')
    print(f'Linear-separation inequalities checked: {separation}')
    print(f'Nonisomorphic trees: {trees}')
    print(f'(n,p) classes: {classes}; extremal isomorphism classes: {minimizers}')
    print(f'Nontrivial sharp stability examples: {sharp}')
    print('PASS: equality iff, isomorphism classes, stability, and near-minimizer corollaries')


if __name__ == '__main__':
    main()
