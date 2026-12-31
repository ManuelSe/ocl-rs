"""Verify the graph classifier against independent labelled permutations."""

from itertools import combinations, permutations, product
import unittest

from grant_topology import Graph, matches, role


def simple(edges, n=4):
    return [[[0, "C", 0, 0] for _ in range(n)], edges]


def canonical(raw, mode):
    nodes, edges = raw
    variants = []
    for order in permutations(range(len(nodes))):
        pairs = []
        for i, j, w in edges:
            label = w if mode == "exact" else (1 if mode == "cycle" and w == 3 else 0)
            pairs.append((*sorted([order[i], order[j]]), label))
        by_node = []
        for i, atom in enumerate(nodes):
            weights = [] if mode == "topology" else sorted(w for a, b, w in edges if i in (a, b))
            by_node.append((order[i], atom, weights))
        variants.append((sorted(by_node), sorted(pairs)))
    return min(variants)


class TestGraph(unittest.TestCase):
    def test_all_simple_graphs(self):
        edges = list(combinations(range(4), 2))
        rows = [
            simple([(i, j, 1) for n, (i, j) in enumerate(edges) if mask >> n & 1])
            for mask in range(64)
        ]
        graphs = list(map(Graph, rows))
        canon = [canonical(row, "exact") for row in rows]
        for i, j in product(range(64), repeat=2):
            self.assertEqual(matches(graphs[i], graphs[j], "exact"), canon[i] == canon[j])

    def test_multibond(self):
        edges = [(0, 1), (1, 2), (2, 3), (3, 0)]
        rows = [
            simple([(i, j, w) for (i, j), w in zip(edges, order)])
            for order in product([1, 2, 3], repeat=4)
        ]
        for row in rows:
            for i, node in enumerate(row[0]):
                node[0] = i + 1
        graphs = list(map(Graph, rows))
        for mode in ["exact", "cycle", "topology"]:
            canon = [canonical(row, mode) for row in rows]
            for i, j in product(range(81), repeat=2):
                self.assertEqual(matches(graphs[i], graphs[j], mode), canon[i] == canon[j])

    def test_ambiguous(self):
        # The same degree list does not imply the same graph.
        cycle = simple([(i, (i + 1) % 6, 1) for i in range(6)], 6)
        triangles = simple([(i, 3 * (i // 3) + (i + 1) % 3, 1) for i in range(6)], 6)
        self.assertEqual(role([cycle], [triangles], True), "connectivity")
        for ordered in (True, False):
            self.assertEqual(role([cycle, cycle], [cycle, triangles], ordered), "connectivity")
        self.assertEqual(role([cycle, triangles], [triangles, cycle], True), "connectivity")
        self.assertEqual(role([cycle, triangles], [triangles, cycle], False), "exact")

    def test_tags(self):
        a = simple([(0, 1, 1)], 2)
        for k, value in enumerate((1, "N", 1, 13)):
            b = simple([(0, 1, 1)], 2)
            b[0][0][k] = value
            self.assertEqual(role([a], [b], True), "labels")
        self.assertEqual(role([a], [], True), "count")


if __name__ == "__main__":
    unittest.main()
