"""Hand-built carbon ligand comparisons independent of Java."""

from unittest import TestCase, main
from pubchem_third import extend


class Third(TestCase):
    def setUp(self):
        # C(F)(H)(CH(OH)CF3)(CH(OCH3)CH3)
        self.z = [6, 9, 1, 6, 6]
        self.graph = [[(i, 1, 0) for i in range(1, 5)]] + [[(0, 1, 0)] for _ in range(4)]
        self.priority = {1: (9, ()), 2: (1, ()), 3: (6, (8, 6, 1)), 4: (6, (8, 6, 1))}
        self.add(3, 1)
        self.oxygen = self.add(3, 8)
        self.left = self.add(self.oxygen, 1)
        carbon = self.add(3, 6)
        self.f = [self.add(carbon, 9) for _ in range(3)]
        carbon = self.add(4, 6)
        self.h = [self.add(carbon, 1) for _ in range(3)]
        self.right = self.add(self.add(4, 8), 6)
        self.add(4, 1)

    def add(self, parent, z):
        index = len(self.z)
        self.z.append(z)
        self.graph[parent].append((index, 1, 0))
        self.graph.append([(parent, 1, 0)])
        return index

    def rank(self):
        return extend(0, self.z, self.graph, self.priority)

    def test_keep_children_by_parent(self):
        # The carbon on oxygen outranks the hydrogen on oxygen before
        # fluorines on the lower-priority carbon can contribute.
        self.assertEqual(self.rank(), ("third", [1, 4, 3, 2]))
        for row in self.graph:
            row.reverse()
        self.assertEqual(self.rank(), ("third", [1, 4, 3, 2]))

    def test_next_parent(self):
        self.z[self.right] = 1
        self.assertEqual(self.rank(), ("third", [1, 3, 4, 2]))
        for i in self.f:
            self.z[i] = 1
        self.assertEqual(self.rank(), ("still_tied", None))

    def test_shared_vertex(self):
        self.graph[self.oxygen][-1] = (self.right, 1, 0)
        self.assertEqual(self.rank(), ("arm_scope", None))

    def test_multiple(self):
        self.graph[self.oxygen][-1] = (self.left, 2, 0)
        self.assertEqual(self.rank(), ("arm_scope", None))

    def test_shallow(self):
        self.priority[4] = (6, (8, 6, 6))
        self.assertEqual(self.rank(), ("shallow", None))


if __name__ == "__main__":
    main()
