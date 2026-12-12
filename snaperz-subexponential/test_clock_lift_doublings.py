import unittest

from clock_lift_doublings import (
    _lift, _paths, certify, check_long, odd_components, shallow_prefix,
)
from local_score_obstruction import sector
from queue_cycles import step
from snaperz import states


class ClockLiftDoublingTests(unittest.TestCase):
    def test_shallow_signal(self):
        for n in range(2, 11, 2):
            for q in states(n):
                if sector(q) == 1:
                    a, b = (step(q, bit)[0] for bit in (0, 1))
                    self.assertEqual(shallow_prefix(q), a != b)
                    if a != b:
                        self.assertEqual(a, q.count(2) % 2)

    def test_small_graphs_without_refinement(self):
        for k in range(1, 7):
            table = {}
            graph = {}
            for l in range(1, 11):
                zero, one = (_paths(l, k, bit)[k] for bit in (0, 1))
                if zero and one:
                    table[l] = zero, one
                for a, x in zero.items():
                    for b, y in one.items():
                        graph.setdefault((a, b), []).append(((y, x), l))
            if table:
                self.assertEqual(_lift(k, table), odd_components(graph))
            else:
                self.assertFalse(graph)

    def test_odd_components(self):
        graph = {0: [(1, 4)], 1: [(0, 2), (2, 1)], 2: [(3, 5)],
                 3: [(4, 7)], 4: [(2, 2), (5, 6)]}
        self.assertEqual(odd_components(graph), {2: [(3, 5)], 3: [(4, 7)], 4: [(2, 2)]})

    def test_certificate(self):
        graph = certify()
        self.assertEqual(set(graph), set(range(2, 33, 2)))
        self.assertEqual({gap: g for gap, g in graph.items() if g},
                         {4: {(0, 2): [((0, 2), 1)]},
                          10: {(0, 24): [((0, 24), 2)]}})

    def test_validation(self):
        with self.assertRaises(ValueError):
            certify(0)
        with self.assertRaises(ValueError):
            check_long(1, 2)


if __name__ == "__main__":
    unittest.main()
