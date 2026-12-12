import math
import unittest

from depth_layers import depths, state
from rank_group import certificate, cycles, gate, generators, scans, then
from snaperz import states, sweep


class RankGroupTests(unittest.TestCase):
    def test_scans(self):
        for n in range(2, 10):
            a, b = scans(n)
            xs = list(states(n))
            for i, x in enumerate(xs):
                self.assertEqual(xs[a[i]], sweep(x))
                y = sweep(state(gate(depths(x), 1)))
                self.assertEqual(depths(xs[b[i]]), gate(depths(y), 1))

    def test_last_depth_floor(self):
        for m in range(2, 9):
            counts = [depths(x)[-1] for x in states(m-1)]
            for floor in range(m):
                gs = generators(m, floor)
                count = sum(j >= floor for j in counts)
                reached = {0}
                todo = [0]
                while todo:
                    i = todo.pop()
                    for g in gs:
                        j = g[i]
                        if j not in reached:
                            reached.add(j)
                            todo.append(j)
                self.assertEqual(len(reached), len(gs[0]))
                for g in gs:
                    self.assertEqual(then(g, g), tuple(range(len(g))))
                    self.assertEqual(sum(a != b for a, b in enumerate(g)), 2*count)

    def test_small_prefix_groups(self):
        for n in range(3, 9):
            a, b = generators(n)[:2]
            order = math.lcm(*(len(c) for c in cycles(then(a, b))))
            self.assertEqual(order, 5 if n == 3 else 15)
        for floor in [0, 1]:
            a, b, _ = generators(4, floor)
            p = then(a, b)
            self.assertEqual([len(c) for c in cycles(then(then(p, p), then(then(p, p), p)))
                              if len(c) > 1], [3])

    def test_full_scan_certificates(self):
        for n, word, exponent in [
            (4, 'AABAB', 4),
            (5, 'AABB', 140),
            (6, 'AAABAABB', 121220),
            (7, 'AAAAABABB', 2380),
            (8, 'AAABABABB', 1951040),
            (9, 'AAAAABABABB', 48723920),
            (10, 'AAAABAABAABBABBAB', 3171290),
        ]:
            self.assertEqual(certificate(n, word), exponent)
