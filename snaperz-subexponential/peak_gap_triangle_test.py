"""Run with python -m unittest peak_gap_triangle_test."""

from collections import Counter
from unittest import TestCase

from facilitated_sweep import gaps
from peak_gap_cap import bounded_step
from peak_gap_portal_test import orbit
from peak_gap_triangle import flank, least_bound, triangle_lap, witness
from snaperz import states, sweep


class TriangleTest(TestCase):
    def test_histograms(self):
        for n in range(5, 28):
            rows = list(orbit(n, n))
            bound = least_bound(n)
            actual = Counter()
            predicted = Counter()
            for x in rows:
                g = gaps(x)
                for i, size in enumerate(g[:-1], 1):
                    if size > bound:
                        actual[i, size] += 1
                i = x[0]
                if i < n and g[i-1] > bound:
                    j = g[i-1]
                    for s in range(bound+1-j, j-bound):
                        predicted[i, j-abs(s)] += 1
            self.assertEqual(predicted, actual)

    def test_caps(self):
        for n in range(5, 28):
            rows = list(orbit(n, n))
            for i in (n-1, n-2):
                size = max(gaps(x)[i-1] for x in rows)
                for bound in range(least_bound(n), i):
                    r = triangle_lap(n, i, bound)
                    self.assertEqual((r.period, r.terminal),
                                     (len(rows), sum(x[-1] for x in rows)))
                    self.assertEqual(r.site, size if size > bound else 0)
                    if r.site:
                        self.assertIn(flank(n, i, r.site, r.tail, 0), rows)
                    if i == n-1:
                        self.assertEqual(len(rows)-r.capped_period,
                                         int(size > bound))
                        self.assertEqual(r.terminal-r.capped_terminal,
                                         int(size == i))

    def test_flanks(self):
        for r in range(1, 7):
            for v in states(r):
                i = j = 33-r
                for d in (1, 2, 4, 8, j-16):
                    bound = j-d
                    x = flank(33, i, j, v, -d)
                    self.assertEqual(witness(x, i, bound), (j, v))
                    for s in range(2*d-1):
                        if s:
                            self.assertIsNone(witness(x, i, bound))
                        x = bounded_step(x, i, bound)
                    goal = flank(33, i, j, v, d)
                    self.assertEqual(x[:j], goal[:j])
                    self.assertEqual(sweep(x[j:]), goal[j:])

    def test_examples(self):
        r = triangle_lap(14, 12, 9)
        self.assertEqual((r.period, r.capped_period, r.hits), (198, 356, 2))
        r = triangle_lap(32, 30, 23)
        self.assertEqual((r.period, r.site), (6590, 29))
