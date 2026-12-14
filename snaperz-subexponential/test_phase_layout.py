from itertools import accumulate, product
import unittest

from cut_time import retime
from local_history import inverse
from phase_layout import choose, packed, trial
from phase_trees import Result
from test_phase_trees import Table


def retimed(n, heights):
    x = root = (n,) + (0,)*(n-1)
    times = {}
    while True:
        y = retime(x, tuple(-h for h in heights))
        times[y] = len(times)
        x = inverse(x)
        if x == root:
            return times


class PhaseLayoutTests(unittest.TestCase):
    def tearDown(self):
        Table.rows.cache_clear()
        Table.optimum.cache_clear()

    def test_gate_orders(self):
        n = 5
        for bits in product(range(2), repeat=n-2):
            h = tuple(accumulate(bits, initial=0))
            excluded = {(i, i+1, a, b) for i in range(1, n-1)
                        for a in range(i) for b in (a, a+1) if b != h[i]}
            plan = choose(n, excluded)
            self.assertEqual(plan.cuts(), h)
            times = retimed(n, h)
            result = trial(plan, len(times))
            self.assertIsInstance(result, Result)
            self.assertEqual(result.period, len(times))
            self.assertEqual(result.visits, sum(x[-1] for x in times))
            for x, t in times.items():
                self.assertEqual(result.diagram.time(x), t)

    def test_exclusion(self):
        n = 8
        seen = {}
        for bits in product(range(2), repeat=n-2):
            h = (0,) + tuple(accumulate(bits, initial=0)) + (0,)
            q = Table(n, retimed(n, h[1:-1]))
            for i in range(n):
                for j in range(i+1, n+1):
                    widths = q.rows(i, j)
                    types = {frozenset((tail, t-min(values.values())) for tail, t in values.items())
                             for values in widths.values()}
                    key = i, j, h[i], h[j]
                    self.assertEqual(seen.setdefault(key, len(types)), len(types))

    def test_optimum(self):
        for n in range(1, 7):
            search = packed(n)
            best = min(Table(n, retimed(n, tuple(accumulate(bits, initial=0))[:n-1])).optimum(0, n)
                       for bits in product(range(2), repeat=max(n-2, 0)))
            self.assertEqual(search.result.diagram.width(), best)
            if n == 5:
                self.assertGreater(search.attempts, 1)


if __name__ == "__main__":
    unittest.main()
