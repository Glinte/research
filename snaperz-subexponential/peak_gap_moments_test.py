"""Check the two fixed-window suffix factorizations by direct sweeps."""

from collections import Counter
from math import comb
from unittest import TestCase

from mass_kernel_launch import tables
from rank_cover import step
from snaperz import states


def observe(x, steps):
    """Return the rightmost uncontacted cut's suffix and relative motion."""
    missing = set(range(1, len(x)))
    initial = x
    motion = []
    for _ in range(steps):
        motion.append(x[-1] - initial[-1])
        missing = {i for i in missing if x[i] - x[i-1] > 1}
        x = step(x)
    c = max(missing, default=0)
    return tuple(p - initial[c] for p in initial[c:]), tuple(motion)


class MomentTest(TestCase):
    @classmethod
    def setUpClass(cls):
        cls.basin = list(tables(8))
        cls.catalan = [
            [tuple(i for i, a in enumerate(row) for _ in range(a))
             for row in states(n)] for n in range(1, 9)
        ]

    def test_terminal_slack(self):
        for n, rows in enumerate(self.catalan, 1):
            self.assertEqual(Counter(n-1-x[-1] for x in rows),
                             {d: comb(2*n-2-d, n-1) - comb(2*n-2-d, n)
                              for d in range(n)})

    def test_suffix_and_motion(self):
        for horizon in (1, 2, 3, 5, 9, 20):
            for domain in (self.basin, self.catalan):
                h = [1]
                for n, rows in enumerate(domain, 1):
                    observed = Counter()
                    count = 0
                    for x in rows:
                        y, motion = observe(x, horizon)
                        observed[y, motion] += 1
                        top = n-1 if domain is self.catalan else rows[x].top
                        count += top - x[-1] - max(motion)
                    expected = Counter()
                    for r, atlas in enumerate(self.basin[:n], 1):
                        for y, info in atlas.items():
                            if info.end < horizon:
                                expected[y, observe(y, horizon)[1]] += h[n-r]
                                self.assertTrue(all(b-a <= horizon for a, b in zip(y, y[1:])))
                    self.assertEqual(observed, expected)
                    h.append(count)
