"""Cross-check the bounded-occupancy certificate by ordinary native sweeps."""

from itertools import product
from unittest import TestCase

from local_history import inverse
from rank_native_cap import certificate, inverse_center, pair
from snaperz import sweep
from test_rank_native_wall import cycles, heights


class NativeCap(TestCase):
    def test_graph(self):
        self.assertEqual(certificate(4, 12, 9), (12, 44, [], 1948, 62, 126))
        self.assertEqual(certificate(), (41, 1257, [(449, 20628, 51)], 369809, 926, 2356))

    def test_open_prefix(self):
        self.assertEqual(certificate(4, 12, 9, open_depth=3), (126, 0))
        self.assertEqual(certificate(open_depth=10), (2356, 0))

    def test_update(self):
        for a, b, c in product(range(6), repeat=3):
            self.assertEqual(inverse_center(a, b, c), inverse((a, b, c))[1])

    def test_attainment(self):
        for text, period, cap in [("11310200", 12, 4),
                                  ("1131020013040033023102021100000000", 180, 5)]:
            x = tuple(map(int, text))
            self.assertEqual(sum(x), len(x))
            self.assertEqual(min(heights(x)), 0)
            y = x
            largest = 0
            for t in range(period):
                largest = max(largest, max(y))
                row = (0, *y, 0) if t % 2 else y
                self.assertTrue(all(pair(a, b) for a, b in zip(row[::2], row[1::2], strict=True)))
                if t:
                    self.assertNotEqual(y, x)
                y = sweep(y)
            self.assertEqual(y, x)
            self.assertEqual(largest, cap)

    def test_small(self):
        for n in range(2, 13, 2):
            for rows in cycles(n):
                for cap, trim, lag in [(4, 9, 12), (5, 107, 180)]:
                    bounded = [max(h) <= cap for h in rows]
                    if all(bounded):
                        self.assertEqual(lag % len(rows), 0)
                    else:
                        run = 0
                        for ok in bounded*2:
                            run = run+1 if ok else 0
                            self.assertLessEqual(run, 2*trim*n + lag)
