from itertools import product
import unittest

from critical_shift import shift
from orbit_lift_transfer import graph, height_cap, series
from orbit_lift_waves import catalogue
from ring_dynamics import ring_inverse
from ring_parking import parking
from test_bulk_stationary import compositions


class HeightTransfer(unittest.TestCase):
    def test_wave_counts_and_height(self):
        for p, r in product(range(1, 4), range(-3, 5)):
            if not r:
                continue
            bound = height_cap(p, r)
            counts = series(p, r)
            for n in range(1, 8):
                total = 0
                for x in compositions(n, n):
                    if max(x) == 1:
                        continue
                    y = x
                    for _ in range(p):
                        y = ring_inverse(y)
                    if y == shift(x, -r):
                        total += 1
                        self.assertLessEqual(max(parking(x)['odometer']), bound)
                self.assertEqual(counts.count(n), total)
                self.assertEqual(counts.count(n, 6), total % 6)

    def test_all_steep_widths(self):
        for p, r in ((1, -1), (2, -2), (3, -3), (2, 1), (4, 2), (4, 4)):
            counts = series(p, r)
            self.assertFalse(counts.branching)
            rows = catalogue(p, r)
            for n in list(range(1, 80))+[10**500+20]:
                expected = sum(n % len(x) == 0 for x in rows)
                self.assertEqual(counts.count(n, 37), expected % 37)

    def test_invalid(self):
        for p, r in ((1, 0), (0, 3), (-1, 3), (4, False)):
            with self.assertRaises(ValueError):
                graph(p, r)
        for n, modulus in ((0, 1), (1, 0), (True, 1), (1, False)):
            with self.assertRaises(ValueError):
                series(1, -1).count(n, modulus)
