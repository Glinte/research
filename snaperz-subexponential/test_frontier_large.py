from fractions import Fraction
from math import gcd, lcm
import unittest

from frontier_large import Product, large_silent, ratio, statistics
from frontier_spaced import staircase_lap


class LargeTests(unittest.TestCase):
    def test_wronskian(self):
        for r in range(2, 14):
            for q in (2*r*r, 2*r*r+1, 3*r*r, 4*r*r-1):
                p = [1+i*(q-2*r+i-1) for i in range(r+1)]
                moment = sum(Fraction(1, a*b) for a, b in zip(p, p[1:]))
                lap = staircase_lap(r, q)
                self.assertEqual(lap.length, lap.idles*(Fraction(1, p[-1])+q*moment))
                shared = gcd(lap.length, lap.idles)
                for k in range(2, 2*r*r+1):
                    while shared % k == 0:
                        shared //= k
                self.assertEqual(shared, 1)

    def test_clocks(self):
        x = large_silent(2)
        self.assertEqual((x.q, x.width), (15, 2367846000))
        self.assertEqual(x.width, sum(b.width for b in x.blocks()))
        periods = tuple(x.periods())
        self.assertEqual(len(periods), x.q**3)
        self.assertEqual(periods, tuple(b.count().period for b in x.blocks()))
        self.assertEqual(x.period(), lcm(*periods))
        self.assertEqual(x.period().bit_length(), 93178)

    def test_slope_selection(self):
        r = 3
        x = large_silent(r)
        self.assertEqual(x, Product(r, 34))
        self.assertEqual(ratio(r, x.q), max(ratio(r, q) for q in range(18, 36)))
        scans, h = statistics(r, x.q)
        block = next(x.blocks())
        self.assertEqual(scans//gcd(scans, block.length*h), ratio(r, x.q))
        slopes = {Fraction(b, a) for a, b in (block.coefficients() for block in x.blocks())}
        self.assertGreater(len(slopes), x.q**3//2)

    def test_validation(self):
        for r in (1, -3, 5.0):
            with self.assertRaises(ValueError):
                large_silent(r)
