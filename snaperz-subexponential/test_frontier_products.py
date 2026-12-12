from math import lcm
import unittest

from frontier_balanced import Balanced, quadratic
from frontier_products import long_silent, product_of, progression
from snaperz import sweep


class ProductTests(unittest.TestCase):
    def test_progression(self):
        for r in (1, 23, 100, 210, 499, 700):
            pairs = list(progression(r))
            first = pairs[0][0]
            self.assertEqual(first % 54, 53)
            j = r//100
            self.assertEqual(len(pairs), 2*r-13*j+84*j*j)
            for i, (p, x) in enumerate(pairs):
                self.assertEqual(p, first+54*i)
                self.assertEqual(p, quadratic(x.q, *x.multiplicities))
            y = long_silent(r)
            self.assertEqual(y.period, lcm(*(p for p, _ in pairs)))
            self.assertGreater(y.period, 1 << len(pairs))

    def test_ordinary(self):
        a, b = Balanced(5, (1, 1)), Balanced(7, (2, 1))
        y = product_of((x.count().period, x) for x in (a, a, b))
        self.assertEqual(y.blocks, (a, b))
        self.assertEqual(y.width, a.width+b.width)
        z = y.state()
        self.assertEqual(sum(z), y.width)
        h = 0
        for _ in range(321):
            z = sweep(z)
            h += int(z[0] == 1)
        self.assertEqual(y.at(321).endpoint, z)
        self.assertEqual(y.at(321).head_one_returns, h)
        self.assertEqual(y.at(321+10**90*y.period).endpoint, z)
