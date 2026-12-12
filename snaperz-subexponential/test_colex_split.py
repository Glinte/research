import unittest
from itertools import product

from colex_blocks import apply
from colex_carries import Carries
from colex_split import join, repeats, split_step, truncated, wall
from colex_sweep import increment
from snaperz import catalan_number, states


class SplitTests(unittest.TestCase):
    def test_truncation(self):
        for n in range(1, 17):
            for m in range(1, n+1):
                p, visits = Carries(n, range(1, m)).count()
                self.assertEqual(p, truncated(n, m))
                if n > m:
                    self.assertEqual(visits, truncated(n-1, m))
                if m >= 4 and m % 2 == 0:
                    self.assertFalse(wall(m, m)[1])
                    self.assertEqual(p, wall(m, m)[0]*catalan_number(n-m+1))

    def test_split(self):
        for m in range(3, 7):
            for left in (range(1, m), (), tuple(range(m-1, 2, -2))*3):
                for x, y in product(states(m), states(4)):
                    z = join(x, y)
                    actual = apply(increment(z), (*left, *range(m+1, len(z))))
                    if x == (2,)+(1,)*(m-3)+(0, 1) and y[0] > 1:
                        self.assertGreater(sum(actual[:m-1]), m)
                        continue
                    self.assertEqual(join(*split_step(x, y, left)), actual)

    def test_products(self):
        for m in (4, *range(6, 18)):
            for q in (1, 2, 3, 5):
                gates = [i for i in range(1, q*m) if i % m]
                self.assertEqual(repeats(m, q), Carries(m*q, gates).count())
        for m in (3, 5):
            with self.assertRaises(ValueError):
                repeats(m, 2)
