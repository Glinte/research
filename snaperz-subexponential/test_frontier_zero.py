from itertools import product
import unittest

from frontier_rotation import step as ordinary_step
from frontier_zero import aligned, lifted, physical, step
from snaperz import sweep


class ZeroTests(unittest.TestCase):
    def test_return_and_contact(self):
        for r in (2, 3):
            for w in product(range(4), repeat=5):
                if r == 2 and not min(w[:2]):
                    continue
                x = physical(w, r)
                elapsed = w[0]+2*r
                margin = []
                for i in range(elapsed):
                    margin.append(sum(x[:r+1])-r-1)
                    if i:
                        self.assertTrue(any(x[1:r+1]) or x[0] <= r)
                    x = sweep(x)
                self.assertEqual(x, physical(step(w, r), r))
                self.assertEqual(min(margin), min(w[:2])-(r == 2))

    def test_scan_transfer(self):
        for r in (2, 3):
            d = 2*r-2
            for a, h, p, q, e in product(range(1, 4), range(1, 4), range(2), range(2), range(3)):
                for tail in ((0,), (0, 2), (1, 3, 0), (3, 0, 1, 1)):
                    w = (a, h, d+1+p, d+1+q, 0, e)+tail
                    v = lifted(w, r)
                    self.assertEqual(ordinary_step(v), lifted(step(w, r), r))
                    x, y = aligned(w, r)
                    for _ in range(v[0]+2):
                        self.assertEqual(x[r+2:], y[3:])
                        for j in (r+3, r+4):
                            self.assertGreater(sum(x[:j]), j)
                        x, y = sweep(x), sweep(y)
