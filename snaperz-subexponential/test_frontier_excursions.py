from itertools import product
import unittest

from frontier_affine import linear_row
from frontier_excursions import BLOCKS, CodeGuards, count, source
from frontier_rotation import _visits, decode, step
from snaperz import sweep


class ExcursionTests(unittest.TestCase):
    def test_code_step(self):
        for r in range(2, 6):
            for w in product(range(4), repeat=r):
                g = CodeGuards()
                y, visits = g.code_step(linear_row(*w))
                self.assertEqual(g.threshold(), 0)
                self.assertEqual(y, linear_row(*step(w)))
                self.assertEqual(visits, _visits(w))

    def test_ordinary_laps(self):
        for m, r in BLOCKS:
            for t in (0, 3, 5, 6):
                a = 4*t+r
                if a < 2:
                    continue
                x = root = (1,) + decode(source(m, a))
                visits = elapsed = returns = 0
                while True:
                    visits += int(x[-1] == 1)
                    x = sweep(x)
                    elapsed += 1
                    returns += int(x[0] == 1)
                    if x == root:
                        break
                result = count(m, a)
                self.assertEqual((elapsed, visits, returns),
                                 (result.period, result.terminal_ones, result.section_returns))

    def test_large(self):
        t = 10**120
        self.assertEqual(count(4, 4*t+1).period, 1376*t*t+216*t-1650)
        self.assertEqual(count(6, 4*t+2).period, 288*t*t-464)
        for args in ((4, 1), (6, 4*t+1), (8, 24), (4.0, 2)):
            with self.assertRaises(ValueError):
                count(*args)
