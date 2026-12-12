from itertools import product
import unittest

from frontier_carrier import count as carrier_count, tick
from frontier_rotation import step
from frontier_spaced import Spaced, long_example, staircase, staircase_lap
from test_frontier_boxes import ordinary


class SpacedTests(unittest.TestCase):
    def test_laps(self):
        for k in (2, 3, 5):
            for q in range(2, 6):
                for values in product(range(2), repeat=q+1):
                    c, x = values[0], values[1:]
                    source = Spaced(k, x, c)
                    w = source.code()
                    for _ in range(k+1):
                        w = step(w)
                    y = tick(values)
                    self.assertEqual(w, Spaced(k, y[1:], y[0]).code())
                    result = source.count()
                    self.assertEqual((result.period, result.terminal_ones, result.section_returns),
                                     ordinary(source.code()))
                    z = source.state()
                    self.assertEqual((sum(z), len(z)), (source.mass, source.width))
                    self.assertTrue(all(sum(z[:i]) >= i for i in range(len(z)+1)))

    def test_staircase(self):
        for r in range(1, 21):
            for q in (2*r+1, 2*r+2, 10*r):
                x = staircase(r, q, 5)
                self.assertEqual(carrier_count(0, x.boxes), staircase_lap(r, q))
        big = long_example(30)
        self.assertGreater(big.count().period, 2**200)
        self.assertEqual(big, long_example(30))

    def test_validation(self):
        for args in ((1, (0, 0)), (3, (0,)), (4, (-1, 0)), (5, (1, 0), 2)):
            with self.assertRaises(ValueError):
                Spaced(*args)
        with self.assertRaises(ValueError):
            staircase(4, 8, 2)
