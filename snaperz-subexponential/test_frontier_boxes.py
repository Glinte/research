from itertools import product
from random import Random
import unittest

from frontier_boxes import count, transition
from frontier_rotation import decode, step
from snaperz import sweep


def make_code(x, f):
    return tuple(a+2 for a in x[:-1]) + (0, x[-1], f)


def ordinary(w):
    x = root = (1,) + decode(w)
    visits = elapsed = returns = 0
    while True:
        visits += int(x[-1] == 1)
        x = sweep(x)
        elapsed += 1
        returns += int(x[0] == 1)
        if x == root:
            return elapsed, visits, returns


class BoxTests(unittest.TestCase):
    def test_queue(self):
        for x in product(range(7), repeat=3):
            for f in range(6):
                w = make_code(x, f)
                self.assertEqual(step(w), make_code(*transition(x, f)))
                c = count(w)
                self.assertEqual((c.period, c.terminal_ones, c.section_returns), ordinary(w))

    def test_longer(self):
        rng = Random(213)
        for q in range(4, 10):
            for _ in range(30):
                x = tuple(rng.randrange(5) for _ in range(q))
                w = make_code(x, rng.choice((0, 2)))
                c = count(w)
                self.assertEqual((c.period, c.terminal_ones, c.section_returns), ordinary(w))

    def test_large(self):
        a = 10**120
        x = (1, a, 1, a, 1, 2*a, 3, 3)
        w = make_code(x, 0)
        c = count(w)
        self.assertGreater(c.period, a*a)
        self.assertEqual(c, count(step(w)))
        for v in ((2, 0, 1, 2), (2, 1, 0, 1, 2), (2, 2, 1, 2, 2), (2, 2, 0, -1, 2)):
            with self.assertRaises(ValueError):
                count(v)
