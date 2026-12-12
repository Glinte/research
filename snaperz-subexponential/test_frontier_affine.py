from itertools import product
import unittest

from frontier_affine import BranchFailure, Guards, Linear, Refine, flat_path, linear_row
from snaperz import sweep


def ordinary_q(state):
    x = state
    elapsed = visits = returns = 0
    while True:
        visits += int(x[-1] == 1)
        elapsed += 1
        x = sweep(x)
        returns += int(x[0] == 1)
        if x[0] == x[1] == x[3] == x[6] == 1 and x[2] > 0:
            return x[1:], (elapsed, visits, returns)


class AffineTests(unittest.TestCase):
    def test_strip(self):
        guards = Guards()
        self.assertIsNone(guards.small(Linear(6, -7, -2), 2))
        q = guards.repetitions()
        self.assertEqual(q, Linear(3, -4))
        self.assertEqual(guards.threshold(q), 2)
        with self.assertRaises(BranchFailure):
            guards.threshold(q+1)
        with self.assertRaises(BranchFailure):
            guards.small(Linear(0, 1, 1), 2)
        guards.small(Linear(1, 0, -3), 1)
        with self.assertRaises(Refine):
            guards.repetitions()

    def test_head(self):
        for r in range(2, 6):
            for tail in product(range(3), repeat=r-1):
                for head in range(2*r+1):
                    z = (head,) + tail
                    g = Guards()
                    end, v = g.step(linear_row(*z))
                    self.assertEqual(g.threshold(), 0)
                    x = (1,) + z
                    ones = 0
                    for _ in range(head+1):
                        ones += int(x[-1] == 1)
                        x = sweep(x)
                    self.assertEqual(end, linear_row(*x[1:]))
                    self.assertEqual(v, ones)
                    self.assertEqual(x[0], 1)

    def test_flat(self):
        path = flat_path(linear_row(1, 2, 1, Linear(132, 31), 0, 1))
        self.assertEqual(path.lower, 1)
        for t in (1, 2):
            self.assertEqual(path.evaluate(t), ordinary_q((1, 1, 2, 1, 132*t+31, 0, 1)))
        with self.assertRaises(ValueError):
            path.evaluate(0)
