from itertools import product
from random import Random
import unittest

from arithmetic_return_family import inverse_sweep
from frontier_mass_jump import backward, forward, mixed_bound, wait_bound
from snaperz import sweep


def literal(x, t, step):
    visits = 0
    for _ in range(t):
        visits += int(x[-1] == 1)
        x = step(x)
    return x, visits


class FrontierMassJumpTests(unittest.TestCase):
    def assert_bound(self, x, jump, reverse=True):
        n = len(x)
        self.assertLessEqual(jump.prefix_sweeps, 2*sum(wait_bound(i) for i in range(1, n+1)))
        if reverse:
            self.assertLessEqual(jump.mixed_sweeps, mixed_bound(n))
            self.assertLessEqual(jump.positive_runs, n + n*(n-1)//2)
        else:
            self.assertLessEqual(jump.mixed_sweeps, n*(mixed_bound(n)+1))
            self.assertLessEqual(jump.positive_runs, mixed_bound(n)+1)

    def verify(self, x, t):
        b = backward(x, t)
        self.assertEqual((b.endpoint, b.visits), literal(x, t, inverse_sweep))
        self.assert_bound(x, b)
        f = forward(x, t)
        self.assertEqual((f.endpoint, f.visits), literal(x, t, sweep))
        self.assert_bound(x, f, False)

    def test_complete_small_boxes(self):
        for n in range(1, 6):
            for x in product(range(4), repeat=n):
                for t in range(sum(x)+1):
                    self.verify(x, t)

    def test_sparse_and_dense(self):
        rng = Random(113)
        for _ in range(400):
            n = rng.randrange(2, 15)
            x = tuple(rng.choice((0, 0, 0, 1, 2, 9, 100)) for _ in range(n))
            self.verify(x, sum(x))

    def test_silent_prefix(self):
        w = (9, 0, 7, 8, 8, 1, 6, 1, 1, 1, 0, 1, 0)
        h = 10**120
        for tail in ((), (h,), (h, 2), (h, 0, h)):
            x = w + tail
            t = sum(x)
            b = backward(x, t)
            self.assertEqual(b.silent_width, len(w))
            self.assertEqual(b.silent_period, 9)
            self.assertEqual(b.endpoint[:len(w)], literal(w, t % 9, inverse_sweep)[0])
            self.assertLess(b.prefix_sweeps + b.mixed_sweeps, 1000)
            a = forward(b.endpoint, t)
            self.assertEqual(a.endpoint, x)

    def test_huge_mass(self):
        h = 10**200
        for x in ((h,), (0, h), (1, h, 0), (1, 2, h, 3, 0),
                  (1, 1, 2, 3, 4*h, 2*h, h), (0, 1, h, 1, 0, 0, h, 0, 0, 0)):
            for t in (0, 3, h//3, h, sum(x)):
                b = backward(x, t)
                f = forward(b.endpoint, t)
                self.assertEqual(f.endpoint, x)
                self.assertEqual(f.visits + (x[-1] == 1), b.visits + (b.endpoint[-1] == 1))
                for jump in (b, f):
                    self.assert_bound(x, jump, jump is b)
                    self.assertLess(jump.mixed_sweeps + jump.prefix_sweeps, 10000)

    def test_guards(self):
        for fn in (forward, backward):
            for x, t in (((), 0), ((1,), -1), ((1, 5), 7), ((-1, 1), 0)):
                with self.assertRaises(ValueError):
                    fn(x, t)
