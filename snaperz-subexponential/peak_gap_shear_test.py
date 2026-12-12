"""Run with python -m unittest peak_gap_shear_test."""

from random import Random
from unittest import TestCase

from peak_gap_shear import Odd, alternating, shear_matrix


def multiply(a, b):
    return tuple(tuple(sum(u*v for u, v in zip(row, col))
                       for col in zip(*b)) for row in a)


class ShearTest(TestCase):
    def test_form(self):
        for r in range(3, 18, 2):
            c = alternating(r)
            for j in range(0, r, 2):
                b = shear_matrix(r, j)
                t = tuple(zip(*b))
                self.assertEqual(tuple(map(sum, t)), (1,)*r)
                self.assertEqual(multiply(multiply(b, c), t), c)

    def test_crossing(self):
        rng = Random(933)
        for s in (5, 7, 9):
            for d, q in [(4, 0), (7, 5), (15, 15), (31, 435)]:
                f = Odd(s, d, q)
                for _ in range(12):
                    t = rng.randrange((d+1)//2+1, d)
                    z = f.threshold-rng.randrange(1, 2*t-d)
                    h = rng.choice((f.high, 10**80))
                    x = tuple(h+rng.randrange(800) for _ in range(s-3))
                    x += (z, t, h+rng.randrange(800))
                    result = f.crossing(x)
                    ref = f.first(x)
                    self.assertEqual(result.target, ref.target)
                    self.assertEqual(result.updates, ref.weights[1])

    def test_guard_and_tie(self):
        f = Odd(5, 7, 5)
        h = f.high
        # The equality of the two minima is broken in favor of donor 2.
        x = (2*h, h+3, f.threshold-4, 6, h)
        self.assertEqual(f.crossing(x).donor, 2)
        y = (2*h, h+3, f.threshold-5, 6, h)
        self.assertFalse(f.simultaneous(y))
        self.assertLessEqual(f.first(y).weights[1], 13)
