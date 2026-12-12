from itertools import product
from random import Random
import unittest

from binary_mass_retiming import injection_power
from frontier_retention import triangle, untriangle
from frontier_rotation import carry, classify, count, decode, encode, period_bound, step
from snaperz import sweep


def literal(x):
    y = x
    period = visits = 0
    while True:
        visits += int(y[-1] == 1)
        period += 1
        y = sweep(y)
        if y == x:
            return period, visits


def conjugate(b, k):
    y = triangle(b)
    for _ in range(k):
        y = sweep(y)
    return untriangle(y)


class FrontierRotationTests(unittest.TestCase):
    def test_return_coordinates(self):
        for r in range(2, 7):
            for w in product(range(4), repeat=r):
                z = decode(w)
                self.assertEqual(encode(z), w)
                literal_step = injection_power((0,)+sweep(z[1:]), z[0])
                u = step(w)
                self.assertEqual(decode(u), literal_step)
                if 0 in w and w.index(0) >= 2:
                    self.assertEqual(u.index(0), w.index(0))
                elif all(w):
                    self.assertEqual(u, w[1:] + w[:1])
                elif w[0] and not w[1]:
                    self.assertEqual(u[0], 0)

    def test_collision_rules(self):
        for k in range(5):
            for v in product(range(3), repeat=k):
                self.assertEqual(carry(0, v), (0,) + conjugate(v, 2))
                self.assertEqual(carry(1, (0,) + v), (1, 0) + conjugate(v, 3))
                for a in (2, 3, 10**80):
                    self.assertEqual(carry(a, (0, 0) + v),
                                     (2, 0) + conjugate(carry(a-2, v), 2))
                    self.assertEqual(carry(a, (2,) + v), (2,) + carry(a, v))

    def test_small_shells(self):
        for n in range(1, 7):
            for x in product(range(3), repeat=n):
                p, v = literal(x)
                self.assertLessEqual(p, period_bound(n, sum(x)))
                result = count(x)
                if result is not None:
                    self.assertEqual((result.period, result.terminal_ones), (p, v))

    def test_one_zero(self):
        rng = Random(213)
        seen = set()
        for r in range(3, 20):
            for i in range(r):
                values = [rng.randrange(3, 12) for _ in range(r)]
                values[i] = 0
                w = tuple(values)
                if 2 <= i < r-1:
                    w = w[:i+1] + (1,) + w[i+2:]
                rotation = classify(w)
                self.assertIsNotNone(rotation)
                seen.add(rotation.family)
                x = (1,) + decode(w)
                result = count(x)
                self.assertEqual((result.period, result.terminal_ones), literal(x))
        self.assertEqual(seen, {"front", "terminal", "interior"})

    def test_width_independent_controls(self):
        h = 10**200
        for r in (3, 8, 24):
            for w in ((1,)*r, (1,)*(r-1)+(0,), (0,)+(h,)*(r-1),
                      (h, 0)+(h,)*(r-2), (h, 3, 0)+(h,)*(r-3)):
                x = (1,) + decode(w)
                result = count(x)
                self.assertIsNotNone(result)
                y = w
                t = 0
                for j in range(result.section_returns):
                    if j:
                        self.assertNotEqual(y, w)
                    t += y[0]+2
                    y = step(y)
                self.assertEqual(t, result.period)
                self.assertEqual(y, w)
            self.assertEqual(count((1,) + decode((1,)*r)).period, 3)
        self.assertIsNone(count((8,) + (0,)*7))
