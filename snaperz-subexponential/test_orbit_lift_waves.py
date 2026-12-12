from itertools import product
import unittest

from critical_shift import encode, shift
from orbit_lift_waves import catalogue, reflect
from ring_dynamics import ring_inverse
from test_bulk_stationary import compositions


def advance(x, p):
    for _ in range(p):
        x = ring_inverse(x)
    return x


def primitive(x):
    return not any(x == shift(x, i) for i in range(1, len(x)))


class ReflectedWaves(unittest.TestCase):
    def assert_wave(self, x, p, r):
        self.assertEqual(len(x), sum(x))
        self.assertGreater(max(x), 1)
        self.assertEqual(advance(x, p), shift(x, -r))

    def test_reflection(self):
        for n in range(2, 7):
            for x in compositions(n, n):
                if not primitive(x):
                    continue
                z = x
                for p in range(1, 8):
                    z = ring_inverse(z)
                    for r in range(-n, n+1):
                        if z == shift(x, -r):
                            y, k, d = reflect(x, p, r)
                            self.assert_wave(y, k, d)
                            self.assertTrue(primitive(y))
                            self.assertEqual(reflect(y, k, d)[0], x)

    def test_arbitrary_height_code(self):
        x = encode((0, 1, 1, 0, 1, 1, 1, 0, 1, 0, 0))
        y, p, r = reflect(x, 11, 3)
        self.assertEqual((p, r), (8, -3))
        self.assert_wave(y, p, r)
        self.assertEqual(reflect(y, p, r)[0], x)
        # One-way time reversal intertwines temporal shifts.
        self.assertEqual(reflect(ring_inverse(x), 11, 3)[0],
                         advance(y, 19*11-1))

    def test_catalogue(self):
        pairs = [(p, r) for p, r in product(range(1, 7), range(-3, 5))
                 if r <= -p or 2*r >= p]
        for p, r in pairs:
            words = catalogue(p, r)
            self.assertEqual(len(words), len(set(words)))
            for x in words:
                self.assertTrue(primitive(x))
                self.assert_wave(x, p, r)
            for n in range(2, 7):
                brute = {x for x in compositions(n, n) if primitive(x)
                         and advance(x, p) == shift(x, -r)}
                self.assertEqual({x for x in words if len(x) == n}, brute)

    def test_endpoint_catalogues(self):
        for t, count in enumerate([3, 13, 39], 1):
            left = catalogue(t, -t)
            right = catalogue(2*t, t)
            self.assertEqual(len(left), count)
            self.assertEqual({reflect(x, t, -t)[0] for x in left}, set(right))
        self.assertEqual({len(x) for x in catalogue(3, -3)}, {3, 36})
        self.assertEqual({len(x) for x in catalogue(6, 3)}, {3, 18})

    def test_invalid(self):
        for p, r in ((0, 2), (3, 1), (3, -2), (5, 0), (False, -1)):
            with self.assertRaises(ValueError):
                catalogue(p, r)
        for x in ((1, 1), (2, 1), (2, 0), (2, 0, 1)):
            with self.assertRaises(ValueError):
                reflect(x, 1, 0)
