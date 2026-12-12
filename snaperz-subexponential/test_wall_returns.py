import unittest

from fuss_sweep import words
from transposed_caps import opposite_inverse
from snaperz import reference_count
from wall_returns import count, double, lap, split, sweep, tie_return, touch


def materialize(w, wall):
    return tuple(w.count(j) for j in range(wall+1))


class WallTests(unittest.TestCase):
    def test_duplicates(self):
        for m in range(1, 8):
            for x in words(m, 2):
                for b in range(x[-1], 2*m+1):
                    y = sweep(double(x), b)
                    self.assertEqual(y, split(x, b))
                    self.assertEqual(sweep(y, b), double(sweep(x, b, 2)))
                    self.assertEqual(y == double(x), b == 0)

    def test_restricted_sweeps(self):
        for k, last in [(1, 8), (2, 6), (3, 5)]:
            for m in range(1, last+1):
                for b in range(k*m+1):
                    domain = {x for x in words(m, k) if x[-1] <= b}
                    self.assertEqual(domain, {sweep(x, b, k) for x in domain})
                    if k == 1:
                        for x in domain:
                            self.assertEqual(opposite_inverse(materialize(sweep(x, b), b)),
                                             materialize(x, b))

    def test_wall_return_and_tie(self):
        for m in range(1, 9):
            for x in words(m, 1):
                a = x[-1]
                y = sweep(x, a)
                t = 1
                while y[-1] != a:
                    y = sweep(y, a)
                    t += 1
                self.assertEqual(touch(x, a), (y, t))
                for b in range(a, m+1):
                    w = x+(a,)
                    y = sweep(w, b)
                    t, v = 1, int(a == b)
                    while y[-2] != y[-1]:
                        v += y[-1] == b
                        t += 1
                        y = sweep(y, b)
                    r = tie_return(x, b)
                    self.assertEqual((r.endpoint, r.steps, r.terminals), (y[:-1], t, v))

    def test_all_root_caps(self):
        for m in range(2, 14):
            for b in range(m):
                x = (0,)*m
                y = sweep(x, b)
                t, v = 1, int(b == 0)
                while y != x:
                    v += y[-1] == b
                    t += 1
                    y = sweep(y, b)
                self.assertEqual(lap(m, b), (t, v))

    def test_counts(self):
        for n in range(1, 35):
            self.assertEqual(count(n), reference_count(n))
        for n in (False, 0, -3):
            with self.assertRaises(ValueError):
                count(n)
