"""Verify the common interval on small reflected pairs of Catalan rows."""

import unittest

from carry_return_alignment import align, extension, full_period, idle_limits, max_width
from crossing_duality import retiming_word as reflect
from snaperz import states, sweep


def power(x, t):
    for _ in range(t):
        x = sweep(x)
    return x


def widths(u, steps):
    result = [len(u)]
    for _ in range(steps):
        if u:
            u = sweep(u)
            if u[-1]:
                u = u[:-1]
        result.append(len(u))
    return result


class AlignmentTests(unittest.TestCase):
    def test_reflected_pairs(self):
        kinds = set()
        for n in range(2, 8):
            for x in states(n):
                for i in range(1, n):
                    if sum(x[:i]) != i:
                        continue
                    for offset in range(i, 3*n):
                        y = reflect(power(x, offset))
                        if sum(y[:i]) != i:
                            continue
                        a = align(x, y, i, offset)
                        k, s, t, d = a.width, a.left, a.right, a.wait
                        kinds.add((k == 0, k == i, d == 0))
                        l = widths(x[:i], offset-i)
                        r = widths(y[:i], offset-i)
                        hits = [(j, offset-j-w, w) for j, w in enumerate(l)
                                if r[offset-j-w] == w]
                        self.assertEqual(hits, [(s+u, t+d-u, k) for u in range(d+1)])
                        z, w = power(x, s)[k:], power(y, t)[k:]
                        self.assertEqual(reflect(power(z, d)), w)
                        if k < i:
                            self.assertGreaterEqual(d, max(z[0], w[0])-1)
                            if len(z) >= 2:
                                self.assertGreater(d, 0)
                                if d <= z[0]+w[0]-2:
                                    self.assertEqual((d, d), (z[0]-1, w[0]-1))
        self.assertIn((False, False, False), kinds)

    def test_width(self):
        for i in range(1, 2000):
            k = max_width(i)
            r = i-k
            self.assertLessEqual(4*i, r*r+r+2)
            self.assertGreater(4*i, r*r-r+2)
        self.assertTrue(full_period(10**40, 85))
        self.assertFalse(full_period(10**40, 150))

    def test_idle_limits(self):
        bound, drop = idle_limits(10)
        self.assertEqual(bound, [0, 0, 1, 3, 5, 8, 12, 16, 21, 26, 32])
        self.assertEqual(drop, [0, 0, 1, 2, 4, 7, 11, 15, 20, 25, 31])
        for j in range(1, 11):
            self.assertLess(bound[j], 25+j-1)
        self.assertEqual(extension(), (0, 53, 0))
        self.assertTrue(full_period(53, 28))
        self.assertTrue(full_period(52, 51))


if __name__ == "__main__":
    unittest.main()
