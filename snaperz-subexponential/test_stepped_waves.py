import unittest

from ring_dynamics import ring_inverse
from stepped_waves import count, expand, line, profile, readout, sample, temporal_period, translate


def compositions(n, m):
    if n == 1:
        yield (m,)
    else:
        for i in range(m + 1):
            for tail in compositions(n - 1, m - i):
                yield (i,) + tail


def right(x, k):
    k %= len(x)
    return x[-k:] + x[:-k]


def literal(x, p):
    for _ in range(p):
        x = ring_inverse(x)
    return x


class WaveTests(unittest.TestCase):
    def test_orders(self):
        for r in range(2, 15):
            for p in range(1, r):
                t, order = line(r, p)
                t = list(t)
                for i in order:
                    self.assertEqual(t[i - 1] - p * (i == 0), t[i])
                    self.assertEqual(t[(i + 1) % r] + p * (i == r - 1), t[i] + 1)
                    t[i] += 1

    def test_forward(self):
        for r in range(2, 6):
            for p in range(1, r):
                size = 0
                for c in compositions(r, r):
                    y = expand(c, p)
                    self.assertNotEqual(max(y), 1)
                    self.assertEqual(literal(y, p), right(y, r))
                    self.assertEqual(c, sample(y, r, p))
                    d = temporal_period(c, p)
                    self.assertEqual(len(y), r * d)
                    self.assertEqual(literal(y, d), y)
                    for a in range(1, d):
                        if not d % a:
                            self.assertNotEqual(literal(y, a), y)
                    self.assertEqual(sample(ring_inverse(y), r, p),
                                     readout(translate(profile(c), line(r, p)[1])))
                    size += 1
                self.assertEqual(size, count(r, p))

    def test_inverse(self):
        for width in range(2, 7):
            for x in compositions(width, width):
                if max(x) == 1:
                    continue
                for r in range(2, 8):
                    y = x
                    for p in range(1, r):
                        y = ring_inverse(y)
                        if y == right(x, r):
                            z = expand(sample(x, r, p), p)
                            self.assertEqual(x * len(z), z * len(x))

    def test_invalid(self):
        for r, p in ((2, 2), (1, 0), (1, 2)):
            with self.assertRaises(ValueError):
                count(r, p)
        with self.assertRaises(ValueError):
            sample((1, 1), 2, 1)
        with self.assertRaises(ValueError):
            expand((2, 2), 1)


if __name__ == '__main__':
    unittest.main()
