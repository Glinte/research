from math import lcm
import unittest

from periodic_tree import coefficients, graph, minima_word, polynomial, residue, split
from short_cycle_count import fixed_counts, period_three_fixed_count
from snaperz import states, sweep


def lap(x):
    y = sweep(x)
    orbit = [x]
    while y != x:
        orbit.append(y)
        y = sweep(y)
    return orbit


def multiply(x, y):
    return [sum(x[k] * y[i - k] for k in range(i + 1)) for i in range(len(x))]


class PeriodicTreeTests(unittest.TestCase):
    def test_splits(self):
        for n in range(10):
            seen = set()
            for x in states(n):
                if x in seen:
                    continue
                orbit = lap(x)
                seen.update(orbit)
                code = minima_word(orbit)
                self.assertEqual(len(code), n)
                self.assertEqual(sum(code), n)
                self.assertTrue(all(m >= 0 for m in code))
                for i, m in enumerate(code):
                    self.assertEqual(m == 0, not any(y[i] for y in orbit))
                queue = 1
                period = 1
                for block, degree in split(orbit):
                    self.assertGreater(queue, 0)
                    self.assertGreaterEqual(degree, 0)
                    queue += degree - 1
                    local = lap(block)
                    period = lcm(period, len(local))
                    self.assertTrue(all(y[-1] == 0 for y in local))
                    self.assertTrue(all(any(y[i] for y in local)
                                        for i in range(len(block) - 1)))
                self.assertEqual(queue, 0)
                self.assertEqual(period, len(orbit))

    def test_counts(self):
        for p in range(1, 10):
            self.assertEqual(coefficients(32, p), fixed_counts(32, p))

    def test_polynomial(self):
        for d in range(1, 8):
            size = 60
            counts = fixed_counts(size, d)
            powers = [[1] + [0] * size]
            result = [0] * (size + 1)
            for i, j, c in polynomial(d):
                while len(powers) <= j:
                    powers.append(multiply(powers[-1], counts))
                for k in range(i, size + 1):
                    result[k] += c * powers[j][k - i]
            self.assertFalse(any(result))

    def test_four(self):
        # F = 1+z+2z² + 4z^6 F² / (1-z²F).
        self.assertEqual(len(graph(4)), 8)
        f = fixed_counts(100, 4)
        g = [0] * 3 + f[3:]
        self.assertEqual(g, [a + b for a, b in zip(
            [0] * 2 + multiply(f, g)[:-2],
            [0] * 6 + [4 * x for x in multiply(f, f)[:-6]])])

    def test_residues(self):
        for d in range(1, 6):
            f = fixed_counts(60, d)
            for prime in (2, 3, 5, 7):
                self.assertEqual([residue(n, d, prime) for n in range(len(f))],
                                 [x % prime for x in f])
        self.assertEqual(residue(10000, 3, 7), period_three_fixed_count(10000) % 7)
        with self.assertRaises(ValueError):
            residue(10, 4, 9)


if __name__ == '__main__':
    unittest.main()
