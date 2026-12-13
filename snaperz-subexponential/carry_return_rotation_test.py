"""Binary rotation powers, gap factorization and level recurrence."""

import unittest
from itertools import combinations_with_replacement

from carry_return_rotation import count, literal, rotate, split_tick, tick
from carry_return_values import openings, tick as scan
from snaperz import states


class RotationTests(unittest.TestCase):
    def test_powers(self):
        for k in range(7):
            for m in range(7):
                for heights in combinations_with_replacement(range(m+1), k):
                    start = heights[::-1]
                    h = start
                    for j in range(k+m):
                        self.assertEqual(rotate(start, m, j), h)
                        out = [m]
                        for a, b in zip(h, h[1:]+(0,)):
                            out.append(a-1 if a > b else out[-1])
                        h = tuple(out[1:])
                    self.assertEqual(h, start)

    def test_factors(self):
        for n in range(1, 9):
            words = {openings(x) for x in states(n)}
            for m in range(n+1):
                images = set()
                for word in words:
                    image = tick(word, m)
                    self.assertEqual(image, split_tick(word, m))
                    if m == n:
                        self.assertEqual(image, scan(word, n))
                    images.add(image)
                self.assertEqual(images, words)

    def test_counter(self):
        for n in range(1, 13):
            for m in range(n+1):
                p, v = count(n, m)
                self.assertEqual((p, v), literal(n, m))
                if m < n and n > 1:
                    self.assertEqual(v, count(n-1, m)[0])
        self.assertEqual(count(1000, 0), (3*2**998-1, 3*2**997-1))


if __name__ == "__main__":
    unittest.main()
