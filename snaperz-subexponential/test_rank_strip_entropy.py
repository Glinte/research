import unittest

from arithmetic_return_family import inverse_sweep
from rank_strip_entropy import advance, collisions, isolated_units, restore
from snaperz import states


def excess(row):
    return tuple(max(x - 1, 0) for x in row)


def distance(x, y):
    return sum(a != b for a, b in zip(x, y, strict=True))


class StripEntropy(unittest.TestCase):
    def test_recurrence(self):
        for n in range(1, 10):
            for x in states(n):
                y = inverse_sweep(x)
                self.assertEqual(advance(excess(x), collisions(x)), excess(y))

    def test_decoder(self):
        for n in range(2, 9):
            for x in states(n):
                past = []
                for _ in range(2*n - 3):
                    past.append(collisions(x))
                    x = inverse_sweep(x)
                decoded = restore(n, past, collisions(x), isolated_units(x))
                self.assertEqual(decoded, x)

    def test_ramp(self):
        for n in range(2, 48):
            x = (2,) + (1,) * (n - 2) + (0,)
            estimate = (0,) * n
            for _ in range(2*n - 4):
                estimate = advance(estimate, collisions(x))
                x = inverse_sweep(x)
            self.assertNotEqual(estimate, excess(x))
            self.assertEqual(advance(estimate, collisions(x)), excess(inverse_sweep(x)))

    def test_mismatch_bound(self):
        for n in range(2, 7):
            words = []
            for x in states(n):
                bits = 0
                for _ in range(2*n - 3):
                    bits = (bits << n) | collisions(x)
                    x = inverse_sweep(x)
                words.append((x, (bits << n) | collisions(x), isolated_units(x)))
            for i, (x, a, u) in enumerate(words):
                for y, b, v in words[:i]:
                    self.assertLessEqual(distance(x, y),
                                         2*(a ^ b).bit_count() + (u ^ v).bit_count())

    def test_long_empty_regions(self):
        # Two independent Catalan rows and a distant isolated singleton.
        for n in range(2, 8):
            for y in states(n):
                x = (2, 0) + (0,) * 12 + y + (0,) * 12 + (1,)
                past = []
                for _ in range(2*sum(x)):
                    past.append(collisions(x))
                    x = inverse_sweep(x)
                self.assertEqual(restore(len(x), past, collisions(x), isolated_units(x)), x)

    def test_even_packed(self):
        for n in range(2, 22, 2):
            root = (n,) + (0,) * (n - 1)
            x = root
            while True:
                self.assertFalse(isolated_units(x))
                x = inverse_sweep(x)
                if x == root:
                    break
