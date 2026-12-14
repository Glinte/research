import unittest

from arithmetic_return_family import inverse_sweep
from rank_strip_entropy import advance, collisions, isolated_units, restore
from snaperz import states, sweep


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

    def test_isolated_square_readings(self):
        examples = (
            ("60002000200110", "41102000200110", 16, 1, 0, (48, 52)),
            ("40202020000110", "80200000000110", 16, 5, 1, (51, 55)),
            ("20402000000110", "21131000000110", 24, 1, 0, (39, 46)),
            ("60002001102020", "21131001102020", 24, 1, 0, (86, 88)),
        )
        for first, second, period, edge, tick, bounds in examples:
            words = []
            for digits in (first, second):
                row = x = tuple(map(int, digits))
                masks = []
                for _ in range(period):
                    self.assertFalse(isolated_units(x))
                    masks.append(collisions(x))
                    x = sweep(x)
                self.assertEqual(row, x)
                words.append(masks)
            a, b = words
            self.assertTrue((a[tick] ^ b[tick]) >> edge & 1)
            distances = [(u ^ v).bit_count() for u, v in zip(a, b, strict=True)]
            lengths = [sum(distances[(s + t) % period] for t in range(2*sum(row) + 1))
                       for s in range(period)]
            self.assertEqual((min(lengths), max(lengths)), bounds)
