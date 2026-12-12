import unittest

from cut_time_freeze import evolve
from cut_time_layout import PATTERNS, Family, best, windows
from snaperz import sweep


def support(x, y):
    return {i for i, (a, b) in enumerate(zip(x, y, strict=True)) if a != b}


class LayoutTests(unittest.TestCase):
    def test_source_table(self):
        for p in PATTERNS:
            code = p.code
            g = len(code.rows)
            zero = [0] * (3 * g)
            one = list(zero)
            one[g : g + p.bits] = [1] * p.bits
            x, y = [evolve(code.encode(bits), p.phase) for bits in (zero, one)]
            self.assertEqual(support(x, y), {code.width + c for c in p.sites})

    def test_locations(self):
        left, right, n = windows(128, 3072)
        for p in PATTERNS:
            d = p.code.pitch
            for i in [left[0], left[-1]]:
                for j in [right[0], right[-1]]:
                    for e in range(p.modulus):
                        if (j + e - i + p.sites[0]) % d:
                            with self.assertRaises(ValueError):
                                p.locate(i, j + e)
                            continue
                        family, h = p.locate(i, j + e)
                        self.assertEqual(family.source(h)[0], i)
                        self.assertEqual(family.target(h)[0], j + e)
                        self.assertLessEqual(family.phase, 87)
                        self.assertLess(family.boundary, n - 3073)
                        self.assertLess(p.code.steps * (len(p.code.rows) * h + 1), 3072)

    def test_finite_pairs(self):
        for p in PATTERNS:
            k = 280
            family = Family(p, 0, 900)
            x, y = family.witness(1800, k, {2: 0, 3: 0})
            u, v = family.witness(1800, k, {2: 1, 3: 1})
            self.assertEqual(support(x, u), set(family.source(2) + family.source(3)))
            self.assertEqual(support(y, v), set(family.target(2) + family.target(3)))
            self.assertEqual(x[-1], 1)
            self.assertEqual(y[-1], 0)
        for _ in range(k):
            self.assertEqual(v[-1], 0)
            v = sweep(v)
        self.assertEqual(u, v)

    def test_separation(self):
        left, right, _ = windows(384, 9216)
        for side, other in (
            (set(left[::2]), set(right[::2])),
            (set(left[::2]), {j for j in right if j // 3 % 2}),
            (set(left[::3]), {j for j in right if (j + 1 + j % 2) % 3 == left[0] % 3}),
        ):
            family, groups = best(left, right, side, other)
            self.assertGreater(len(groups), 0)
            self.assertEqual(len(set(groups)), len(groups))
            inside = family.source(groups[0])[0] in side
            for h in groups:
                for i in family.source(h):
                    self.assertIn(i, left)
                    self.assertEqual(i in side, inside)
                for j in family.target(h):
                    self.assertIn(j, right)
                    self.assertNotEqual(j in other, inside)
