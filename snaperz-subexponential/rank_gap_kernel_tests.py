"""Reduced block contacts, candidate filters and the native exponential family."""

from itertools import islice
import unittest

from arithmetic_return_family import CANONICAL_FAMILIES, sweep_power
from carry_return_activation import piles, positions
from rank_cover import contacts
from rank_gap_kernel import candidates, cycle, guarded, marks, tables
from rank_gap_word import word
from snaperz import sweep


class KernelWordTests(unittest.TestCase):
    def test_sections(self):
        for r in (2, 4, 8, 16):
            q = CANONICAL_FAMILIES[r].q
            prefix = sweep_power((1,) * r, q)
            for w, table in enumerate(islice(tables(r), 5), 1):
                seen = set()
                for start in table:
                    if start in seen:
                        continue
                    blocks = list(cycle(table, start))
                    seen.update(b.row for b in blocks)
                    rows = []
                    x = prefix + piles(start)
                    for block in blocks:
                        union = 0
                        for _ in range(block.ticks):
                            x = sweep(x)
                            y = positions(x)
                            union |= contacts(y)
                            rows.append(y)
                        self.assertEqual(x, prefix + piles(block.row))
                        self.assertEqual(union, (block.mask << r) | ((2 << r) - 2))
                    sigma = len(set(word(rows * 2)[len(rows):]))
                    reduced = len({v for v, _ in marks(blocks)})
                    self.assertLessEqual(reduced, w * sigma)
                    largest = max(b.ticks for b in blocks)
                    self.assertLessEqual(sigma, (2 * (r + w - 1) + largest) * reduced)

    def test_packed_filter(self):
        for r in (2, 4, 8, 16):
            eligible = {(0,)}
            for w, table in enumerate(islice(tables(r), 9), 1):
                blocks = list(cycle(table, (0,) * w))
                for row, _ in marks(blocks):
                    if len(row) < w:
                        self.assertIn(row, eligible)
                seen = set()
                for start in table:
                    if start not in seen:
                        blocks = list(cycle(table, start))
                        seen.update(b.row for b in blocks)
                        eligible.update(candidates(blocks))

    def test_guard(self):
        for r in (2, 4, 8, 16):
            self.check_guard(r)

    def check_guard(self, r):
        family = CANONICAL_FAMILIES[r]
        prefix = sweep_power((1,) * r, family.q)
        length = family.constant + 2
        endpoints = set()
        for bits in [(0, 0), (0, 1), (1, 0), (1, 1)]:
            x = prefix + guarded(bits, extend=True, kernel=r)
            m = len(x) - 2
            self.assertEqual(sum(x), m + 2)
            for a, b in zip(x[1::2], x[2::2] + (0,), strict=True):
                self.assertTrue((not a and not b % 2) or (a % 2 and b % 2))
            initial = positions(x)[m - 1]
            union = 0
            for t in range(1, length + 1):
                x = sweep(x)
                y = positions(x)
                self.assertEqual(y[m - 1], initial + t)
                self.assertEqual(y[m], initial + length + 2)
                if t in (1, family.d + 1):
                    union |= contacts(y)
            self.assertEqual(union & ((1 << m) - 2), (1 << m) - 2)
            endpoints.add(y[:m])
            self.assertEqual(positions(sweep(x))[m - 1:m + 1], (initial + length + 1,) * 2)
        self.assertEqual(len(endpoints), 4)


if __name__ == "__main__":
    unittest.main()
