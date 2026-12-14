"""Replay each useful pair of interval words in the four-word lemma."""

from itertools import combinations
from unittest import TestCase

from test_rank_block_mass import lap


def intervals(a, b, w):
    # In order A, B, C, D. Coordinates are relative to the first cut.
    return (0, b), (a, w), (0, w), (a, b)


def replay(n, start, x, first, second):
    # The union may be smaller than the full four-cut window.
    lo = min(first[0], second[0])
    hi = max(first[1], second[1])
    flux = {}
    for j in range(lo+1, hi):
        if (j+start) % n:
            flux[j] = x[j-1]*(x[j] == 0) - (x[j-1] > 0)
        else:
            flux[j] = 0

    # A nested pair first recovers the flux at the shared boundary.
    for _ in range(2):
        for l, r, change in (first, second):
            if l in flux:
                flux[r] = flux[l] - change
            elif r in flux:
                flux[l] = flux[r] + change
    return lo, hi, tuple(x[j] + flux[j] - flux[j+1] for j in range(lo, hi))


class BlockShiftsTests(TestCase):
    def test_all_pairs(self):
        for n in range(4, 12):
            rows = lap(n)
            for t, row in enumerate(rows):
                after = rows[(t+1) % len(rows)]
                for start in range(n):
                    x = row[start:] + row[:start]
                    y = after[start:] + after[:start]
                    changes = [0]
                    for old, new in zip(x, y, strict=True):
                        changes.append(changes[-1] + new - old)
                    for a, b, width in combinations(range(1, n), 3):
                        readings = [(l, r, changes[r]-changes[l])
                                    for l, r in intervals(a, b, width)]
                        for i, j in combinations(range(4), 2):
                            if (i, j) == (2, 3):
                                continue
                            lo, hi, result = replay(n, start, x, readings[i], readings[j])
                            self.assertLessEqual(lo, a)
                            self.assertGreaterEqual(hi, b)
                            self.assertEqual(result, y[lo:hi])
