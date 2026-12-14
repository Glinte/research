"""Finite certificates for rank-alignment-orbits.md."""

import unittest
from itertools import accumulate
from math import lcm

from defect_front import front
from frontier_divider import state
from snaperz import sweep
from test_rank_alignment_census import cut, least


BLOCK = (1, 5, 1, 3, 3, 1, 0, 4, 1, 3, 1, 3, 0, 2, 1, 1, 5, 1) + (0,)*18
PAD6 = (1, 1, 3, 1, 0, 0)
PAD8 = (1, 1, 1, 3, 1, 1, 0, 0)


def paths(rows):
    out = {i: [] for i in (22, 23, 24)}
    for x in rows:
        pos = [j for j, a in enumerate(x) for _ in range(a)]
        for i, path in out.items():
            path.append(pos[i-1])
    return out


class AlignmentOrbitTests(unittest.TestCase):
    def lap(self, x, period, cap, silent=False):
        self.assertEqual(len(x), sum(x))
        self.assertTrue(all(s >= i for i, s in enumerate(accumulate(x), 1)))
        self.assertEqual(x[0] % 2, 1)
        rows = []
        first = x
        for _ in range(period):
            self.assertIsNone(front(x))
            self.assertLessEqual(max(x), cap)
            if silent:
                self.assertEqual(x[-1], 0)
            rows.append(x)
            x = sweep(x)
        self.assertEqual(x, first)
        self.assertEqual(len(set(rows)), period)
        return rows

    def test_silent_words(self):
        rows = self.lap(BLOCK, 18, 7, silent=True)
        self.assertEqual(paths(rows)[23], [10, 10, 10, 10, 9, 9]*3)
        # One extra phase lets cut include the closing transition.
        _, flags = cut(paths(rows + rows[:2]), 23)
        self.assertEqual(flags, "B...A." "AAA.A." "..B.A.")
        self.lap(PAD6, 6, 4, silent=True)
        self.lap(PAD8, 8, 6, silent=True)

    def test_first_lap(self):
        for suffix, q in [(PAD6, 6), (PAD8, 8), (state(()), 56)]:
            p = lcm(18, q)
            rows = self.lap(BLOCK + suffix, p, 7)
            word, flags = cut(paths(rows + rows[:1]), 23)
            self.assertEqual(least(word, flags), (p//6-1)//2)


if __name__ == "__main__":
    unittest.main()
