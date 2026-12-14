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
ERODIBLE = (3, 1, 0, 0, 1, 5, 3, 1, 0, 4, 1, 3, 3, 1, 0, 2, 0, 2) + (0,)*12


def paths(rows):
    out = {i: [] for i in range(1, len(rows[0])+1)}
    for x in rows:
        pos = [j for j, a in enumerate(x) for _ in range(a)]
        for i, path in out.items():
            path.append(pos[i-1])
    return out


def separated_at_five(seq, flags):
    """Keep shifts 1 to 5 and overestimate the rest by equal radius-30 words."""
    word = bytes(3*a + (b-a+1) for a, b in seq)
    n = len(word)
    parent = list(range(n))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for d in range(1, 6):
        r = 5*d
        for i in range(r, n-d-r):
            if word[i-r:i+r+1] == word[i+d-r:i+d+r+1]:
                parent[find(i)] = find(i+d)
    first = {}
    for i in range(30, n-30):
        j = first.setdefault(word[i-30:i+31], i)
        parent[find(i)] = find(j)
    blocked = {find(i) for i, c in enumerate(flags) if c == "A"}
    return all(find(i) not in blocked for i, c in enumerate(flags) if c == "B")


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

    def test_erodible(self):
        rows = self.lap(ERODIBLE, 6064, 16)
        pos = paths(rows + rows[:1])
        for rank, path in pos.items():
            self.assertEqual(max(path), rank-1)
        self.assertEqual(pos[23][:60], [12, 12, 12, 12, 11, 11]*10)
        word, flags = cut(pos, 23)
        self.assertEqual((flags[26], flags[32]), ("A", "B"))
        self.assertEqual(word[2:51], word[8:57])
        for rank in range(2, 30):
            self.assertTrue(separated_at_five(*cut(pos, rank)), rank)


if __name__ == "__main__":
    unittest.main()
