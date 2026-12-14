import unittest
from itertools import product

from height_rows import back, branch, lifts, local, saturated, window
from mass_kernel_markers import (
    ambiguity, choices, lower, rank_saving, recover, rightmost,
)


class PairedMarkerTests(unittest.TestCase):
    def test_two_pair_ambiguity(self):
        first = ambiguity(1)
        second = ambiguity(2)
        self.assertEqual((len(first), len(second)), (14, 98))
        for w in first:
            opposite = tuple(1-v for v in w)
            self.assertNotIn(opposite, first)
            for bit in (0, 1):
                self.assertNotIn((bit,)+opposite[:-1], first | second)
        with self.assertRaises(ValueError):
            ambiguity(3)

    def check_crossings(self, rows, s):
        gap = len(rows)-1
        path = rightmost(rows, s)
        end = path[-1]
        self.assertEqual(end % 2, 1)
        k = gap-(end-s)//2
        # A true prefix ending at this phase is just enough to recover
        # every intervening height at s by right truncation.
        prefix = window(rows[-1], s, end-s+1)
        for i in reversed(range(gap)):
            prefix = local(prefix)
            self.assertGreaterEqual(len(prefix), path[i]-s+1)
            self.assertEqual(prefix[0], rows[i][s % len(rows[i])])
        steps = set()
        for r in range(gap//2-k):
            z = s+2*r+1
            if rows[0][z % len(rows[0])]:
                continue
            for i, a in enumerate(rows[1:], 1):
                z += a[z % len(a)]
                self.assertEqual(a[z % len(a)], 0)
                if path[i] > z:
                    self.assertEqual(i % 2, 0)
                    self.assertEqual(path[i], z+1)
                    c = i-(path[i]-s)//2
                    self.assertLessEqual(i//2-c, r)
                    self.assertLess(r, i-c)
                    steps.add((i, c))
                    break
            else:
                self.fail("uncrossed zero")
        costs = [c for i, c in sorted(steps)]
        self.assertEqual(costs, sorted(set(costs)))
        self.assertTrue(all(1 <= c <= k for c in costs))
        return k

    def test_paired_crossings(self):
        common = set()
        for d in range(2, 9):
            for y in product(range(2), repeat=d):
                if not any(y) or all(y):
                    continue
                b = tuple(v for v in y for _ in range(2))
                rows = [(b[-1],)+b[:-1]]
                opposite = [tuple(1-v for v in rows[0])]
                for gap in range(1, 41):
                    rows.append(lifts(rows[-1])[0])
                    opposite.append(lifts(opposite[-1])[-1])
                    if max(rows[-1]) != 1:
                        continue
                    k = self.check_crossings(rows, 1)
                    if max(opposite[-1]) == 1:
                        common.add(gap)
                        other = self.check_crossings(opposite, 1)
                        self.assertGreaterEqual(2**(k+other+2), gap+4)
        self.assertTrue({4, 10, 14} <= common)

    def test_return_windows(self):
        gaps = set()
        for d in range(2, 9):
            for y in product(range(2), repeat=d):
                b = tuple(v for v in y for _ in range(2))
                b = b[-1:]+b[:-1]
                for gap in range(1, 41):
                    if min(b) == max(b):
                        break
                    b = back(b)
                    if min(b) == 0 and max(b) == 1 and gap % 2 == 0:
                        z = window(y, 0, d+gap-2)
                        self.assertEqual(lower(z, gap), b[1::2])
                        gaps.add(gap)
        self.assertTrue({4, 6, 8, 10, 14} <= gaps)

    def test_rank_windows(self):
        gaps = set()
        for d in range(2, 9):
            for y in product(range(2), repeat=d):
                b = tuple(v for v in y for _ in range(2))
                b = (b[-1],)+b[:-1]
                row = [b[1]]
                for gap in range(1, 19):
                    if min(b) == max(b):
                        break
                    b = back(b)
                    row.append(b[1])
                    if gap % 2 or min(b) or max(b) != 1:
                        continue
                    gaps.add(gap)
                    for length in (1, d):
                        bits = window(y, 0, length+gap-rank_saving(gap))
                        old, heights = recover(bits, gap)
                        self.assertEqual(old, window(b[1::2], 0, length))
                        self.assertEqual(heights, tuple(reversed(row)))
        self.assertTrue({4, 6, 8, 10, 14, 18} <= gaps)

    def test_rank_saving(self):
        thresholds = (0, 1, 2, 4, 8, 15, 28, 52, 100, 196)
        for i, t in enumerate(thresholds):
            self.assertEqual(rank_saving(2*t+2), i+1)
            if t:
                self.assertEqual(rank_saving(2*t), i)
        for half in range(1, 1025):
            saving = rank_saving(2*half)
            self.assertLessEqual(half, 2**(saving-1))
            self.assertLess(2**(saving-1), 4*half)
        for gap in (0, 3, 5, 6.0):
            with self.assertRaises(ValueError):
                rank_saving(gap)
        for bits in ((0, 0), (1, 1, 2)):
            with self.assertRaises(ValueError):
                recover(bits, 4)

    def test_single_zero_proof(self):
        # A true zero is always computed. A one can follow from failure
        # to compute a value by the end of the truncated cone.
        upper = (0, 0, 1, 1)
        self.assertEqual(lower(upper[:3], 4), (0,))
        self.assertEqual(lower(upper[1:], 4), (1,))

    def test_multi_gap(self):
        for flags in range(2):
            rows = list(branch(470, flags))
            levels = [i for i in range(2, len(rows)) if saturated(rows[i-1])]
            gaps = [b-a for a, b in zip(levels, levels[1:])]
            top = rows[levels[-1]][1::2]
            length = 1+sum(g-2 for g in gaps)
            for i in range(len(top)):
                expected = tuple(rows[j][(2*i+1) % len(rows[j])] for j in levels)
                self.assertEqual(choices(window(top, i, length), gaps), expected)

    def test_reject(self):
        for gap in (1, 2, 3, 5, 6):
            with self.assertRaises(ValueError):
                lower((0, 1, 1), gap)


if __name__ == "__main__":
    unittest.main()
