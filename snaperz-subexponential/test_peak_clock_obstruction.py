"""Verify the finite loop certificate in peak-clock-obstruction.md."""

import unittest
from itertools import product

from arithmetic_return_family import inverse_sweep


START = (2, 1, 3, 0, 3, 4)
BOUNDARY = {
    (0, 0): "11011110111110111101111011111011111011",
    (1, 0): "110111101111110111101111011111011111011",
    (0, 1): "11011110110110111111111111111011111011",
    (1, 1): "110111101101110111111111111111011111011",
}


def loop(label):
    row, rows = START, []
    for bit in BOUNDARY[label]:
        rows.append(row + (int(bit),))
        row = inverse_sweep(rows[-1])[:6]
    return rows, row


def projections(previous, current, i):
    """Records emitted during current. A preceding 11 stretch can cross the seam."""
    rows = previous + current
    peaks, arities, edges, gains, overlaps, gaps = [], [], [], [], [], []
    inside = 0
    for t in range(len(previous), len(rows)):
        x = rows[t]
        left = bool(i and x[i-1])
        site, right = bool(x[i]), bool(x[i+1])
        if not site:
            peaks.append("S" if rows[t-1][i] else "R")
            if not left and rows[t-1][i-1]:
                inside += 1
        elif i:
            if not rows[t-1][i]:
                arities.append((inside, int(not left)))
                inside = 0
            if not left:
                peaks.append("O" if right else "T")
        if not (site and right):
            edges.append((site, right, x[i] > 1))
        if site and not right:
            run = []
            j = t-1
            while rows[j][i] and rows[j][i+1]:
                run.append(bool(i and rows[j][i-1]))
                j -= 1
                if j < 0:
                    raise ValueError("11 stretch starts before the previous loop")
            gains.append((left, run.count(False)))
            if left:
                overlaps.append(1+sum(run))
                gaps.append(len(run))
    if inside:
        raise ValueError("inside child carried across the seam")
    return "".join(peaks), arities, edges, gains, overlaps, gaps


class PeakClockObstruction(unittest.TestCase):
    def test_loops_and_contacts(self):
        for r, d in BOUNDARY:
            rows, end = loop((r, d))
            self.assertEqual(len(rows), 38+r)
            self.assertEqual(end, START)
            self.assertEqual(rows[-1], (1, 1, 3, 4, 0, 3, 1))
            self.assertLessEqual(max(sum(x[:6]) for x in rows), 17)
            for j in range(1, 7):
                minimum = min(sum(x[:j]) for x in rows)
                self.assertGreaterEqual(minimum, j)
                if (r, d) == (0, 1):
                    self.assertEqual(minimum, j)
            for x, y in zip(rows, rows[1:]+rows[:1]):
                if not x[6]:
                    self.assertEqual(y[6], int(x[5] > 1))
                elif not x[5]:
                    self.assertEqual(y[6], 1)

    def test_separate_words(self):
        for i in range(6):
            seen = {}
            for a, b in product(BOUNDARY, repeat=2):
                r, d = b
                p, f, e, c, overlap, gap = projections(loop(a)[0], loop(b)[0], i)
                for name, argument, value in (("peak", d, p), ("forest", d, f),
                                              ("edge", d, e), ("gain", d if i else r, c)):
                    self.assertEqual(seen.setdefault((name, argument), value), value)
                if i == 3:
                    self.assertEqual(p, "SOOO"*2+("SOTO" if d else "SOOO")*3+"SOOO"*2)
                    self.assertEqual(overlap, [1, 1, 2+r, 1, 1, 2, 2])
                    self.assertEqual(gap, [3, 3, 4+r-2*d, 3-2*d, 3-2*d, 4, 4])

    def test_reflection(self):
        for a, b, c in product(BOUNDARY, repeat=3):
            first, middle, last = (loop(label)[0] for label in (a, b, c))
            rows = first + middle + last
            reflected = [[0]*6 + [None] for _ in rows]
            for t, x in enumerate(rows):
                rank = 0
                for i, size in enumerate(x[:6]):
                    for _ in range(size):
                        rank += 1
                        reflected[(rank-t-6) % len(rows)][i] += 1
                if not (x[5] and x[6]):
                    bits = [x[6]] + [1]*max(0, x[5]-1)
                    for offset, bit in enumerate(bits):
                        target = reflected[(rank-t-6-offset) % len(rows)]
                        self.assertIsNone(target[6])
                        target[6] = bit
            self.assertEqual(list(map(tuple, reflected)), last + middle + first)


if __name__ == "__main__":
    unittest.main()
