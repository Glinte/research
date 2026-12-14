"""Direct checks of the marked-output spacing argument."""

import unittest
from fractions import Fraction
from math import prod

from rank_gap_tapes import scanned
from rank_release_images import Lap
from rank_strip_density import audit, paths


def excursion(rows, t, a):
    """Inclusive endpoints of the free run through t."""
    s = u = t
    while rows[s - 1][a] - rows[s - 1][a - 1] >= 2:
        s -= 1
    while rows[u + 1][a] - rows[u + 1][a - 1] >= 2:
        u += 1
    return s, u


class StripDensity(unittest.TestCase):
    def check_paths(self, layout, rows, marks, d):
        success, _ = audit(layout, rows, marks, d)
        self.assertTrue(all(0 < p <= 1 for p in success.values()))
        seen = []
        weight = Fraction(0)
        for t, path in paths(layout, rows, marks, d):
            seen.append(t)
            mass = len(marks)
            penalty = Fraction(1)
            for g, s in path:
                self.assertLessEqual(s, t)
                self.assertLess(t, s + layout.span[g.bottom])
                self.assertLessEqual(g.marks, g.top_marks)
                self.assertLessEqual(g.top_marks, mass)
                self.assertEqual(g.copies[s].bit_length() - 1, g.level)
                penalty *= Fraction(mass, g.marks)
                mass = g.copies[s]
            self.assertEqual(mass, 1)
            k = prod(len(g.copies) for g, _ in path)
            self.assertLessEqual(penalty * k, len(marks) * 2 ** len(path))
            self.assertLessEqual(len(marks), penalty * k * 2 ** len(path))
            weight += Fraction(1, k)
        self.assertEqual(sorted(seen), sorted(marks))
        self.assertEqual(weight, sum(success.values()))

    def test_records(self):
        for n in range(2, 16):
            layout, _ = scanned(n)
            rows = Lap(n).rows + [(0,) * n]
            times = range(1, len(rows))
            if n <= 4:
                subsets = [
                    [t for t in times if mask >> (t - 1) & 1]
                    for mask in range(1, 1 << layout.period)
                ]
            else:
                subsets = [times, times[1::3], [t for t in times if rows[t][1]]]
            for marks in subsets:
                for d in range(1, n + 1):
                    self.check_paths(layout, rows, marks, d)

    def test_twelve_copies(self):
        n = 29
        layout, _ = scanned(n)
        rows = Lap(n).rows + [(0,) * n]
        starts = (2858, 3325, 3800, 4270, 4742, 5209,
                  5677, 6144, 6616, 7086, 7561, 8028)
        for stride in (1, 3):
            marks = range(1, len(rows), stride)
            group = next(
                g for _, path in paths(layout, rows, marks, 15)
                for g, s in path if s == starts[0] and g.start == 2804
                and layout.span[g.bottom] == 17
            )
            self.assertEqual(tuple(group.copies), starts)
            self.assertEqual(group.top_marks, 5678 if stride == 1 else 1892)
            self.assertEqual(group.marks, 204 if stride == 1 else 69)
            self.assertEqual(group.head, 16)
            self.assertEqual(len(group.bottom.row), 16)
            self.assertEqual(len(group.top.row), 29)
            for s in starts:
                self.assertEqual(excursion(rows, s, 16), (s - 14, s + 420))
                self.assertEqual(group.copies[s], sum(t in marks for t in range(s, s + 17)))
        for i in range(-14, 421):
            self.assertEqual(len({rows[s + i][:16] for s in starts}), 1)
            self.assertEqual(len({rows[s + i][16:] for s in starts}), 12)
            self.assertEqual({rows[s + i][16] for s in starts}, {16})


if __name__ == "__main__":
    unittest.main()
