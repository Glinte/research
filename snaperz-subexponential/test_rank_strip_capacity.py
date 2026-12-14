"""Audit the weighted path count, including sparse marked sets and buffers."""

import unittest
from fractions import Fraction
from math import prod

from rank_gap_root import Event
from rank_gap_tapes import scanned
from rank_strip_capacity import Band, Visit, census, classes, readings


def color_checks(paths, rows, h):
    """Use actual alphabet sizes in place of the analytic state budgets."""
    tables, multiplicities = readings(paths, rows, h)
    s = len(next(iter(paths)))
    sizes = [len({x[i] for x in paths}) for i in range(s)]
    for color in range(h):
        windows = range(color, s - h + 1, h)
        singles = set(range(s))
        budget = 1
        for i in windows:
            singles.difference_update(range(i, i + h))
            budget *= len({key[2] for key in tables if key[0] == i})
        budget *= prod(sizes[i] for i in singles)
        weight = sum(
            Fraction(1, prod(values[i] for i in windows))
            for values in multiplicities.values()
        )
        assert weight <= budget
    return tables


class Capacity(unittest.TestCase):
    def test_grouping(self):
        for n in range(2, 18):
            layout, pieces = scanned(n)
            rows = ((0,) * n,) + layout.expand(pieces)
            times = range(1, len(rows))
            for marks in (times, times[::3]):
                for d in (1, 2, min(n, 4)):
                    threshold = 4**d
                    sets = classes(layout, rows, marks, d, threshold)
                    seen = []
                    for paths in sets.values():
                        for h in (2, 3):
                            color_checks(paths, rows, h)
                        for groups, ticks in paths.values():
                            seen.extend(ticks)
                            self.assertLess(len(ticks), threshold)
                            b = 0
                            for g in groups:
                                self.assertLess(g.z.width - g.x.width, d)
                                if b:
                                    self.assertGreaterEqual(g.z.width - b, d)
                                b = g.z.width
                                self.assertGreaterEqual(g.x.mass, threshold)
                                self.assertTrue(all(
                                    g.x.start <= t < g.x.start + layout.span[g.x.vertex]
                                    for t in ticks
                                ))
                    self.assertEqual(sorted(seen), list(marks))

    def test_distinct_buffer_rows(self):
        layout, pieces = scanned(33)
        rows = ((0,) * 33,) + layout.expand(pieces)
        starts = [15948 + s for s in (32, 64, 96, 130, 162, 196, 232, 266, 298, 332, 364)]
        marks = [s + j for s in starts for j in range(5)]
        sets = classes(layout, rows, marks, 13, 2)
        paths = max(sets.values(), key=len)
        self.assertEqual(sorted(g[0].x.start for g, _ in paths.values()), starts)
        self.assertEqual({g[0].z.width for g, _ in paths.values()}, {20})
        tables = color_checks(paths, rows, 2)
        self.assertEqual(len(tables), 11)
        counts, _ = census(layout, rows, marks, 13, 2, 2)
        self.assertEqual(counts, {1: len(marks)})

    def test_compensating_upper_choices(self):
        # A two-by-two table of shifted period-three motions. These are
        # abstract choices for the table test, without a packed claim.
        rows = [()] * 6
        paths = {}
        for lower in (0, 1):
            for upper in (0, 1):
                start = lower + 3 * upper
                rows[start] = (0, lower, 2 + (lower - upper) % 3)
                a = Visit(Event(1, (0,)), start, 1)
                b = Visit(Event(1, (0, 1)), 3 * upper, 2)
                u = Visit(Event(2, (0, 1, 2)), 0, 4)
                groups = (Band(a, b, 1, "interior"), Band(b, u, 2, "interior"))
                paths[lower, upper] = groups, [start]
        tables = color_checks(paths, rows, 2)
        self.assertEqual(set(tables[0, (), (2,)]), {(0, 0), (1, 1)})
        # Restricting the marked tuples can remove that multiplicity.
        del paths[1, 1]
        tables = color_checks(paths, rows, 2)
        self.assertEqual(set(tables[0, (), (2,)]), {(0, 0)})


if __name__ == "__main__":
    unittest.main()
