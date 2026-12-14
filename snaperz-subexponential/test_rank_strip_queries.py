"""Cross-check clipped strip powers, the query schedule and charged prefixes."""

import unittest
from math import comb

from rank_cover import contacts, step
from rank_merge import Merge
from rank_strip_queries import Arc, Powers, StripCounter, suffix
from snaperz import states


def literal(x, ticks, height):
    mask = contacts(x)
    for i in range(1, ticks + 1):
        x = step(x)
        mask |= contacts(x)
        if x[-1] >= height:
            return Arc(i, x), mask
    return Arc(ticks, x), mask


def full_lap(n):
    rows = [(0,) * n]
    while True:
        rows.append(step(rows[-1]))
        if rows[-1][-1] == 0:
            return rows


class Audited(Powers):
    def __init__(self):
        super().__init__()
        self.calls_seen = {}

    def advance(self, x, ticks, height):
        assert x[0] == 0 and all(p <= i for i, p in enumerate(x))
        arc = super().advance(x, ticks, height)
        self.calls_seen[x, ticks, height] = arc
        return arc


def witnessed(rows, x, arc, height):
    """Match the entire probe in isolation, including its initial row."""
    n = len(rows[0])
    for t in range(len(rows) - arc.ticks):
        for a in range(1, n - len(x) + 1):
            b = a + len(x)
            origin = rows[t][a]
            if tuple(v - origin for v in rows[t][a:b]) != x:
                continue
            y = x
            for i in range(t, t + arc.ticks + 1):
                row = rows[i]
                if row[a] - row[a - 1] < 2:
                    break
                if b < n and row[b] - row[b - 1] < 2 and y[-1] < height:
                    break
                if tuple(v - origin for v in row[a:b]) != y:
                    break
                y = step(y)
            else:
                return True
    return False


class ClippedQueries(unittest.TestCase):
    def test_isolated_suffix(self):
        backend = Powers()
        for n in range(1, 8):
            for piles in states(n):
                x = tuple(i for i, count in enumerate(piles) for _ in range(count))
                for height in range(x[-1] + 1, n + 1):
                    for ticks in (0, 1, 7, 31):
                        want, mask = literal(x, ticks, height)
                        self.assertEqual(backend.advance(x, ticks, height), want)
                        self.assertEqual(suffix(backend, x, ticks, height), (want, mask))

    def test_long_power(self):
        power = Powers()
        x = (0, 0, 0, 0)
        ticks = 6 * 2**40 + 3
        self.assertEqual(power.advance(x, ticks, 4), Arc(ticks, literal(x, 3, 4)[0].end))
        self.assertLess(len(power.table), 300)
        self.assertEqual(power.advance(x, ticks, 2), literal(x, 3, 2)[0])

    def test_witnesses(self):
        for n in range(2, 19):
            rows = full_lap(n)
            power = Audited()
            table = StripCounter(power)
            table.packed(n)
            for (x, ticks, height), arc in power.calls_seen.items():
                self.assertEqual(arc, literal(x, ticks, height)[0])
                self.assertTrue(witnessed(rows, x, arc, height), (n, x, arc, height))
                left = n - len(x)
                self.assertLessEqual(ticks, comb(2 * left, left) // (left + 1))

    def test_random_access(self):
        for n in range(1, 24):
            rows = full_lap(n)
            table = StripCounter()
            counts = table.packed(n)
            self.assertEqual(counts["period"], len(rows) - 1)
            for t, row in enumerate(rows):
                self.assertEqual(table.read(t), row)
            with self.assertRaises(ValueError):
                table.read(len(rows))

    def test_counts_and_reuse(self):
        table = StripCounter()
        for n in (19, 21, 25, 28, 29, 30, 32, 34, 21):
            self.assertEqual(table.packed(n), Merge().packed(n))
        with self.assertRaises(ValueError):
            table.packed(0)


if __name__ == "__main__":
    unittest.main()
