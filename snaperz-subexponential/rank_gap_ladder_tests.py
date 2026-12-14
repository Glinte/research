"""Check repeated prefixes against unshared vertex occurrences and ordinary rows."""

import unittest
from collections import Counter

from rank_cover import step
from rank_gap_ladder import bins, candidates, profile
from rank_gap_tapes import scanned
from rank_release_images import Lap


def explicit(n, layout, rows, power):
    best = [1] * (n + 1)
    stack = [
        (z, 1 + sum(layout.span[y] for y in layout.sinks[:i]), (), 0)
        for i, z in enumerate(layout.sinks)
    ]
    paths = Counter()
    while stack:
        x, start, chain, high = stack.pop()
        for z, base, exterior in chain:
            if power and exterior < layout.span[z] ** power:
                continue
            key = x, z, base
            paths[key] += 1
            if paths[key] > 1:
                for d in range(len(z.row) - len(x.row), n + 1):
                    best[d] = max(best[d], layout.span[x])
        links = chain + ((x, start, high),)
        seen = {
            rows[t][x.cut : len(x.row)] for t in range(start, start + layout.span[x])
        }
        for v in layout.children[x]:
            stack.append((v, start, links, max(high, len(seen))))
            start += layout.span[v]
    return best


class LadderTests(unittest.TestCase):
    def test_all_occurrences(self):
        for n in range(2, 22):
            layout, pieces = scanned(n)
            rows = Lap(n).rows
            rows = rows + rows[:1]
            pairs = list(candidates(layout, pieces))
            for power in (0, 1, 2):
                want = explicit(n, layout, rows, power)
                self.assertEqual(profile(n, pairs, power), want)
            for d, length in enumerate(profile(n, pairs)[1:], 1):
                self.assertLessEqual(
                    layout.period, len(layout.span) * bins(layout, d) * length
                )
            for pair in pairs:
                a, b = pair.starts
                for i in range(pair.length):
                    first, second = rows[a + i], rows[b + i]
                    self.assertEqual(first[: pair.left], second[: pair.left])
                    self.assertNotEqual(first[: pair.right], second[: pair.right])
                    for r in (first, second):
                        for cut in (pair.left, pair.right):
                            if cut < n:
                                self.assertGreater(r[cut] - r[cut - 1], 1)
        with self.assertRaises(ValueError):
            bins(layout, 0)

    def test_changing_exterior(self):
        # The relaxed exterior threshold already admits a packed example.
        row = (0,) * 35
        rows = {}
        for t in range(1, 184770):
            row = step(row)
            if t >= 184342:
                self.assertGreater(row[20] - row[19], 1)
                rows[t] = row
        self.assertEqual(len({r[20:] for r in rows.values()}), 428)
        for offset in range(7):
            a, b = rows[184347 + offset], rows[184743 + offset]
            self.assertEqual(a[:8], b[:8])
            self.assertNotEqual(a[:20], b[:20])
        for start, period in ((184347, 64), (184743, 12)):
            initial = row = rows[start][8:20]
            for _ in range(period - 1):
                row = step(row)
                self.assertNotEqual(row, initial)
            self.assertEqual(step(row), initial)
