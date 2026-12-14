"""Literal checks of opening lists and visibility within the active prefix."""

from collections import defaultdict
import unittest

from carry_return_activation import positions
from rank_prefix_duration_tests import census, intervals
from rank_release_images import Lap
from rank_source_reflection_tests import context, lap, sources
from rank_window_transfer import openings, packed_words, summary


class TransferTests(unittest.TestCase):
    def test_lists(self):
        for n in range(2, 20):
            rows = lap(n)
            data = packed_words(n, len(rows))
            for radius, phase in ((1, 1), (3, 4), (n, 2)):
                want = defaultdict(list)
                for i in range(1, n):
                    for a, end in sources(rows, i):
                        if end-a > radius:
                            key = bytes(2*v+s for v, s in context(rows, i, a-radius, a))
                            c = sum(rows[a][:i])
                            want[i, c, key, a % phase].append(positions(rows[a])[c:])
                groups = openings(data, n, radius, phase)
                self.assertEqual(groups, want)
                for d in {2, n}:
                    counts = [len(set(v[:d-1] for v in group)) for group in want.values()]
                    self.assertEqual(summary(groups, d),
                                     (sum(counts), sum(c > 1 for c in counts), max([1]+counts)))
        with self.assertRaises(ValueError):
            packed_words(19, 935)

    def test_marked_prefix(self):
        checked = 0
        for n in range(3, 20):
            forward = Lap(n)
            rows = forward.rows[1:] + forward.rows[:1]
            p = len(rows)
            gaps = intervals(forward)
            d = min(n, 6)
            _, scales = census(forward, d)
            for m, _, k, total, _, _ in scales:
                if not total:
                    continue
                for c in range(max(1, m-d+1), m):
                    for a, t in gaps[c]:
                        if t-a < k:
                            continue
                        i = rows[t-1][c]
                        self.assertEqual(rows[t][c], i-1)
                        self.assertEqual(set(range(i+1)),
                                         {v for x in rows[t-k:t+1] for v in x if v <= i})
                        for r in range(k):
                            prefix = [tuple(v for v in rows[j % p] if v <= i)
                                      for j in range(t+r-k+1, t+r+1)]
                            first = next(j for j, x in enumerate(prefix)
                                         if len(x) > c and x[c]-x[c-1] <= 1)
                            self.assertEqual(first, k-1-r)
                            checked += 1
        self.assertGreater(checked, 100)
