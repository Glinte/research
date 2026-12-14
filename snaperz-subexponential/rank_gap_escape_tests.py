"""Check finite-word periods and missing maxima on autonomous sample windows."""

import unittest
from functools import reduce
from operator import or_

from carry_return_activation import piles, positions
from local_history_spectrum import erodible
from rank_cover import contacts
from rank_gap_escape import census, clip, complete, mirror
from rank_gap_leaves import cycle
from snaperz import states


def least(word):
    return next(i for i in range(1, len(word)+1) if word[i:] == word[:-i])


def union(rows):
    return reduce(or_, map(contacts, rows), 0)


class EscapeTests(unittest.TestCase):
    def test_clipping(self):
        reduced = 0
        for n in range(2, 7):
            for x in states(n):
                y = positions(x)
                lap = cycle(y)
                for t in range(1, 2*len(lap)+2):
                    rows = (lap*3)[:t]
                    columns = list(zip(*map(piles, rows)))
                    m = clip(y, t)
                    self.assertEqual(m, max(map(least, columns)))
                    self.assertLessEqual(m, len(lap))
                    if union(rows) != (1 << n)-2:
                        continue
                    self.assertEqual(union(rows[:m]), union(rows))
                    words = list(zip(*map(mirror, rows)))
                    u = clip(y, t, mirror)
                    self.assertEqual(u, max(map(least, words)))
                    self.assertEqual(union(rows[:u]), union(rows))
                    self.assertLessEqual(u, len(lap))
                    reduced += m < min(t, len(lap))
                    if m < min(t, len(lap)):
                        for word in columns:
                            for k in range(1, m+1):
                                old = {word[i:i+k] for i in range(m-k+1)}
                                new = {word[i:i+k] for i in range(t-k+1)}
                                self.assertLessEqual(len(new-old), k-1)
        self.assertGreater(reduced, 0)
        self.assertEqual(clip(positions(erodible(())), 2**40), 219)

    def test_support_splits(self):
        examples = 0
        for n in range(2, 8):
            for x in states(n):
                y = positions(x)
                for cut in range(1, n):
                    if contacts(y) >> cut & 1:
                        continue
                    q = y[cut]
                    right = tuple(i-q for i in y[cut:])
                    if any(i > j for j, i in enumerate(right)):
                        continue
                    examples += 1
                    # The site q-1 is always empty and sees a positive right neighbor.
                    left = mirror(y[:cut])[:q-1]
                    tail = mirror(right)+(0,)*(cut-q)
                    self.assertEqual(mirror(y), left+(2,)+tail)
        self.assertGreater(examples, 0)

    def test_windows(self):
        proper = 0
        for n in range(2, 8):
            for x in states(n):
                y = positions(x)
                lap = cycle(y)
                if union(lap) != (1 << n)-2:
                    continue
                m = clip(y, len(lap), mirror)
                for start in range(m):
                    seen = 0
                    for end in range(start, m):
                        seen |= contacts(lap[end])
                        if (end-start) % 2 == 0:
                            continue
                        b = next((i for i in range(1, n) if not seen >> i & 1), n)
                        sample = lap[end][:b]
                        orbit = cycle(sample)
                        length = end-start+1
                        stats = complete(sample, len(orbit))
                        self.assertGreaterEqual(stats.longest, length)
                        self.assertGreaterEqual(stats.mirror, length)
                        self.assertGreaterEqual(stats.support**3, length)
                        if b < n:
                            proper += 1
                            peak = stats.peak
                            self.assertLess(max(v[b-1] for v in lap[start:end+1]), peak)
                            hits = tuple(v[-1] == peak for v in orbit)
                            self.assertGreater(least(hits*2), length)
                            self.assertIsNone(complete(sample, length))
        self.assertGreater(proper, 0)

    def test_gaps(self):
        self.assertEqual(census(25)[:4], (251, 146, 0, 14))
        count, quiet, split, peak, example = census(14)[:5]
        self.assertEqual((count, quiet, split, peak), (11, 4, 0, 6))
        self.assertEqual((example.cut, example.start, example.length), (8, 46, 15))
        self.assertEqual(complete(example.row, example.length)[:3], (6, 4, 6))
