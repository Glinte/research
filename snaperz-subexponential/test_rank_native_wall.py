"""Cross-check low native prefixes against literal ordinary cycles."""

from collections import Counter
from itertools import accumulate
from unittest import TestCase

from eroding_prefix import ErasureClassifier
from rank_native_wall import certificate
from snaperz import sweep
from test_rank_native_height import native_pairs


def heights(x):
    return tuple(accumulate((u-1 for u in x), initial=0))


def cycles(n):
    seen = set()
    for x in native_pairs(n//2, n):
        if x in seen or min(heights(x)) < 0:
            continue
        row = x
        history = []
        while row not in seen:
            seen.add(row)
            history.append(row)
            row = sweep(row)
        assert row == x
        yield history


class NativeWall(TestCase):
    def test_graph(self):
        self.assertEqual(certificate(), (
            18, 40, [(18, 8), (17, 7), (17, 7)], 22,
            [1, 1, 1, 1, 1, 0], [10, 4, 3, 2, 1, 0]))

    def test_cycles(self):
        erasure = ErasureClassifier()
        counts = Counter()
        for n in range(2, 13, 2):
            for history in cycles(n):
                rows = list(map(heights, history))
                p = len(rows)
                if max(map(max, rows)) <= 4:
                    self.assertEqual(12 % p, 0)
                    self.assertEqual(erasure.classify(history[0])[0] == 0, n <= 4)
                    counts[n, p] += 1
                for m in range(5, n+1):
                    good = [max(h[:m+1]) <= 4 for h in rows]
                    if all(good):
                        for t, h in enumerate(rows):
                            self.assertEqual(h[:m-2], rows[(t+12) % p][:m-2])
                        for j in range(m-4):
                            self.assertTrue(any(min(h[i] for h in rows) > 0
                                                for i in range(j, j+6)))
                        continue
                    length = 0
                    for t, ok in enumerate(good*2):
                        length = length + 1 if ok else 0
                        if length >= 18*m+13:
                            k = t-9*m
                            self.assertEqual(rows[k % p][:m-2], rows[(k-12) % p][:m-2])
                            if m == n:
                                self.fail("long low full interval without a low cycle")
        self.assertEqual(counts[8, 12], 1)
        self.assertEqual(counts[12, 12], 8)
