from collections import Counter
import unittest

from subset_promotion import chain, cycle, packed
from subset_trade import REMOVED, event, removed_paths, verify


class SubsetTradeTests(unittest.TestCase):
    def test_seed(self):
        self.assertTrue(verify())

    def test_lifts(self):
        for n in (16, 17, 18, 32, 33, 34, 48, 66):
            k = list(removed_paths(n))
            self.assertEqual(len(k), 264)
            self.assertEqual(len({x for x, _ in k}), 264)
            self.assertTrue(all(x != packed(n) for x, _ in k))
            self.assertEqual(sum(x[-2] == (1 << (n-1))-1 for x, _ in k),
                             (0, 264, 132)[n % 16])
            for i in range(1, n):
                f = Counter(event(a, b, i) for a, b in k)
                for (u, s, t, v), number in f.items():
                    self.assertEqual(f[u, t, s, v], number)
                    if s != t:
                        self.assertEqual(number % 2, 0)
                c = Counter(a[i] for a, _ in k)
                self.assertTrue(all(t % 2 == 0 for t in c.values()))
                for j in range(i+1, n):
                    self.assertEqual(Counter((a[i], a[j]) for a, _ in k),
                                     Counter((b[i], b[j]) for _, b in k))

    def test_reflection(self):
        for n in range(1, 24):
            lap = list(cycle(packed(n)))
            for t, a in enumerate(lap):
                for i, s in enumerate(a):
                    self.assertEqual(s, lap[(n-i-1-t) % len(lap)][i])

    def test_retained_support(self):
        for n in (32, 34):
            lap = list(cycle(chain(range(n))))
            for i in range(1, n):
                used = Counter(event(a, b, i) for a, b in zip(lap, lap[1:]+lap[:1]))
                dropped = Counter(event(lap[t], lap[t+1], i) for t in REMOVED)
                self.assertLessEqual(dropped + dropped, used)
