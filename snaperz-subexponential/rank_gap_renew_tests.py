"""Check renewal schedules, complete branching and a packed ambiguity."""

from itertools import product
from math import comb
import unittest

from rank_cover import contacts
from rank_gap_renew import branching, profiles, recover
from rank_release_images import Lap


class RenewalTests(unittest.TestCase):
    def test_isolated_lifts(self):
        for n in range(2, 15):
            rows = Lap(n).rows
            k = n+1
            r = (n+2)*k
            for t, row in enumerate(rows):
                block = [rows[(t+u) % len(rows)] for u in range(-r, r+1)]
                before = 0
                for x in block[r-3*k:r+3*k+1]:
                    before |= contacts(x)
                for b in range(2, n+1):
                    if before & (1 << b) or any(x[b]-x[b-1] <= 1 for x in block if b < n):
                        continue
                    if before & ((1 << b)-2) != (1 << b)-2:
                        continue
                    head, codes = profiles([x[:b] for x in block], n, k)
                    self.assertEqual(recover(head, codes, n, k), row[:b])

    def test_same_head(self):
        for n, times in [(25, (886, 2760)), (31, (5524, 6929, 109584))]:
            rows = Lap(n).rows
            k = n+1
            r = (n+2)*k
            heads, words = set(), set()
            for t in times:
                head, codes = profiles(rows[t-r:t+r+1], n, k)
                self.assertEqual(recover(head, codes, n, k), rows[t])
                heads.add(head)
                words.add(codes)
            self.assertEqual(len(heads), 1)
            self.assertEqual(len(words), len(times))
            self.assertEqual(branching(words), (len(times), {(), (17,)}))
            if n == 31:
                # This time the isolated prefix ends before the last particle.
                t = 14116
                block = rows[t-r:t+r+1]
                self.assertTrue(all(x[30]-x[29] >= 2 for x in block))
                head, codes = profiles([x[:30] for x in block], n, k)
                self.assertEqual(recover(head, codes, n, k), rows[t][:30])

    def test_binary_schedules(self):
        # Exhaust all subfamilies of the three-level binary tree.
        universe = list(product(range(2), repeat=3))
        for mask in range(1, 1 << len(universe)):
            words = [x for i, x in enumerate(universe) if mask >> i & 1]
            degree, schedules = branching(words)
            d = max(map(len, schedules))
            self.assertLessEqual(len(words), sum((degree-1)**i*comb(3, i) for i in range(d+1)))
            self.assertLessEqual(2**d, len(words))
        # Unscheduled depth two, yet no two common ranks work.
        self.assertEqual(branching([(0, 0, 0), (0, 1, 0), (1, 0, 0), (1, 0, 1)]),
                         (2, {(), (2,), (3,), (4,)}))
