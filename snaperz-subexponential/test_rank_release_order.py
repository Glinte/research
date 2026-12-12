import unittest

from mass_prefix import partial_sweep, project
from rank_cover import ROOT
from rank_release_images import Descending, Lap, links
from rank_release_order import packets, reverse_packets
from snaperz import states, sweep


def forward(lap, t, low, high, rises, rounds=1):
    """Scan all the required contacts without any order shortcuts."""
    for _ in range(rounds):
        for i in range(high, low-1, -1):
            while True:
                t += 1
                y = lap.rows[t % len(lap.rows)]
                if y[i]-y[i-1] == 1 or (not rises and y[i] == y[i-1]):
                    break
    return t


def marker(y):
    t = 0
    while y[0] != len(y):
        y = partial_sweep(y)
        t += 1
    return t


class OrderTests(unittest.TestCase):
    def test_reverse_scan(self):
        for n in range(2, 15):
            lap = Lap(n)
            p = len(lap.rows)
            for lo in range(1, n):
                for hi in range(lo, n):
                    for rises in (False, True):
                        _, result = packets(lap, lo, hi, rises=rises)
                        actual = list(reverse_packets(n, lo, hi, rises=rises))
                        self.assertEqual(len(result), len(actual))
                        self.assertEqual(result, {s+p: (d, v) for s, d, v in actual})

    def test_packets(self):
        for n in range(2, 14):
            lap = Lap(n)
            p = len(lap.rows)
            for lo in range(1, n):
                for hi in range(lo, n):
                    for rises in (False, True):
                        sizes, result = packets(lap, lo, hi, rises=rises, rounds=2)
                        self.assertEqual(sizes, sorted(sizes, reverse=True))
                        for t in range(1, p+1):
                            left = forward(lap, t-1, lo, hi, rises, 2)
                            right = forward(lap, t, lo, hi, rises, 2)
                            visits = sum(lap.rows[s % p][-1] == n-1
                                         for s in range(left, right))
                            self.assertEqual(result.get(t, (0, 0)), (right-left, visits))

    def test_marker(self):
        for n in range(2, 23):
            lap = Lap(n)
            p = len(lap.rows)
            counts, result = packets(lap)
            if n % 2 == 0:
                self.assertEqual(counts[1::2], counts[2::2])
            x = (n,) + (0,)*(n-1)
            total = 0
            for t in range(p):
                r = t+marker(x)
                h = lap.rows[r % p].count(0)
                self.assertEqual(r+h-1, forward(lap, t, 1, n-1, True))
                positive = 0
                if lap.rows[t][-1]-lap.rows[t][-2] == 1:
                    positive = marker(x)-marker(project(x, n-1))
                self.assertEqual(bool(positive), (t or p) in result)
                total += positive
                x = sweep(x)
            self.assertEqual(total, p-1)

    def test_rise_only_covers(self):
        for b in (1, 2):
            table = Descending(b, rises=True)
            for n in range(2, 8):
                for y in states(n):
                    x = tuple(i for i, a in enumerate(y) for _ in range(a))
                    for target in (ROOT, n-1, n//2, None):
                        z, parity = y, 0
                        for t in range(1, 41):
                            parity ^= 1 << max(i for i, a in enumerate(z) if a)
                            z = sweep(z)
                            last = max(i for i, a in enumerate(z) if a)
                            if target is not None and (last == 0 if target == ROOT else last >= target):
                                break
                        r = table.query(x, 40, target)
                        self.assertEqual((r.ticks, r.parity, r.end[-1]), (t, parity, last))

    def test_rise_links(self):
        for n in range(2, 17):
            lap = Lap(n)
            p = len(lap.rows)
            for b in range(1, n//2+1):
                ends = links(lap.masks, 0, n, b, descending=True, rise_masks=lap.rise_masks)
                for t in range(p):
                    e = forward(lap, t, b, n-b, True)
                    self.assertEqual(ends[t], e if e <= p else -1)
