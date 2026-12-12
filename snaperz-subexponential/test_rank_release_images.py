from itertools import product
import unittest

from rank_cover import ROOT, band, contacts, step
from rank_release_images import Descending, Lap, depths, links
from snaperz import states


def direct(masks, t, i, j, b, order):
    remaining = band(j-i, b) << i
    for s in range(t, len(masks)):
        if masks[s] & ((1 << i) | (1 << j)):
            break
        if order:
            remaining &= ~(masks[s] & (1 << (remaining.bit_length()-1)))
        else:
            remaining &= ~masks[s]
        if not remaining:
            return s+1
    return -1


def explicit_depths(ends):
    out = [-1]*len(ends)
    for t in range(len(ends)):
        chain = []
        while ends[t] >= 0:
            chain.append(t)
            t = ends[t]
        for i, t in enumerate(chain):
            out[t] = max(out[t], min(i, len(chain)-i-1))
    return out


class ImageTests(unittest.TestCase):
    def test_links(self):
        # Two internal contacts, one exterior contact, four arbitrary ticks.
        for word in product(range(8), repeat=4):
            masks = [v << 1 for v in word]
            for order in (False, True):
                result = links(masks, 0, 3, 1, descending=order)
                self.assertEqual(result, [direct(masks, t, 0, 3, 1, order)
                                          for t in range(5)])
                self.assertEqual(depths(result), explicit_depths(result))

    def test_descending_queries(self):
        for b in (1, 2, 3):
            table = Descending(b)
            for n in range(1, 8):
                for y in states(n):
                    x = tuple(i for i, a in enumerate(y) for _ in range(a))
                    for target in (ROOT, n-1, n//2, None):
                        z, parity, seen = x, 0, 0
                        for t in range(1, 38):
                            before = z
                            parity ^= 1 << z[-1]
                            z = step(z)
                            if t == 37 or (target is not None and
                                           (z[-1] == 0 if target == ROOT else z[-1] >= target)):
                                break
                            seen |= contacts(z)
                        ans = table.query(x, 37, target)
                        self.assertEqual((ans.end, ans.before, ans.ticks, ans.parity, ans.seen),
                                         (z, before, t, parity, seen))

    def test_packed(self):
        for n in range(1, 25):
            orbit = Lap(n)
            expected = sum(x[-1] == n-1 for x in orbit.rows) % 2 if n > 1 else 0
            for b in (1, 2, 5):
                result = Descending(b).packed(n)
                self.assertEqual((result["period"], result["epsilon"]),
                                 (len(orbit.rows), expected))

    def test_maximum(self):
        orbit = Lap(12)
        for order in (False, True):
            stats = orbit.maxima(2, range(4), descending=order)
            for r, (count, interval) in stats.items():
                if count:
                    u = orbit.margins(*interval, 2, descending=order)
                    self.assertEqual(sum(d >= r for d in u.values()), count)
                if r:
                    self.assertLessEqual(count, stats[r-1][0])
