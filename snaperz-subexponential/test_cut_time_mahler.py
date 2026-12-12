import unittest
from itertools import product
from math import comb

from cut_time_mahler import (bound_after, grow, next_jump, odd_sort, preview,
                             pulse_period, valuation)
from divider_order import _output, _planes, _repeat, pulses


class MahlerTests(unittest.TestCase):
    def test_degree(self):
        for p in (1, 2, 4, 8):
            for word in range(1, 1 << p):
                v = valuation(p, word)
                support = [i for i in range(p) if word >> i & 1]
                moment = next(j for j in range(p)
                              if sum(comb(t, j) for t in support) % 2)
                self.assertEqual(v, moment)
                primitive = next(j for j in range(1, p+1)
                                 if all(((t+j) % p in support) for t in support))
                self.assertEqual(pulse_period(p, word), primitive)

    def test_lifts(self):
        for p in (1, 2, 4, 8):
            for word in range(1, 1 << p):
                v = valuation(p, word)
                n, w, _ = _repeat(p, word)
                children = [_output(b, *_planes(n, w)) for b in range(4)]
                self.assertEqual(preview(p, word), tuple(y.bit_count() for y in children))
                values = [valuation(n, y) for y in children]
                if n == p:
                    self.assertLess(min(values), v)
                else:
                    self.assertEqual(values, [p-1 if n == 4*p else v-1]*4)
                if p >= 8 and n == 4*p:
                    for b, child in enumerate(children):
                        table = odd_sort(p, word, b)
                        self.assertEqual(sum(1 << t for t in table.times), child)
                        hist = preview(n, child)
                        self.assertEqual(table.histogram, hist[3:]+hist[:3])
                        a, b1, c, d = table.histogram
                        self.assertEqual(table.parity, tuple(x % 2 for x in (a, b1, c, d)))
                        self.assertEqual((a-c-2*d) % 4, 0)
                        self.assertEqual((b1-d-2*c) % 4, 0)

    def test_constructive(self):
        for r in range(1, 6):
            for z in product(range(4), repeat=r):
                p, w = list(pulses(z))[-1]
                y = grow(z)
                self.assertEqual(y[:r], z)
                self.assertLessEqual(len(y)-r, valuation(p, w)+1)
                self.assertGreater(list(pulses(y))[-1][0], p)

    def test_first_jump(self):
        for word in range(1, 256):
            v = valuation(8, word)
            found = []
            for n in range(1, 5):
                for z in product((0, 1), repeat=n-1):
                    p, w = 8, word
                    for b in z:
                        q, u, _ = _repeat(p, w)
                        if q != 2*p:
                            break
                        w, p = _output(b, *_planes(q, u)), q
                    else:
                        q, _, _ = _repeat(p, w)
                        if q == 4*p:
                            self.assertEqual(n, v+1)
                            found.append(z+(0,))
            self.assertEqual(list(next_jump(8, word, 4)), found)

    def test_bound(self):
        for r in range(1, 9):
            for z in product(range(4), repeat=r):
                data = list(pulses(z))
                for i, (p, w) in enumerate(data[1:], 1):
                    self.assertLessEqual(data[-1][0], bound_after(p, w, r-i))

    def test_strict_reduction(self):
        from cut_time_mahler import reduced

        for digits in ("000000003010000", "00000000301000030222132123"):
            z = tuple(map(int, digits))
            paired = list(zip(reduced(z), pulses(z), strict=True))
            for (p, h, short), (q, long) in paired:
                self.assertEqual(p, q)
                self.assertEqual(short*((1 << p)-1)//((1 << h)-1), long)
            self.assertEqual(paired[15][0], (256, 64, 15 << 10))
