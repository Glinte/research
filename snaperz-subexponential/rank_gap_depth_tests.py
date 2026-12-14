"""Check the gate table, rare observation, and large staggered schedules."""

import unittest

from rank_gap_depth import certificate, chain, flagged, schedule


def data(bits, value):
    values = [0]*(2*bits)
    values[0] = int(value == 2**bits-1)
    values[1::2] = [value >> j & 1 for j in range(bits)]
    return tuple(values)


class DepthTests(unittest.TestCase):
    def test_flip(self):
        self.assertTrue(certificate())

    def test_increment(self):
        for bits in range(2, 10):
            circuit = flagged(bits)
            for x in range(2**bits):
                self.assertEqual(circuit.apply(data(bits, x)),
                                 data(bits, (x+1) % 2**bits))

    def test_probe(self):
        # Track the streams in moving coordinates. Ordinary exchanges
        # only advance the lane index, so skip whole runs of them.
        bits = 3
        clock = chain(bits)
        length = clock.passes
        a = [1, 1]+[0]*(length-2)
        b = [0]*length
        for i in range(2*bits):
            j = 20*i
            for k in (0, 5, 10, 11, 15):
                b[j+k] = 1
        sites = []
        p = q = 0
        for gate, count in schedule(bits):
            if gate.nonlinear:
                self.assertEqual(count, 1)
                sites.append((p, q, gate.lane))
            if gate.lane:
                q += count
            else:
                p += count
        self.assertEqual((p, q), (length-1,)*2)
        hits = []
        for x in range(2**bits):
            for r in range(length):
                if a[-r] and b[1-r]:
                    hits.append((x, r))
                for p, q, lane in sites:
                    if a[p-r] and b[q-r]:
                        if lane:
                            b[q-r+1] ^= 1
                        else:
                            a[p-r+1] ^= 1
            self.assertEqual(a, [1, 1]+[0]*(length-2))
            self.assertEqual(tuple(b[1:40*bits:20]), data(bits, (x+1) % 2**bits))
        self.assertEqual(hits, [(2**bits-1, 0)])

    def test_spacing(self):
        for bits in (2, 4, 8, 32, 128):
            c = chain(bits)
            self.assertTrue(0 < c.offset < c.turn)
            self.assertLess(c.close(0)+1602, c.lap)
            self.assertGreater(2*c.close(c.copies-1), c.lap)
            self.assertEqual((c.close(1)-c.close(0)) % c.turn, c.offset)
            self.assertGreater(c.close(0)-c.close(1), 3*c.turn)
