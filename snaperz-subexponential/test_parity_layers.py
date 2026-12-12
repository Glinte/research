import unittest

from facilitated_sweep import dyck, gaps, layers, scheduled
from parity_layers import flips, pack, parity_count
from snaperz import reference_count, states


class ParityTests(unittest.TestCase):
    def test_entire_layers(self):
        for n in range(1, 11):
            mask = (1 << (2*n-1))-1
            for x in states(n):
                z = gaps(x)
                w = pack(z)
                self.assertEqual((w ^ (w << 1)) & (2*mask+1),
                                 int(dyck(x)[::-1], 2))
                for order in layers(n):
                    change = flips(w, (order.start+1) % 2, mask)
                    self.assertEqual(w ^ change, pack(scheduled(z, order)))
                    self.assertEqual(change & (change >> 1 | change >> 2), 0)
                    self.assertEqual(flips(w ^ change, (order.start+1) % 2, mask),
                                     change)

    def test_clocks(self):
        for n in range(1, 33):
            self.assertEqual(parity_count(n), reference_count(n))

    def test_domain(self):
        for n in [True, -3, 0, 3.5]:
            with self.assertRaises(ValueError):
                parity_count(n)
