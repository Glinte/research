import unittest

from rank_cover import contacts
from rank_release_dual import Dual, back, reflect
from rank_release_images import Lap
from rank_release_order import reverse_packets


class DualTests(unittest.TestCase):
    def test_reflection(self):
        for n in range(2, 20):
            rows = Lap(n).rows
            for t, x in enumerate(rows):
                self.assertEqual(back(x), rows[t-1])
                for i in range(1, n):
                    y = rows[(n-i-t) % len(rows)]
                    self.assertEqual(reflect(x, i), y)
                    self.assertFalse((contacts(x) ^ contacts(y)) & (1 << i))

    def test_all_packets(self):
        for n in range(2, 29):
            rows = Lap(n).rows
            p = len(rows)
            expected = [(s+p, d, v % 2) for s, d, v in reverse_packets(n)]
            expected.reverse()
            for margin in (1, 3, 5):
                actual = list(Dual(margin).generate(n))
                self.assertEqual([packet[:3] for packet in actual], expected)
                s = n-1
                for packet in actual:
                    self.assertEqual(packet.origin, rows[packet.key % p])
                    self.assertEqual(packet.parity,
                                     sum(rows[t % p][-1] == n-1
                                         for t in range(s, s+packet.duration)) % 2)
                    s += packet.duration
                    self.assertEqual(packet.endpoint, rows[s % p])
                self.assertEqual(s, p+n-1)

    def test_examples(self):
        table = Dual(4)
        for n, p, bit, size in ((1, 1, 0, 0), (12, 34, 1, 4), (34, 8920, 0, 8),
                                (40, 21606, 0, 30)):
            self.assertEqual(table.packed(n),
                             dict(period=p, epsilon=bit, pulses=p*(1+bit)-n+1,
                                  packets=size))

    def test_validation(self):
        for n in (False, 1.0, 0, -1):
            with self.assertRaises(ValueError):
                Dual().packed(n)
