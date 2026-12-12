"""Certificate of the all-one guards and direct comparison at small widths."""

from itertools import product
import unittest

from peak_gap_exchange import exchange, first_packet, ones_guard
from snaperz import states, sweep


def direct(x, m):
    """First strictly positive simultaneous return, or None off the domain."""
    y = x
    time = visits = 0
    while True:
        y = sweep(y)
        time += 1
        visits += y[-1]
        if y[m-1] == 1 and sum(y[:m]) == m:
            return time, y, visits
        if x == y:
            return None


def bits(m, ticks):
    x = (1,)*m
    out = []
    for _ in range(ticks):
        x = sweep(x)
        bit = x[-1] if x else 0
        out.append(bit)
        if bit:
            x = x[:-1]
    return out


class ExchangeTest(unittest.TestCase):
    def test_packet(self):
        for m in range(1, 8):
            for left in states(m):
                try:
                    first_packet(left)
                except ValueError:
                    continue
                for k in range(1, min(6, 11-m)):
                    for right in states(k):
                        t, y, v = direct(left+right, m)
                        z = exchange(left, right)
                        self.assertGreaterEqual(t, z.minimum)
                        if t == z.minimum:
                            self.assertEqual((z.endpoint, z.terminal), (y, v))
                        else:
                            self.assertIsNone(z.endpoint)
                            self.assertIsNone(z.terminal)

    def test_guards(self):
        a = bits(96, 4864)
        self.assertEqual([i for i, b in enumerate(a, 1) if b], [*range(436, 444), 4864])
        self.assertEqual(a, bits(128, 4864))
        for m in range(1, 128):
            packet = first_packet((1,)*m)
            guard = ones_guard(m)
            self.assertEqual((packet.wait, packet.run), (guard.wait, guard.run))
            x = packet.rest
            if not x:
                self.assertIsNone(guard.capacity)
                continue
            t = guard.run + guard.capacity
            if m != 64:
                self.assertLessEqual(guard.wait+guard.run-1+t, 4864)
            for _ in range(t-1):
                x = sweep(x)
                if x[-1]:
                    self.fail(f"unexpected early hit in width {m}")
            self.assertEqual(sweep(x)[-1], 1)

    def test_endpoints(self):
        for m, k in product((1,2,3,4,6,8,10,12,16,18,20,24,32,48,64,96), (1,2,4,5,8,12,16)):
            x = (1,)*m
            y = (1,)*k
            z = exchange(x, y)
            self.assertEqual(z.endpoint is not None, ones_guard(m).accepts(z.head))
            if z.endpoint is not None:
                self.assertEqual(direct(x+y, m), (z.minimum, z.endpoint, z.terminal))


if __name__ == "__main__":
    unittest.main()
