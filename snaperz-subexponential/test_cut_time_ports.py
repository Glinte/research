import unittest

from cut_time_ports import PortTable
from cut_time_threshold import (
    ThresholdTable, advance, column, crossing, crossing_center, decode,
    motion_center, position, reflect, retreat,
)
from test_cut_time_threshold import post_falls


def port(x, i):
    if i == 0:
        u = crossing(x)
        return advance(column(u, position(u)))[1]
    return column(x, advance(x)[0]+i-1)


def trace(x, i, half):
    """Literal P,Q path to the opposite port or to a fixed edge."""
    y = port(x, i)
    via_p = i != 0
    if half == 1 and i != 1:
        return y, 0, 0, None
    count = weight = 0
    while True:
        z = retreat(y)
        if decode(y) is None:
            count += 1
            weight += 3+position(y)-position(z)
            u = decode(z)
            if via_p and u is not None and position(u) == position(z):
                return y, count, weight, None
        if via_p:
            v = advance(crossing(z))[1]
            if v == y:
                return y, count, weight, crossing_center(z)
            if decode(v) is not None:
                return v, count, weight, None
        else:
            v = reflect(y)
            if v == y:
                return y, count, weight, motion_center(y, position(y)+1, 1)
        y = v
        via_p = not via_p


class PortTests(unittest.TestCase):
    def test_ports(self):
        table = PortTable()
        for m in range(2, 11, 2):
            for x in post_falls(m):
                half = table.motion(x).half
                for i in range(3):
                    t = table.transfer(x, i)
                    y, count, weight, center = trace(x, i, half)
                    if center is None:
                        self.assertEqual(port(t.other, t.port), y)
                    self.assertEqual((t.count, t.weight, t.center),
                                     (count, weight, center))
                    self.assertEqual(t.visits, count if advance(x)[0] == m-1 else 0)

    def test_walls(self):
        a = PortTable()
        b = ThresholdTable()
        for m in range(2, 13, 2):
            for x in post_falls(m):
                for h in range(position(x)-1, advance(x)[0]+1):
                    self.assertEqual(a.walk(x, h), b.walk(x, h))
        self.assertGreater(a.skipped, 100)

    def test_packed(self):
        a = PortTable()
        b = ThresholdTable()
        for n in range(4, 37, 2):
            self.assertEqual(a.count(n), b.count(n))
        self.assertGreater(a.skipped, 1000)


if __name__ == "__main__":
    unittest.main()
