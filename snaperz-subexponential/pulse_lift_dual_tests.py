import unittest

from pulse_lift_basins import clamp
from pulse_lift_dual import dual
from pulse_lift_extension import sweep, words
from pulse_lift_reverse import retract


def hits(x, k, step, q):
    times = [None]*(q+1)
    seen = set()
    while x not in seen:
        for i in range(x[-1], q+1):
            if times[i] is None:
                times[i] = len(seen)
        seen.add(x)
        x = step(x, k)
    return times


class DualTests(unittest.TestCase):
    def test_intertwining(self):
        for n in range(7):
            k = (2,)*n
            for x in words(k):
                y = dual(x)
                self.assertEqual(len(y), n+1)
                self.assertEqual(tuple(sorted(y)), y)
                z = retract(x, k)
                self.assertEqual(dual(z), y if z[-1] < x[-1] else clamp(y, k))

    def test_levels_including_infinite_waits(self):
        for n in range(6):
            k = (2,)*n
            for x in words(k):
                q = x[-1]
                times = hits(x, k, retract, q)
                expected = [t+i-q if t is not None else None
                            for i, t in enumerate(times)]
                self.assertEqual(hits(dual(x), k, clamp, q), expected)

    def test_packed_reflection(self):
        for n in range(12):
            k = (2,)*n
            rows = [(0,)*(n+1)]
            while (x := sweep(rows[-1], k)) != rows[0]:
                rows.append(x)
            for t, x in enumerate(rows):
                self.assertEqual(dual(x), rows[(x[-1]-t) % len(rows)])


if __name__ == '__main__':
    unittest.main()
