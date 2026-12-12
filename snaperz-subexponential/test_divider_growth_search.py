import unittest
from itertools import product

from divider_growth_clock import LONG_TAIL, TAIL, certificate
from divider_growth_search import maxima, normalize, search
from divider_order import _output, _planes


def packed_row(ticks, z, bit):
    w = bit*((1 << ticks)-1)
    end = []
    for d in z:
        end.append((d-w.bit_count()) % 4)
        w = _output(d, *_planes(ticks, w))
    return tuple(end), w.bit_count()


def profile(ticks, z):
    x = z
    idle, active = [], []
    while True:
        y, a = packed_row(ticks, x, 0)
        if y != x:
            return None
        x, b = packed_row(ticks, x, 1)
        idle.append(a)
        active.append(b)
        if x == z:
            return len(idle), sorted(idle), sum(active)


class SearchTests(unittest.TestCase):
    def test_short_clocks(self):
        self.assertEqual(maxima(4), (1, 1))
        self.assertEqual(maxima(16), (1, 1))
        self.assertEqual(maxima(64), (32, 8))

    def test_normalize(self):
        for ticks in (4, 16, 64):
            for z in product(range(3), repeat=5):
                state = z+(3, 0, 3, 1)
                out = normalize(ticks, state)
                self.assertEqual(profile(ticks, out), profile(ticks, state))
        for i in range(0, 32, 5):
            z = certificate(TAIL)[i][0]
            self.assertEqual(profile(64, z), profile(64, normalize(64, z)))
        self.assertIsNone(normalize(16, (0, 2, 1)))

    def test_long_clock(self):
        z, r, a, b, uniform = next(search(256, limit=20, first=5, minimum=1024))
        self.assertEqual(z, LONG_TAIL)
        self.assertEqual((r, a, b, uniform), (1024, 61525, 61486, False))


if __name__ == "__main__":
    unittest.main()
