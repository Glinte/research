import unittest

from divider_growth_clock import LONG_TAIL, alternating_count, alternating_lift, long_count, long_lift
from divider_growth_labels import (
    ALTERNATING,
    cycles,
    orbit,
    padded_count,
    padded_cycles,
    padded_orbit,
    padded_representative,
    plan,
    representative,
)
from divider_order import lap
from frontier_divider import advance, retreat


class LabelsTests(unittest.TestCase):
    def test_sizes(self):
        self.assertEqual([cycles(k) for k in range(3)], [1, 3**11, 3**547])
        self.assertEqual(representative(1), long_lift((2,)))
        self.assertEqual(representative(2), long_lift(long_lift((2,))))
        for x in range(4):
            self.assertEqual(orbit((x,)), (0, 0))

    def test_first_lift(self):
        for i in (0, 1, 9, 500, 17714, cycles(1)-1):
            z = representative(1, i)
            self.assertEqual(orbit(z), (1, i))
            data = lap(z)
            self.assertEqual((len(z), data.slots, data.pulses), long_count(1))
            for t in range(300):
                if t in (0, 1, 9, 63, 180, 254, 255, 256, 299):
                    self.assertEqual(orbit(z), (1, i))
                z = retreat(z)

    def test_nested_lift(self):
        for i in (0, 1, cycles(2)//7, cycles(2)-1):
            z = representative(2, i)
            self.assertEqual(orbit(z), (2, i))
            for _ in range(257):
                z = advance(z)
            self.assertEqual(orbit(z), (2, i))

    def test_reject(self):
        self.assertIsNone(orbit(()))
        self.assertIsNone(orbit(LONG_TAIL))
        self.assertIsNone(orbit((2,)*36))
        z = representative(1)
        self.assertIsNone(orbit(z[:16]+(0,)*20))
        with self.assertRaises(ValueError):
            representative(1, cycles(1))
        with self.assertRaises(ValueError):
            orbit((4,))

    def test_alternating_labels(self):
        opts = dict(family=ALTERNATING)
        self.assertEqual(cycles(1, **opts), 3**26)
        self.assertEqual(representative(1, **opts), alternating_lift((2,)))
        for k in (1, 2):
            index = cycles(k, **opts)-1
            z = representative(k, index, **opts)
            self.assertEqual(orbit(z, **opts), (k, index))
            if k == 1:
                data = lap(z)
                self.assertEqual((len(z), data.slots, data.pulses), alternating_count(k))
            for _ in range(1025):
                z = retreat(z)
            self.assertEqual(orbit(z, **opts), (k, index))
        # At a block boundary this tail is moved by the first idle block.
        x = representative(1, **opts)
        t = tuple(map(int, "30310022200201223303032102"))
        z = x[:32]+t
        self.assertEqual(orbit(z, **opts), (1, 0))
        for _ in range(1024):
            z = retreat(z)
        self.assertNotEqual(z[32:], t)
        self.assertEqual(orbit(z, **opts), (1, 0))

    def test_alternating_padding(self):
        opts = dict(family=ALTERNATING)
        with self.assertRaises(ValueError):
            plan(505, **opts)
        for n in (*range(506, 20000), 10**120):
            s, padding = plan(n, **opts)
            self.assertIn(s, range(7, 16))
            self.assertTrue(all(0 <= d < 32 for d in padding[1:]))
            r = s
            for d in padding:
                r = 32*r+26+9*d
            self.assertEqual(r, n)
            _, p, m = padded_count(n, **opts)
            self.assertEqual(p, 1 << (s-1+23*len(padding)))
            self.assertEqual(m % 2, 1)
        for n in (506, 507, 514, 700, 16218, 16370):
            index = padded_cycles(n, **opts)//2
            z = padded_representative(n, index, **opts)
            self.assertEqual(len(z), n)
            self.assertEqual(padded_orbit(advance(z), **opts), index)
            self.assertEqual(padded_orbit(retreat(z), **opts), index)

    def test_padding_plan(self):
        for n in (*range(260, 10000), 10**50, 2**510+137):
            s, padding = plan(n)
            self.assertIn(s, range(7, 16))
            self.assertIn(padding[0], range(450))
            self.assertTrue(all(0 <= x < 16 for x in padding[1:]))
            r = s
            for x in padding:
                r = 16*r+20+9*x
            self.assertEqual(r, n)
            _, p, m = padded_count(n)
            self.assertEqual(p, 1 << (s-1+18*len(padding)))
            self.assertEqual(m % 2, 1)

    def test_padded_labels(self):
        for n in (260, 261, 262, 263, 264, 265, 266, 267, 268, 4153, 4250):
            index = padded_cycles(n)-1
            z = padded_representative(n, index)
            self.assertEqual(len(z), n)
            self.assertEqual(padded_orbit(z), index)
            self.assertEqual(padded_orbit(advance(z)), index)
            self.assertEqual(padded_orbit(retreat(z)), index)

    def test_loop_projection(self):
        n = 261
        _, (copies,) = plan(n)
        self.assertGreater(copies, 0)
        z = padded_representative(n, 37)
        self.assertIsNone(padded_orbit(z[:6]+((z[6]+1) % 4,)+z[7:]))
        small = z[:6]+z[6+9*copies:]
        for _ in range(513):
            z = retreat(z)
            small = retreat(small)
            self.assertEqual(z[:6]+z[6+9*copies:], small)
        self.assertEqual(padded_orbit(z), 37)


if __name__ == "__main__":
    unittest.main()
