import unittest

from peak_gap_active import closed
from peak_gap_code import decode
from snaperz import sweep
from wall_kernels import (
    FINITE,
    Run,
    capacity,
    certificate,
    complete,
    exceptional_prefix,
    runs,
)
from wall_stacks import Stacks


def direct(h, a, limit):
    y = (1,)*h+(a,)
    first = start = None
    for t in range(limit):
        z = sweep(y)
        if y[-1] and not z[-1]:
            if first is not None:
                return Run(first, start, y[-1], t)
            first = t
        if not y[-1] and z[-1]:
            start = t+1
        y = z
    raise AssertionError("test horizon too small")


class KernelTest(unittest.TestCase):
    def test_certificate(self):
        certificate()

    def test_laps(self):
        for h in range(1, 36):
            for a in range(1, 15):
                ans = complete(h, a)
                self.assertEqual(ans._replace(offset=0), direct(h, a, 3000))
        for h, a in [(18, 430), (20, 418), (24, 395), (24, 405), (32, 1408),
                     (32, 1421), (32, 1422), (36, 419), (48, 1), (49, 434),
                     (96, 4413), (96, 4414)]:
            ans = complete(h, a)
            self.assertEqual(ans._replace(offset=0), direct(h, a, 6000))
        self.assertEqual(runs(64, 366325), Run(435, 451, 366325, 366775))

    def test_addresses(self):
        s = Stacks()
        for h in range(1, 15):
            i = s.turn((0,)*(h-1))
            for a in range(1, 6):
                m = h+a
                ans = complete(h, a)
                j, d = s.outside(m, i)
                b, g = s.birth(j)
                self.assertEqual((d, m-b+1, g), (ans.outside, ans.pile, ans.free))

    def test_finite(self):
        for h in FINITE:
            words = {decode((1,)*h)}
            if h == 7:
                words.add((1,)*7)
            self.assertTrue(closed(words))
        for h in range(1, 70):
            self.assertEqual(capacity(h) is None, h in FINITE)

    def test_binary(self):
        h = 2**4000
        self.assertEqual(runs(h, h), Run(435, 451, 4413, 4863))
        self.assertEqual(runs(h+15, h), Run(0, 32, 1, 32))
        self.assertEqual(runs(h+2, 430).offset, 1)
        self.assertEqual(runs(h+8, 390).offset, 15)
        self.assertEqual(runs(16, h), Run(435, 467, h, h+901))
        for h, a in [(0, 1), (1, 0), (1, True), (2.0, 1)]:
            with self.assertRaises(ValueError):
                runs(h, a)
        with self.assertRaises(ValueError):
            exceptional_prefix(7, 1)


if __name__ == "__main__":
    unittest.main()
