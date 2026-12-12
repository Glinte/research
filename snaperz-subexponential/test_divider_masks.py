import unittest
from itertools import product
from random import Random

from arithmetic_return_family import inverse_sweep
from divider_masks import (
    constant_digit,
    constant_shift,
    constant_site,
    cycles,
    lap,
    mask_count,
    physical,
    rank,
    site_counts,
    unrank,
    visits,
)
from frontier_divider import lap as direct
from frontier_divider import state
from snaperz import sweep


def forward(z, q):
    return tuple((b-(j == 0 or z[j-1] == q-1)) % q for j, b in enumerate(z))


class MaskTests(unittest.TestCase):
    def test_domain(self):
        for q, size in [(2, 8), (3, 6), (4, 6), (5, 5)]:
            for r in range(size+1):
                c, p = cycles(r, q)
                supported = 0
                for z in product(range(q), repeat=r):
                    v = rank(z, q)
                    if v is None:
                        continue
                    supported += 1
                    index, phase, shift = v
                    self.assertLess(index, c)
                    self.assertLess(phase, p)
                    self.assertEqual(z, unrank(r, index, phase, q))
                    self.assertEqual(forward(z, q), unrank(r, index, phase+1, q))
                    k = mask_count(r, shift+1, q)-mask_count(r, shift, q)
                    self.assertEqual(k, not z or z[-1] == q-1)
                self.assertEqual(supported, p*c)

    def test_primitive(self):
        for r in range(7):
            c, p = cycles(r)
            for i in range(c):
                self.assertEqual(lap(r), direct(unrank(r, i, 0)))
                self.assertEqual(lap(r).slots, p)

    def test_uniform(self):
        rng = Random(193)
        for q in (2, 3, 4, 5, 13):
            for r in (3, 9, 73, 127):
                for b in range(q):
                    i, phase, _ = rank((b,)*r, q)
                    for t in (0, 1, -13, rng.getrandbits(256)):
                        z = unrank(r, i, phase+t, q)
                        self.assertEqual(z, tuple(constant_digit(j, b, t, q)
                                                  for j in range(1, r+1)))

    def test_sites(self):
        rng = Random(493)
        for r in (0, 1, 5, 13, 35):
            for b in range(4):
                z = (b,)*r
                i, p, shift = rank(z)
                x = state(z)
                self.assertEqual(x, physical(r, i, p, 0))
                self.assertEqual((shift-constant_shift(r, b)) % lap(r).slots, 0)
                for t in (0, 54, -351, rng.getrandbits(1400)):
                    x = physical(r, i, p, t)
                    self.assertEqual(x, tuple(constant_site(r, b, l, t) for l in range(len(x))))
                    self.assertEqual(sweep(x), physical(r, i, p, t+1))
                    self.assertEqual(inverse_sweep(x), physical(r, i, p, t-1))

    def test_visits(self):
        for r, index in [(0, 0), (1, 0), (3, 2), (6, 18), (13, 120)]:
            start = -927
            stop = 1210
            phase = 317
            z = unrank(r, index, phase)
            shift = rank(z)[2]
            x = physical(r, index, phase, start)
            total = 0
            for t in range(start, stop):
                total += x[-1]
                x = sweep(x)
                if t % 41 == 0:
                    self.assertEqual(total, visits(r, shift, start, t+1))
            self.assertEqual(total, visits(r, shift, start, stop))

    def test_histograms(self):
        rng = Random(10)
        for _ in range(300):
            r = rng.randrange(50)
            b = rng.randrange(4)
            i = rng.randrange(12*(r+1))
            s = rng.randrange(-2000, 2000)
            t = s+rng.randrange(1, 800)
            hist = [0]*7
            for v in range(s, t):
                hist[constant_site(r, b, i, v)] += 1
            self.assertEqual(tuple(hist), site_counts(r, b, i, s, t))
        r = 2**65+237
        s, t = -(1 << 209), 2**311+1234
        for b in range(4):
            h = site_counts(r, b, 12*r+11, s, t)
            self.assertEqual(h[1], visits(r, constant_shift(r, b), s, t))
            self.assertEqual(h[0]+h[1], t-s)
            self.assertEqual(sum(site_counts(r, b, 5*r, s, t)), t-s)

    def test_binary_inputs(self):
        r = (1 << 511)+237
        s = 1 << 2048
        data = lap(r)
        for b in range(4):
            h = constant_shift(r, b)
            self.assertEqual(visits(r, h, -s, data.period*s-s), data.visits*s)
            for i in (0, 2*r, 12*r+11):
                self.assertEqual(constant_site(r, b, i, s),
                                 constant_site(r, b, i, s+data.period))


if __name__ == '__main__':
    unittest.main()
