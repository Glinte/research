import unittest
from fractions import Fraction

from divider_growth_access import (
    TAIL,
    _read,
    _tails,
    count,
    digit,
    prefix,
    site,
    visits,
)
from divider_growth_clock import certificate
from divider_order import pulses
from frontier_divider import ages, retreat, state


def build(k):
    z = ()
    for _ in range(k):
        z = tuple(x for a in z for x in (2,)*7+(a,))+TAIL
    return z


class AccessTests(unittest.TestCase):
    def test_constant_idle_counts(self):
        rows = certificate(TAIL)
        self.assertEqual([a for _, a, _ in rows], [4]*8)
        self.assertEqual([b for _, _, b in rows], [5, 6]+[4]*6)

    def test_prefix(self):
        for k in range(3):
            z = build(k)
            p, w = list(pulses(z))[-1]
            self.assertEqual(count(k), (len(z), p, w.bit_count()))
            for t in (0, 1, 63, 64, 65, p, p+73, -7, -p, -3*p-21, 100000):
                q, r = divmod(t, p)
                expected = q*w.bit_count()+(w & ((1 << r)-1)).bit_count()
                self.assertEqual(prefix(k, t), (expected, w >> r & 1))

    def test_local_discrepancy(self):
        for density in (Fraction(32, 509), Fraction(35, 512)):
            for bit in (0, 1):
                values = {}
                for j, pair in enumerate(_tails()):
                    for r, (_, h, _) in enumerate(pair[bit]):
                        v = (j >= 1)+2*(j >= 2)-Fraction(3*j, 8)
                        values[j, r] = v+h-density*r
                self.assertEqual(min(values.values()), -30*density)
                self.assertEqual(max(values.values()), Fraction(25, 4)-10*density)
                self.assertEqual(values[0, 30], min(values.values()))
                self.assertEqual(values[2, 10], max(values.values()))

    def test_discrepancy(self):
        width = Fraction(0)
        for k in (1, 2):
            _, p, m = count(k)
            width = 3*width/8+Fraction(25, 4)+Fraction(20*m, p)
            _, w = list(pulses(build(k)))[-1]
            hi = lo = offset = run = gap = 0
            for x in w.to_bytes(p//8, "little"):
                for b in range(8):
                    hit = x >> b & 1
                    offset += p*hit-m
                    lo = min(lo, offset)
                    hi = max(hi, offset)
                    run = 0 if hit else run+1
                    gap = max(gap, run+1)
            self.assertEqual(Fraction(hi-lo, p), width)
            self.assertEqual(gap, 76)

    def test_age(self):
        z = build(2)
        for t in range(512):
            if t % 7 == 0 or t in (63, 64, 127, 128, 511):
                for j, pair in enumerate(zip((3,)+z, ages(z+(0,)))):
                    self.assertEqual(_read(2, j, t), pair)
            z = retreat(z)

    def test_sites(self):
        for k in range(3):
            z = build(k)
            for t in range(10):
                for h in (0, 1, 55):
                    word = state(z, h)
                    clock = 56*t-h
                    got = tuple(site(k, i, clock) for i in range(len(word)))
                    self.assertEqual(got, word)
                    self.assertEqual(visits(k, clock, clock+1), word[-1])
                z = retreat(z)

    def test_huge_width(self):
        k = 333
        n, p, m = count(k)
        t = 937-(1 << 2500)
        self.assertEqual(prefix(k, p), (m, prefix(k, 0)[1]))
        self.assertEqual(prefix(k, t+1)[0]-prefix(k, t)[0], prefix(k, t)[1])
        self.assertEqual(visits(k, t, t+56*p), 6*m)
        self.assertEqual(visits(k, t, t+1), site(k, 12*n+11, t))
        for j in (1, n//5, n-11, n):
            self.assertEqual(digit(k, j, t+1),
                             (digit(k, j, t)-(digit(k, j-1, t) == 3)) % 4)
            self.assertEqual(site(k, j, t+56*p), site(k, j, t))


if __name__ == "__main__":
    unittest.main()
