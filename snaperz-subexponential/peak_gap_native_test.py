"""Small checks of primitive profiles and the native suppression bound."""

from math import gcd, lcm
import unittest

from controlled_peak import positions
from defect_front import front
from peak_gap_native import count, period_bound
from period64_code import Program
from snaperz import states, sweep
from two_cut import contacts


def reference(x):
    y = x
    rows = []
    mask = visits = 0
    while True:
        rows.append(positions(y)[1::2])
        y = sweep(y)
        mask |= contacts(y)
        visits += y[-1]
        if x == y:
            break
    if mask != (1 << (len(x)+1))-1:
        return None
    periods, pairs = [], []
    for w in zip(*rows):
        d = next(k for k in range(1, len(w)+1) if w[k:]+w[:k] == w)
        periods.append(d)
        pairs.append(sum(w[t] == w[t-1] for t in range(d))//2)
    return len(rows), visits, tuple(periods), tuple(pairs)


class NativeBudgetTest(unittest.TestCase):
    def test_brute(self):
        for n in range(2, 11, 2):
            for x in states(n):
                if front(x) is not None:
                    continue
                want = reference(x)
                if want is None:
                    self.assertIsNone(count(x, 100))
                    continue
                p, v, periods, pairs = want
                r = max(pairs)
                got = count(x, r)
                self.assertEqual((got.period, got.terminal, got.rank_periods, got.pairs), want)
                self.assertEqual(lcm(*periods), p)
                self.assertLessEqual(p, period_bound(n, r))
                if r:
                    self.assertIsNone(count(x, r-1))
                    self.assertLessEqual(max(got.growth()), 3*r)
                    for a, b in zip(periods, periods[1:-1]):
                        self.assertLessEqual(a//gcd(a, b), r)
        self.assertIsNone(count((1, 1, 2, 0), 100))

    def test_hidden(self):
        x = (3,1,1,1,1,1,0,4,0,0,0,2,0,0,3,1,0,0,1,3,0,0,1,1,1,1)
        got = count(x, 374)
        self.assertEqual(got.period, 1484)
        self.assertEqual(got.rank_periods, (1484,)*12 + (742,))
        self.assertEqual(got.pairs, (374,190,248,282,301,277,266,284,220,201,76,12,0))
        self.assertIsNone(count(x, 373))

    def test_pumps(self):
        for m in (2, 4):
            for word in ("", "0", "1", "a", "00a11"):
                p = Program.literal(word, exit_width=m)
                x = p.state()
                z = count(x, 16)
                self.assertEqual((z.period, z.terminal), (64, p.terminal(0, 64)))
                self.assertEqual(max(z.pairs), 16)
                self.assertIsNone(count(x, 15))


if __name__ == "__main__":
    unittest.main()
