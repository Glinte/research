from collections import Counter
from itertools import product
import unittest

from prime_slices import prime
from snaperz import catalan_number, states, sweep
from terminal_cut_series import Profile, left_polynomial, right_terms, series
from terminal_profile import cut
from terminal_word_series import forests


def trace(x, t):
    cuts = [cut(x)]
    for _ in range(t):
        x = sweep(x)
        cuts.append(cut(x))
    return Profile.from_cuts(cuts)


def left(x, jumps):
    for d in jumps:
        x = sweep(x)
        if bool(x and x[-1]) != (d < 0):
            return False
        x = x[:-1] if d < 0 else x+(1,)*d
    return True


def right(v, copies, jumps):
    if not v and not copies[0]:
        return False
    for i, d in enumerate(jumps):
        if d < 0:
            v = sweep((1,)+v)
        else:
            x = sweep(prime(v)+(1,)*copies[i])
            if x[-1] != copies[i+1]:
                return False
            flag, delta = cut(x)
            if delta != d:
                return False
            p = x[d:len(x)-flag]
            v = () if p == (1,) else (p[0]-1,)+p[1:-1]
    return True


class CutSeriesTest(unittest.TestCase):
    def test_literal_profiles(self):
        for t in range(5):
            data = [Counter(trace(x, t) for x in states(n)) for n in range(2, 11)]
            for p in set().union(*data):
                result = series(p)
                self.assertEqual((result.count(0), result.count(1)), (0, 0))
                for n, c in enumerate(data, 2):
                    self.assertEqual(result.count(n), c[p], (p, n))

    def test_mixed(self):
        rows = [list(states(n)) for n in range(7)]
        for jumps in product((-1, 0, 1, 2), repeat=3):
            for lower in (0, 1):
                p = Profile((lower,)*4, jumps)
                q = left_polynomial(p)
                r = right_terms(p)
                for n, words in enumerate(rows):
                    self.assertEqual(sum(left(x, jumps) for x in words),
                                     sum(c*catalan_number(n-i)
                                         for i, c in enumerate(q[:n+1])))
                    self.assertEqual(sum(right(x, p.copies, jumps) for x in words),
                                     sum(c*forests(k, n-i) for (i, k), c in r.items()))

    def test_right_flips(self):
        for bits in product((0, 1), repeat=4):
            if len(set(bits)) == 1:
                continue
            for jumps in product((-1, 0, 1, 2), repeat=3):
                if any(d == -1 and a != b for a, b, d in zip(bits, bits[1:], jumps)):
                    continue
                r = right_terms(Profile(bits, jumps))
                self.assertLessEqual(sum(r.values()), 1)
                for m in range(5):
                    self.assertEqual(r[m, 0], sum(right(v, bits, jumps)
                                                 for v in states(m)))

    def test_large_shifts(self):
        k = 1 << 200
        expected = [(1, -1, -1, -1), (0, 0, 1, -1), (0, 0, 0, 1), (0, 0, 0, 1)]
        for offset in range(8):
            j = k+offset
            p = Profile((0,)*4, (j, 0, 0))
            self.assertEqual(right_terms(p), {(j+4, 5): 1})
            self.assertEqual(left_polynomial(p), expected[offset % 4])
            self.assertEqual(series(p).count(j+5), int(offset % 4 == 0))
        self.assertEqual(right_terms(Profile((0, 1, 0), (k, 0))), {(k+1, 0): 1})
        self.assertFalse(right_terms(Profile((1, 1, 0), (-1, k))))
        self.assertFalse(right_terms(Profile((0, 1, 0), (k, k))))

    def test_minimum_and_multiple_terms(self):
        p = Profile((0,)*8, (0, 0, 1, -1, 0, 1, 0))
        self.assertEqual(left_polynomial(p), (0, 0, 0, 0, 0, 2, 1, 1))
        r = right_terms(p)
        self.assertEqual([r[i, 0] for i in range(4, 9)], [1, 2, 6, 19, 62])
        self.assertEqual(series(p).count(10), 2)

    def test_invalid(self):
        for args in [((), ()), ((2,), ()), ((1, 1), (-2,)), ((0, 1), (-1,))]:
            with self.assertRaises(ValueError):
                Profile(*args)
