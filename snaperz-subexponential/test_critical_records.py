from fractions import Fraction
from itertools import product
from math import comb
from random import Random
import unittest

from bulk_stationary import inverse_window
from critical_records import certify, gap_tail


def walk(word):
    h = 0
    yield h
    for x in word:
        h += x-1
        yield h


def compositions(m, k):
    if k == 1:
        yield (m,)
    else:
        for i in range(m+1):
            for tail in compositions(m-i, k-1):
                yield (i,) + tail


class CriticalRecords(unittest.TestCase):
    def test_gap_distribution(self):
        for t in range(1, 10):
            # Surviving sequences must have total strictly below t.
            p = sum(Fraction(1, 2**(t+s)) for s in range(t)
                    for w in compositions(s, t) if max(tuple(walk(w))[1:]) < 0)
            self.assertEqual(p, gap_tail(t))
            self.assertEqual(gap_tail(t-1)-p,
                             Fraction(comb(2*t-2, t-1), t*2**(2*t-1)))

    def test_small_records(self):
        for x in product(range(3), repeat=9):
            def read(i):
                self.assertTrue(-5 <= i <= 3)
                return x[5+i]
            c = certify(read, 1, 1, 3)
            # Directly check for the first pair satisfying all constraints.
            y = tuple(walk(read(-i) for i in range(6)))
            z = tuple(walk(read(i) for i in range(1, 4)))
            pairs = [(j, r) for j in range(2) for r in range(2, 4-j)
                     if y[j] == max(y[:j+1])
                     and max(y[j+1:2*j+r+1]) < y[j]
                     and z[r] == min(-y[j], z[0], z[1])-1
                     and min(z[:r]) > z[r]]
            self.assertEqual((c.left, c.right) if c else None,
                             pairs[0] if pairs else None)

    def test_local_histories(self):
        rng = Random(1973)
        seen = set()
        for _ in range(3000):
            cap, k = 20, rng.randrange(1, 6)
            b = rng.randrange(1, 5)
            x = tuple(32-rng.getrandbits(32).bit_length()
                      for _ in range(2*cap*(k+1)+1))
            offset = cap*(k+1)
            c = certify(lambda i: x[offset+i], b, k, cap)
            if c is None:
                continue
            seen.add((b, k))
            self.assertLessEqual(c.left+c.right, cap)
            self.assertEqual(c.steps, (c.left+c.right)*k)
            rows = tuple(c.trace(b))
            self.assertEqual(len(rows), c.steps+1)
            for row in rows:
                self.assertEqual(row, x[offset+1:offset+b+1])
                x = inverse_window(x.__getitem__, 1, len(x)-2)
                offset -= 1
        self.assertEqual(len(seen), 20)

    def test_edges(self):
        self.assertIsNone(certify(lambda i: 1, 1, 2, 3))
        self.assertIsNone(certify(lambda i: 0, 3, 10, 3))
        self.assertEqual(certify(lambda i: 0, 1, 2, 2).steps, 4)
        self.assertEqual(certify(lambda i: int(i == 0), 1, 5, 3).steps, 15)
        with self.assertRaises(ValueError):
            certify(lambda i: 0, 2, -1, 5)
        with self.assertRaises(ValueError):
            gap_tail(-1)


if __name__ == '__main__':
    unittest.main()
