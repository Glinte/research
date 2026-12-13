"""Conjugacy on arbitrary words, including deficient and binary masses."""

from itertools import accumulate, product
import unittest

from arithmetic_return_family import Family
from carry_return_openings import retime as tree, scan
from carry_return_removal import (collision, conjugacy, decode, delta, encode,
                                  restore, retime, step)
from carry_return_turn import drain, undo
from frontier_rotation import carry
from snaperz import states, sweep


class RemovalTests(unittest.TestCase):
    def test_scans_and_heights(self):
        for n in range(1, 6):
            for x in product(range(4), repeat=n):
                y = retime(x)
                self.assertEqual(restore(y), x)
                self.assertEqual(retime(scan(x)), sweep(y))
                self.assertEqual(delta(x), drain(x)[0])
                self.assertEqual(decode(encode(x)), x)
                v = x
                for _ in range(n-1):
                    v = undo(v)
                for h in range(1-n, sum(x)):
                    for i, (a, b) in enumerate(zip(accumulate(v), accumulate(y)), 1):
                        self.assertEqual(a > h+i, b > h+i)
                    v = scan(v)
        for n in range(1, 9):
            for x in states(n):
                self.assertEqual(retime(x), tree(x))

    def test_family(self):
        for n in range(1, 5):
            for x in product(range(4), repeat=n):
                self.assertEqual(collision(x[0], x[1:]), carry(x[0], x[1:]))
                if x[0]:
                    for d, q in ((0, 0), (1, 3), (3, 1), (7, 5)):
                        y, t = step(x, d, q)
                        self.assertEqual((conjugacy(y), t),
                                         Family(d, q).step(conjugacy(x)))

    def test_binary_mass(self):
        a = 10**120
        x = (a, 2, 0, a+1, 1, 3, 0)
        self.assertEqual(restore(retime(x)), x)
        self.assertEqual(decode(encode(x)), x)
        self.assertEqual(collision(a, x), carry(a, x))
        y, t = step(x, 31, 435)
        self.assertEqual((conjugacy(y), t), Family(31, 435).step(conjugacy(x)))


if __name__ == "__main__":
    unittest.main()
