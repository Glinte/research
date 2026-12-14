from functools import cache
from itertools import product
from unittest import TestCase

from arithmetic_return_family import inverse_sweep
from snaperz import states
from terminal_opposite import assemble, counts, piece, split


@cache
def words(n):
    return tuple(states(n))


@cache
def pieces(n, u):
    return tuple(x for x in words(n) if piece(x, u))


def covered(x, u):
    inactive = set(range(len(x)))
    for t in range(u+len(x)):
        inactive = {j for j in inactive if not x[j]}
        if not inactive:
            return True
        if min(inactive)+u == t:
            return False
        x = inverse_sweep(x)
    return not inactive


class OppositeTest(TestCase):
    def test_tables(self):
        for u in range(5):
            w, p = counts(9, u)
            for n in range(10):
                self.assertEqual(w[n], sum(covered(x, u) for x in words(n)))
                if n < 9:
                    self.assertEqual(p[n], len(pieces(n, u)))
        self.assertEqual(counts(9)[0], [1, 1, 2, 4, 8, 18, 40, 92, 214, 504])

    def test_bijection(self):
        for u in range(4):
            for n in range(1, 9):
                seen = {}
                for x in words(n):
                    code = split(x, u)
                    self.assertEqual(code is not None, covered(x, u))
                    if code is None:
                        continue
                    self.assertEqual(assemble(code, u), x)
                    self.assertNotIn(code, seen)
                    self.assertTrue(all(w in pieces(len(w), a) for a, w in code))
                    seen[code] = x
                expected = 0
                for a in range(u+1):
                    for r in range(n):
                        expected += len(pieces(r, a))*sum(
                            covered(x, a+r) for x in words(n-r-1))
                self.assertEqual(len(seen), expected)

    def test_concatenation(self):
        left = [split(x) for x in words(5) if covered(x, 0)]
        for a, b in product(left, repeat=2):
            self.assertEqual(split(assemble(a+b)), a+b)
