from functools import cache
from itertools import product
from unittest import TestCase

from arithmetic_return_family import inverse_sweep
from crossing_duality import retiming_word
from snaperz import states, sweep
from terminal_opposite import (
    activation_path, assemble, counts, cuts, first_times, from_activation_path,
    piece, ring_path, split, transfer,
)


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


def uniform(x, h):
    seen = set()
    for _ in range(h+1):
        seen.update(j for j, a in enumerate(x) if a)
        x = inverse_sweep(x)
    return len(seen) == len(x)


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

    def ring_count(self, n, h):
        codes = set()
        for x in product(range(n+1), repeat=n):
            if sum(x) != n:
                continue
            code = ring_path(x, h)
            if code is None:
                continue
            self.assertNotIn(code, codes)
            codes.add(code)
            u, edges = code
            y = [None]*n
            for t, w in enumerate(edges):
                if w is None:
                    u -= 1
                else:
                    self.assertTrue(piece(w, u))
                    z = retiming_word(w+(1,))
                    for _ in range(u):
                        z = sweep(z)
                    for j, a in enumerate(z):
                        self.assertIsNone(y[(t+u+j) % n])
                        y[(t+u+j) % n] = a
                    u += len(w)
                self.assertIn(u, range(h+1))
            self.assertEqual(u, code[0])
            self.assertEqual(tuple(y), x)
        return len(codes)

    def test_walks(self):
        for h in range(7):
            m = transfer(h)
            power = [[int(i == j) for j in range(h+1)] for i in range(h+1)]
            for step in range(8+h):
                if 0 < step <= 5:
                    self.assertEqual(self.ring_count(step, h),
                                     sum(row[i] for i, row in enumerate(power)))
                if step >= h:
                    n = step-h
                    found = set()
                    for x in words(n):
                        path = activation_path(x, h)
                        self.assertEqual(path is not None, uniform(x, h))
                        if path is not None:
                            self.assertEqual(len(path), step)
                            self.assertEqual(from_activation_path(path, h), x)
                            times = first_times(x, h)
                            start = 0
                            for end in cuts(times):
                                self.assertEqual(first_times(x[start:end+1], h),
                                                 times[start:end+1])
                                start = end+1
                            found.add(path)
                    self.assertEqual(len(found), power[h][0])
                power = [[sum(a*b for a, b in zip(row, col))
                          for col in zip(*m)] for row in power]
