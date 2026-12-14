"""Check the ramp tests with literal gates and in the free group on U,V."""

import itertools
import unittest

from arithmetic_return_family import inverse_sweep
from crossing_duality import retiming_word
from defect_front import front
import ramp_invariants as ri
from snaperz import states, sweep


class Word(tuple):
    """Letters 1 and 2, negative for their formal inverses."""

    def __mul__(self, other):
        out = list(self)
        for letter in other:
            if out and out[-1] == -letter:
                out.pop()
            else:
                out.append(letter)
        return Word(out)

    def __pow__(self, n):
        if n < 0:
            return Word(-letter for letter in reversed(self)) ** (-n)
        result = Word()
        for _ in range(n):
            result *= self
        return result

    def __truediv__(self, other):
        return self * other**-1


U, V = Word([1]), Word([2])
W = U * V


def product(x):
    out = Word()
    for c in x:
        out *= U**c * V
    return out


def w(j):
    return U**j * W * U**-j


def ramp(t, k):
    return U**t * W**k * V**t


def x(j):
    return ramp(2*j, 0)


def p(j):
    return w(2*j)**2


def q(j):
    return w(2*j+1)**2


def c(j):
    return w(2*j+1) * w(2*j)


def g(j):
    return W * w(2*j)


def left(j, s):
    return ramp(2*j, 2*s)


def right(j, s):
    return ramp(2*j-1, 2*s+1)


class TestRamps(unittest.TestCase):
    def test_inert_joints(self):
        for side in ("ordinary", "L", "R"):
            b = 1 if side == "ordinary" else 2
            choices = list(itertools.product((3, 5), (1, 2) if b == 1 else (0, 1, 2)))
            for tail in itertools.product(choices, repeat=3):
                n = ri.sufficient_units(2)
                y, z = ri.tests_at_width(side, n, tail)
                self.assertEqual(len(y), n * b)
                self.assertEqual(sweep(y), z)
                if b == 2:
                    self.assertIsNone(front(y))
                    self.assertIsNone(front(z))
                    self.assertEqual(y[0] % 2, int(side == "L"))
                age = 0
                while y[age + 1] == 1:
                    age += 1
                for _ in range(age):
                    y = inverse_sweep(y)
                self.assertEqual(y[1:17], (0,) * 16)
                self.assertGreaterEqual(y[0], 17)

    def test_small_width_erasure(self):
        for side in ("ordinary", "L", "R"):
            for tail in ((), ((3, 1),), ((3, 2),), ((3, 0),)):
                if side == "ordinary" and tail == ((3, 0),):
                    continue
                units = 7 + sum(j + (s or 1) for j, s in tail)
                y, z = ri.tests_at_width(side, units, tail, 3)
                for _ in range(50000):
                    if not y:
                        break
                    y = sweep(y)
                    if y[-1]:
                        y = y[:-1]
                self.assertFalse(y)

    def test_special_blocks(self):
        for j in range(3, 12):
            y, z = ri.block("L", j, 0)
            self.assertEqual((product(y), product(z)), (g(j) * x(j), x(j+1)))
            y, z = ri.block("R", j, 0)
            self.assertEqual((product(y), product(z)), (x(1) * x(j), g(j) * x(j)))

    def test_ratios(self):
        for j in range(-9, 10):
            self.assertEqual(ramp(j, 1) / ramp(j, 0), w(j))
            self.assertEqual(ramp(j+1, 0) / ramp(j, 0), w(j))
            self.assertEqual(ramp(j, 1) / ramp(j-1, 1), w(j))
            self.assertEqual(left(j, 0), right(j, 0))
            self.assertEqual(left(j, 1) / left(j, 0), p(j))
            self.assertEqual(right(j, 1) / right(j, 0), q(j-1))
            self.assertEqual(left(j-1, 2) / left(j-1, 1), p(j-1))
            self.assertEqual(x(j+1) / x(j), c(j))
            self.assertEqual(left(j, 1) / left(j-1, 1), p(j) * c(j-1) / p(j-1))
            self.assertEqual(g(j) * x(j) / left(j-1, 1), g(j) * c(j-1) / p(j-1))
            for s in range(-3, 4):
                self.assertEqual(left(j, s), p(j)**s * x(j))
                self.assertEqual(right(j, s), q(j-1)**s * x(j))

    def test_telescoping(self):
        image = Word()
        for j in range(1, 14):
            image = p(j-1) * c(j-2) / p(j-2) * image
            self.assertEqual(left(j-1, 1)**-1 * image, c(-1) / p(-1))

    def test_pair_factorization(self):
        for n in (2, 4, 6, 8):
            for y in states(n):
                if not y[0] % 2 or front(y) is not None:
                    continue
                out = Word()
                h = 0
                for a, b in zip(y[::2], y[1::2]):
                    i, j = (h + a - 1) // 2, (h + a + b - 2) // 2
                    out *= (p(i) if a else c(i)) / g(i) * g(j)
                    h += a + b - 2
                self.assertEqual(out, product(y))

    def test_reflection(self):
        for m in range(3, 65):
            seen = set()
            for y in ri.two_ramps(m):
                self.assertEqual(len(y), 2 * m)
                a = y[0] - 1
                self.assertEqual(y, ri.prepend_reflection(a, ri.ramp(m-a, m-a)))
                self.assertEqual(retiming_word(y), sweep(y))
                self.assertIsNone(front(y))
                self.assertNotEqual(y, ri.ramp(m, m))
                self.assertNotIn(y, seen)
                seen.add(y)
                for _ in range(a-1):
                    y = inverse_sweep(y)
                self.assertEqual(y[:2*a], ri.root(2*a))
            if m >= 30:
                self.assertGreaterEqual(len(seen), 2)
