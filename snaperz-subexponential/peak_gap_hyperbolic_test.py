"""Run with python -m unittest peak_gap_hyperbolic_test."""

from unittest import TestCase

from peak_gap_hyperbolic import (CORE_STEPS, Odd, certify, code, jump, ordinary,
                                 perturb, weights)
from snaperz import sweep


class HyperbolicTest(TestCase):
    def test_certificate(self):
        self.assertEqual(certify(), 6076)

    def test_literal(self):
        x = y = ordinary(40)
        duration, _, top, one, _ = weights(40)
        self.assertEqual(sum(x), 397)
        terminals = []
        for i in range(duration):
            terminals.append(y[-1])
            y = sweep(y)
            if y == x:
                break
        self.assertEqual(y, x)
        self.assertEqual(i+1, 108224)
        self.assertEqual(terminals.count(389), top)
        self.assertEqual(terminals.count(1), one)

    def test_jump(self):
        L = 10**20
        a, b = 13, -7
        f = Odd(5, 7, 5)
        x = code(L, a, b)
        total = (0,)*5
        for _ in range(5*CORE_STEPS):
            r = f.first(x)
            x = r.target
            total = tuple(u+v for u, v in zip(total, r.weights))
        end, clocks = jump(L, a, b, 5)
        self.assertEqual(total, clocks)
        self.assertEqual(x, code(L, *end))
        self.assertEqual(end, perturb(a, b, 5))
        self.assertEqual(jump(L, 0, 0, 10**100)[1][0], 10**100*weights(L)[0])

    def test_guards(self):
        self.assertEqual(jump(4000, 1, 0, 3)[0], (-5, -8))
        with self.assertRaises(ValueError):
            jump(4000, 1, 0, 4)
        with self.assertRaises(ValueError):
            jump(4000, 1, 0, 10**100)
