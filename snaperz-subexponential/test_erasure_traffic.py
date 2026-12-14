"""Finite identities for the two directions of the erasure traffic proof."""

from collections import defaultdict
from itertools import product
import unittest

from erasure_polynomials import insert
from queue_cycles import drive
from reverse_erasure import dual
from snaperz import states
from test_erasure_law import coverage, move


def run(x, inputs):
    outputs = []
    for a in inputs:
        x, b = move(x, a)
        outputs.append(b)
    return x, tuple(outputs)


class ErasureTrafficTest(unittest.TestCase):
    def test_likelihood_coefficients(self):
        # Compare (2) coefficientwise after dividing by pi_z(b).
        for t in range(11):
            erasing = set()
            for n in range(t+1):
                for x in states(n):
                    if not run(x, (0,)*t)[0]:
                        self.assertTrue(coverage(x, t))
                        erasing.add(x)
            endpoints = defaultdict(set)
            for inputs in product(range(2), repeat=t):
                x, b = run((), inputs)
                self.assertEqual(len(x), sum(inputs)-sum(b))
                y = dual(x)
                self.assertEqual(run(y, b[::-1]), ((), inputs[::-1]))
                self.assertFalse(run(y, (0,)*(t-sum(b)))[0])
                self.assertIn(y, erasing)
                self.assertNotIn(y, endpoints[b])
                endpoints[b].add(y)
            self.assertEqual(endpoints[(0,)*t], erasing)

    def test_record_selectors(self):
        # These identities equate the empirical counts before any tail bounds.
        h = 8
        for n in range(9):
            for x in states(n):
                v = drive(x, (0,)*(h+1))
                for a in range(2):
                    y, b = move(x, a)
                    u = drive(y, (0,)*h)
                    self.assertEqual(u, insert(v[:-1]) if a else v[1:])
                    self.assertEqual(b, (1-a)*v[0])
                    if b:
                        self.assertEqual((1,)+u, v)
