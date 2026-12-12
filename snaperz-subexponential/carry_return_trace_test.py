"""Checks for the backward single-omission test."""

import unittest

from carry_return_trace import first_back, forward_bound
from colex_blocks import apply
from colex_carries import Carries
from colex_split import wall
from colex_sweep import ballot, rank, state
from snaperz import sweep


def literal(d, period, limit):
    p = list(range(d+2))
    for tick in range(1, limit+1):
        for i in range(d, 0, -1):
            if i == 1 and (tick-1) % period:
                continue
            left = p[i-1]
            if p[i+1] > left and p[i] <= left+1:
                p[i] = 2*left+1-p[i]
        if p[d] == d:
            return tick
    return None


def colex_back(m, d, limit):
    n = m+d
    word = (1,)*n
    size = ballot(n-1, n)
    reverse = tuple(i for i in range(n-1, 2, -1) if i != m)
    for tick in range(1, limit+1):
        word = state(n, (rank(apply(word, reverse))-1) % size)
        if word[-1]:
            return tick
    return None


class TraceTests(unittest.TestCase):
    def test_one_activation(self):
        for d in range(1, 43):
            for period in range(1, 59):
                got = literal(d, period, 2*d+period)
                for extra in {0, d % period, period//2, period-1, period}:
                    expected = got if got and got <= 2*d+extra else None
                    self.assertEqual(first_back(d, period, extra), expected,
                                     (d, period, extra))

    def test_full_colex(self):
        for m in range(4, 17, 2):
            period, portal = wall(m, m)
            self.assertFalse(portal)
            for d in range(1, 2*m+3):
                target = 2*(m+d-1)
                got = first_back(d, period, 2*m-2)
                self.assertEqual(got, colex_back(m, d, target))
                self.assertNotEqual(got, target, (m, d))

    def test_large_arguments(self):
        d = 10**120
        self.assertEqual(first_back(d, 100, 100), 2*d)
        self.assertIsNone(first_back(d+1, 100, 100))
        self.assertIsNone(first_back(123, d, 456))
        for args in ((1, 0, 0), (0, 4, 1), (2, 4, -1), (2, 3, 4), (2, 4, 1.0)):
            with self.assertRaises(ValueError):
                first_back(*args)

    def test_finite_certificate(self):
        self.assertEqual(forward_bound()[0], 856)
        for m in range(4, 32, 2):
            period, _ = wall(m, m)
            if period <= 4*m-4:
                for d in range(1, 2*m-1):
                    self.assertNotEqual(first_back(d, period, 2*m-2),
                                        2*(m+d-1))

    def test_counts_survive_at_some_widths(self):
        for n in (7, 11, 19):
            x = (1,)*n
            ticks = visits = 0
            while True:
                x = sweep(x)
                ticks += 1
                visits += x[-1]
                if x == (1,)*n:
                    break
            a, b = Carries(n, range(3, n-1)).count()
            self.assertEqual((ticks, visits % 2), (a, b % 2))
            self.assertNotEqual(visits, b)
