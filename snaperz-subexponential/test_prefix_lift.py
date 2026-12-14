"""Verify physical lifts by individual ordinary sweeps."""

import unittest

from peak_gap_terminal import slack
from prefix_lift import Lift, advance, count, start
from prefix_thresholds import Arc, arc
from snaperz import reference_count, states, sweep


def slot(x):
    a, b = sweep(x.tail)
    return 100*(1+x.surplus)+10*a+b


def permute(slot, cycle, exponent):
    if slot in cycle:
        return cycle[(cycle.index(slot)+exponent) % len(cycle)]
    return slot


def two_hidden(x, edge):
    """Conjugated slots, with the three stated local permutations."""
    i = slot(x)
    delta = slack(edge.end)
    h = edge.positive-x.surplus+delta
    if delta == 2:
        return i
    if delta == 1:
        return permute(i, (210, 300), h)
    i = permute(i, (111, 120), edge.zeros)
    i = permute(i, (210, 300), 1)
    return permute(i, (111, 201, 120, 300, 210), h)


class PrefixLiftTest(unittest.TestCase):
    def test_passages(self):
        for n in range(2, 10):
            for x in states(n):
                for m in range(2, n+1):
                    if x[m-2] < 2 or x[m-1]:
                        continue
                    source = Lift(x[:m-2], sum(x[:m])-m, x[m:])
                    edge = arc(source.label, source.surplus)
                    result = advance(source, edge)
                    y = x
                    visits = 0
                    for j in range(result.ticks):
                        self.assertEqual(y[m-1] == 0, j < edge.zeros)
                        if j:
                            self.assertFalse(y[m-2] >= 2 and not y[m-1])
                        visits += y[-1]
                        y = sweep(y)
                    self.assertEqual(result.visits, visits)
                    self.assertEqual(result.end.row(), y)
                    if n-m == 2:
                        self.assertEqual(slot(result.end), two_hidden(source, edge))

    def test_periods(self):
        for n in range(2, 26):
            expected = reference_count(n)
            for d in range(n-1):
                self.assertEqual(count(n, d), expected)

    def test_long_clocks(self):
        source = Lift((), 0, (1, 1))
        short = advance(source, Arc((), 3, 5))
        copies = 10**60
        long = advance(source, Arc((), 3+2*copies, 5+5*copies))
        self.assertEqual(short.end, long.end)
        self.assertEqual(long.visits-short.visits, 3*copies)
        self.assertEqual(long.ticks-short.ticks, 7*copies)

    def test_one_label(self):
        origin = start(19)
        v = origin.label
        for s in range(3):
            self.assertEqual(arc(v, s), Arc(v, 31, 436+s))
        middle = advance(origin, arc(v, 2))
        self.assertEqual(middle.end, Lift(v, 0, (2, 0)))
        self.assertEqual(advance(middle.end, arc(v, 0)).end, origin)
        self.assertEqual(count(19)['period'], 936)
