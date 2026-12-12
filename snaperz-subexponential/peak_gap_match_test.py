"""Run with python -m unittest peak_gap_match_test."""

from unittest import TestCase

from arithmetic_return_family import inverse_sweep
from defect_front import front
from peak_gap_match import (contact, glue, incoming, lift, match, matched_lap,
                            portal_entry, position, split)
from peak_gap_portal_test import orbit
from snaperz import states, sweep


class MatchTest(TestCase):
    def test_intervals(self):
        for d in range(2, 10):
            for y in states(d):
                self.assertEqual(incoming(y), position(inverse_sweep(y)) >= position(y))
                if not incoming(y):
                    continue
                edge = match(y)
                z = edge.target
                self.assertEqual(match(z), type(edge)(y, edge.steps, edge.terminal, edge.gap))
                self.assertEqual(glue(glue(z)), z)
                x = lift(y, 1)
                visits = peak = 0
                for t in range(edge.steps):
                    visits += x[-1]
                    w, g = split(x)
                    if front(y) is None:
                        self.assertIsNone(front(w))
                    peak = max(peak, g)
                    if t:
                        self.assertFalse(g == 1 and incoming(w))
                    x = sweep(x)
                self.assertEqual((visits, peak), (edge.terminal, edge.gap))
                self.assertEqual(x, lift(contact(z), 0))
                self.assertEqual(sweep(x), lift(glue(z), 1))
                self.assertEqual(edge.gap == d, y == portal_entry(d))

    def test_portal(self):
        for d in range(2, 70):
            y = portal_entry(d)
            e = match(y)
            extra = 0 if d%2 else (1 if d%4 else 3)
            self.assertEqual(e.target, y)
            self.assertEqual(e.gap, d)
            self.assertEqual(e.terminal, 2*(d-1))
            self.assertEqual(e.steps, 2*(d-1+extra))

    def test_canonical(self):
        for n in range(3, 26):
            m = matched_lap(n)
            rows = list(orbit(n, n))
            self.assertEqual(m.period, len(rows))
            self.assertEqual(m.terminal, sum(x[-1] for x in rows))
            self.assertEqual(m.max_last_gap, max(split(x)[1] for x in rows))
            self.assertEqual(m.matches + m.glues,
                             sum(g == 1 and incoming(y) for y, g in map(split, rows)))
