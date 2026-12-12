"""Run with python -m unittest peak_gap_portal_test."""

from unittest import TestCase

from crossing_duality import retiming_word
from eroding_prefix import erase_step
from peak_gap_portal import (pair_path, partner, portal, possible_time,
                             short_walls, terminal_return)
from reverse_erasure import dual
from snaperz import states, sweep


def orbit(k, mass):
    root = (mass,) + (0,) * (k - 1)
    x = root
    while True:
        yield x
        x = sweep(x)
        if x == root:
            break


class PortalTest(TestCase):
    def test_midpoint(self):
        hits = 0
        for k in range(2, 14):
            x = (1,) * (k - 1)
            h = first = 0
            while x:
                y = erase_step(x)
                h += 1
                if len(y) < len(x) and not first:
                    first = h
                x = y
            for mass in range(k, k + 16):
                b = mass - k + 1
                x, z = partner(k, mass), portal(k, mass)
                self.assertEqual(retiming_word(x), z)
                rows = list(orbit(k, mass))
                p = len(rows)
                self.assertEqual(rows[mass-1], (1,) * (k-1) + (b,))
                t = possible_time(k, mass, p)
                self.assertEqual(t is not None and rows[t] == x, z in rows)
                self.assertEqual(x in rows, z in rows)
                if k >= 6 and z in rows:
                    hits += 1
                    self.assertGreaterEqual(p, 2*h + mass + k - 3)
                    self.assertGreaterEqual(p, mass + 3*k - 5 + 2*first)
        self.assertGreater(hits, 0)

    def test_wall_formulas(self):
        for k in (*range(2, 10), 17):
            for b in (*range(1, 25), 90, 271):
                m = b + k - 1
                rows = list(orbit(k, m))
                self.assertEqual(short_walls(k, m), (len(rows), portal(k, m) in rows))

    def test_section(self):
        for r in range(1, 9):
            for x in states(r):
                for b in (1, 2):
                    v, t = terminal_return(x, b)
                    self.assertEqual(terminal_return(dual(v), b), (dual(x), t))
                    a = x + (b, 2-b)
                    for j in range(t):
                        if j:
                            self.assertLess(sum(a[-2:]), 2)
                        self.assertEqual(a[-1], 2-b)
                        a = sweep(a)
                    self.assertEqual(a, v + (3-b, b-1))

    def test_pair_path(self):
        for n in range(3, 25):
            q = pair_path(n)
            rows = list(orbit(n, n))
            self.assertEqual(q.period, len(rows))
            self.assertEqual(q.present, portal(n, n) in rows)
            self.assertEqual(q.terminal_visits, sum(x[-1] for x in rows))
            self.assertEqual(2 * q.queries, sum(sum(x[-2:]) == 2 for x in rows))
