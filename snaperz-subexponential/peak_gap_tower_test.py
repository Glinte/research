"""Run with python -m unittest peak_gap_tower_test."""

from unittest import TestCase

from mass_prefix import project
from peak_gap_tower import (Piece, _compress, _first_mismatch, _primitive,
                            _transmit, tower_count)
from snaperz import states, sweep
from two_cut import contacts


def lap(x):
    rows = []
    while True:
        x = sweep(x)
        rows.append(x)
        if sweep(x) == rows[0]:
            return rows


def num_pieces(w, p):
    cost = [0]
    for stop in range(1, len(w)+1):
        cost.append(1+min(cost[start] for start in range(stop)
                          if any(w[start:stop] == (w[start:min(start+h, stop)] *
                                                   (stop-start))[:stop-start]
                                 for h in range(1, p+1))))
    return cost[-1]


def literal(x, k, p, cap):
    """Independent projected-orbit graph for short sources."""
    reachable = {}
    for j in range(1, len(x)+1):
        row = lap(project(x, j))
        mask = 0
        for y in row:
            mask |= contacts(y)
        if mask != (1 << (j+1))-1:
            continue
        w = ''.join(str(v[-1]) for v in row)
        d = (w+w).find(w, 1)
        if j != len(x) and num_pieces(w[:d], p) > cap+1:
            continue
        if j == 1 or any(j-i <= k and len(row) % len(low) == 0 and
                         all(project(v, i) == low[t % len(low)] for t, v in enumerate(row))
                         for i, low in reachable.items()):
            reachable[j] = row
            if j == len(x):
                return row, d
    return None


class TowerTest(TestCase):
    def test_graph(self):
        for n in range(1, 8):
            for x in states(n):
                for args in [(3, 1, 2), (5, 3, 1), (6, 1, 100)]:
                    a = literal(x, *args)
                    t = tower_count(x, *args)
                    if a is None:
                        self.assertIsNone(t)
                        continue
                    rows, d = a
                    self.assertEqual((t.period, t.terminal_period), (len(rows), d))
                    for time in (0, 3, 10007):
                        self.assertEqual(t.at(time), rows[(time-1) % len(rows)])
                        q, r = divmod(time, len(rows))
                        self.assertEqual(t.visits(time), q*sum(v[-1] for v in rows)
                                         + sum(v[-1] for v in rows[:r]))

    def test_period_alias(self):
        x = (1, 1, 2, 1, 1, 0, 1, 2, 1, 1, 1, 0)
        t = tower_count(x, 11, 1, 0)
        self.assertEqual((t.period, t.terminal_period), (146, 73))
        self.assertNotEqual(t.at(73), x)

    def test_two_gains(self):
        x = (5, 0, 0, 2, 0, 0, 1, 0, 2, 0, 1, 2, 0, 3, 1, 0, 0, 1, 1, 1, 1, 2,
             1, 1, 0, 1)
        t = tower_count(x, 9, 1, 2)
        self.assertEqual([(v.width, v.period) for v in t.levels],
                         [(1, 1), (9, 35), (17, 105), (26, 525)])
        self.assertEqual(t.visits(525), 461)
        rows = lap(x)
        self.assertEqual(len(rows), 525)
        for time in (13, -10**40-1, 10**80+987):
            self.assertEqual(t.at(time), rows[(time-1) % 525])

    def test_large_pieces(self):
        h = 10**120
        w = (Piece((0,), h), Piece((1,), 4))
        self.assertEqual(_first_mismatch(w, 1), h-1)
        self.assertEqual(_first_mismatch(w, 1, h), h+3)
        self.assertEqual(_compress(w, 1, 1), w)
        self.assertIsNone(_compress(w, 1, 0))
        self.assertEqual(_primitive(5*w, (5,)), w)
        y = (1, 2, 0)
        end, out, mask = _transmit(y, Piece((0,), h))
        self.assertEqual((end, out, mask), (y, Piece((1, 0), h), 15))

    def test_packed(self):
        for n in range(5, 20):
            self.assertIsNone(tower_count((n,)+(0,)*(n-1), n-2, 3, 5))
