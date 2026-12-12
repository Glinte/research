"""Cross-check recursive covers against individual physical sweeps."""

import itertools
import unittest

from controlled_peak import positions
from rank_cover import ROOT, Cover, Span, band, contacts, step
from snaperz import reference_count, states, sweep


def physical(x):
    """Allow surplus zeros and gaps larger than the particle count."""
    row = [0] * (x[-1] + len(x) + 1)
    for site in x:
        row[site] += 1
    return tuple(i for i, a in enumerate(sweep(row)) for _ in range(a))


def literal(x, ticks, target=None, mask=None):
    seen = parity = 0
    peak = -1
    root = False
    for t in range(1, ticks+1):
        parity ^= 1 << x[-1]
        y = physical(x)
        now = contacts(y)
        stop = (target == ROOT and y[-1] == 0 or
                target is not None and target >= 0 and y[-1] >= target)
        if t == ticks or stop or mask is not None and (seen | now) & mask == mask:
            return Span(t, x, y, seen, peak, root, parity)
        seen |= now
        peak = max(peak, y[-1])
        root |= not y[-1]
        x = y


class CoverTests(unittest.TestCase):
    def test_sites_and_thresholds(self):
        solver = Cover(1)
        for n in range(1, 8):
            for row in states(n):
                x = tuple(positions(row))[:n]
                self.assertEqual(step(x), physical(x))
                for h in [None, ROOT, *range(n+1)]:
                    self.assertEqual(solver.query(x, 19, h), literal(x, 19, h))
        self.assertGreater(solver.work.races, 0)
        self.assertGreater(solver.work.shortcuts, 0)

    def test_parked(self):
        # Subqueries can have holes between independent factors.
        solver = Cover(2)
        for tail in itertools.combinations_with_replacement(range(8), 4):
            x = (0,) + tail
            for h in (None, ROOT, 3, 5, 8):
                self.assertEqual(solver.query(x, 27, h), literal(x, 27, h))

    def test_covers_and_powers(self):
        solver = Cover(2)
        for n in range(2, 20):
            self.assertEqual(solver.packed(n), reference_count(n))
        for x, powers in solver.cache.items():
            first = powers[0]
            self.assertEqual(first, literal(x, first.ticks, mask=band(len(x), 2)))
            self.assertFalse(band(len(x), 2) & ~(first.seen | contacts(first.end)))
            for jump in powers[1:]:
                self.assertEqual(jump, literal(x, jump.ticks))

    def test_large_horizon(self):
        for m in (1, 3):
            solver = Cover(m)
            q = 2**1100+37
            x = (0, 0, 4, 4)
            self.assertEqual(solver.query(x, 2*q+1, 6),
                             Span(2*q+1, x, (0, 1, 4, 5), 10, 5, False, 32))

    def test_packed(self):
        for m in (1, 2, 4, 8):
            solver = Cover(m)
            for n in range(1, 29):
                self.assertEqual(solver.packed(n), reference_count(n))
            if m == 2:
                self.assertGreater(solver.work.retries, 0)

    def test_validation(self):
        for v in (0, -1, 1.5, True):
            with self.assertRaises(ValueError):
                Cover(v)
        solver = Cover()
        for x in ((), (1,), (0, -1), (0, 1, 0)):
            with self.assertRaises(ValueError):
                solver.query(x, 7)
        with self.assertRaises(ValueError):
            solver.query((0,), 0)
        with self.assertRaises(ValueError):
            solver.query((0,), 7, -2)
        with self.assertRaises(ValueError):
            solver.packed(0)
