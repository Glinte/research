from collections import Counter
from itertools import chain, product
from unittest import TestCase

from height_rows import branch, lifts, saturated
from height_window import Graph, extra_graphs, graphs
from mass_kernel_exchange import (
    _count, _first_terms,
    departures, exact_strip, exchanged_words, halving_count, height_profiles,
    heights, opposed, path_bound, preserving,
)
from orbit_lift_flow import flow
from orbit_lift_returns import return_graph


def _admitted(word, g, fixed):
    a = tuple(x for bit in word for x in (2*bit, 1))
    rows = [a]
    for _ in range(2*g-2):
        rows = [b for x in rows for b in lifts(x) if not fixed or len(b) == len(a)]
    return any(saturated(x) for x in rows)


def _period(x):
    return next(i for i in range(1, len(x)+1) if x[i:]+x[:i] == x)


class ExchangeTest(TestCase):
    def test_vertex_duality(self):
        for g in range(1, 10):
            x = height_profiles(g)
            temporal = return_graph(g)
            w = tuple(departures(a) for a in x.label)
            self.assertEqual(len(w), len(temporal))
            self.assertEqual(tuple(heights(v) for v in w), x.label)
            edges = {v: {w[j] for j in row} for v, row in zip(w, x.reverse().edges)}
            self.assertEqual(edges, {v: {u for u, f in row}
                                     for v, row in temporal.items()})
            for a, v in zip(x.label, w):
                self.assertEqual(a[-1]//2, int(v[-1] < 2*g-1))
                for k in range(1, g):
                    self.assertEqual(a[2*k-1] <= 1, v[k] >= 2*k)

    def test_exact_and_repeated_lifts(self):
        for info, y in graphs():
            g = info[0]
            if g > 7:
                break
            for fixed, x in [(False, y.determinize()), (True, exact_strip(g))]:
                a = opposed(x)
                for m in range(1, 6):
                    expected = {b for b in product((0, 1), repeat=m)
                                if _admitted(b+tuple(1-v for v in b), g, fixed)}
                    self.assertEqual(exchanged_words(*a, m), expected, (fixed, m, g))
        self.assertTrue(_admitted((0, 1), 7, False))
        self.assertFalse(_admitted((0, 1), 7, True))

    def test_ring_first_period_loss(self):
        for m in range(1, 6):
            doubled, primitive, first = Counter(), Counter(), Counter()
            for e in product((0, 1), repeat=2*m):
                z = tuple((1-u, u) for u in e)
                still_full = _period(z) == 2*m
                first_visit = True
                for t in range(1, 15):
                    z = flow(z)
                    if still_full and _period(z) < 2*m:
                        self.assertEqual(t % 2, 0)
                        self.assertEqual(_period(z), m)
                        primitive[t//2] += 1
                        still_full = False
                    if (not t % 2 and z[:m] == z[m:] and
                            all(a+b == 1 for a, b in z) and sum(b for _, b in z[:m]) % 2):
                        doubled[t//2] += 1
                        if first_visit:
                            first[t//2] += 1
                    if all(a+b == 1 for a, b in z):
                        first_visit = False
            for g in range(1, 8):
                self.assertEqual(halving_count(g, m), doubled[g], (g, m))
                self.assertEqual(halving_count(g, m, primitive=True), primitive[g], (g, m))
                self.assertEqual(halving_count(g, m, first=True), first[g], (g, m))

    def test_modular_and_primitive(self):
        m = 2**91+1
        self.assertEqual(halving_count(2, m, modulus=12), 2)
        self.assertEqual(halving_count(2, m+1, modulus=17), 0)
        self.assertEqual(halving_count(5, 2*m, modulus=3), 1)
        self.assertEqual(halving_count(5, 2*3**3*5*7, primitive=True, modulus=8), 0)
        self.assertEqual(halving_count(5, 2, primitive=True), 4)

    def test_exchange_classes(self):
        # A full shift supports all exchanges, including on long even loops.
        full = Graph((0, 1), ((0, 1), (0, 1)))
        self.assertEqual(path_bound(preserving(*opposed(full)), 9), 2**9)
        # Branching alone is insufficient if exchange changes cyclic class.
        period_two = Graph((0, 1, 0, 1), ((2, 3), (2, 3), (0, 1), (0, 1)))
        self.assertFalse(preserving(period_two, (3, 2, 1, 0)).label)
        self.assertEqual(preserving(period_two, (1, 0, 3, 2)), period_two)
        self.assertEqual(preserving(period_two, (1, 0, 3, 2), dyadic=True), period_two)
        period_three = Graph((0, 1)*3, ((2, 3),)*2+((4, 5),)*2+((0, 1),)*2)
        swap = (1, 0, 3, 2, 5, 4)
        self.assertEqual(preserving(period_three, swap), period_three)
        self.assertFalse(preserving(period_three, swap, dyadic=True).label)
        for info, x in chain(graphs(), extra_graphs()):
            self.assertFalse(preserving(*opposed(x.determinize())).label, info[0])

    def test_consecutive_doublings(self):
        x = list(branch(650))
        turns = [j for j in range(1, len(x)-1) if len(x[j+1]) > len(x[j])]
        self.assertGreaterEqual(len(turns), 4)
        for i, j in zip(turns, turns[1:]):
            d = len(x[i])
            self.assertEqual(len(x[j]), 2*d)
            e = tuple(int(a == 0) for a in x[j][::2])
            z = tuple((1-u, u) for u in e)
            for _ in range(j-i):
                self.assertEqual(_period(z), d)
                z = flow(z)
            f = tuple(int(a == 0) for a in x[i][::2])
            self.assertEqual(z, tuple((1-u, u) for u in f+f))
            self.assertEqual(sum(f) % 2, 1)
            # Restrict the transfer to this one actual walk, including the
            # 608-tick gap with an intervening period-preserving binary visit.
            profiles = [tuple(x[r][2*a % len(x[r])] for r in range(j, i+1, -1))
                        for a in range(d)]
            swap = tuple((a+d//2) % d for a in range(d))
            terms = _first_terms(profiles, tuple(enumerate(swap)))
            cycle = Graph(tuple(v[-1]//2 for v in profiles),
                          tuple(((a+1) % d,) for a in range(d)))
            count = sum(c*_count(cycle, swap, d//2, None, vertices)
                        for vertices, c in terms.items())
            expected = 0 if any(saturated(x[r]) for r in range(i+1, j)) else d
            self.assertEqual(count, expected)
