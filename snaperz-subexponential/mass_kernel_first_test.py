from collections import Counter
from itertools import product
from random import Random
from unittest import TestCase

from carry_return_resets import transfer, viable
from height_window import Graph
from mass_kernel_exchange import heights
from mass_kernel_first import StripCounts, _determinant
from mass_kernel_saturation import components
from orbit_lift_flow import flow
from orbit_lift_returns import _determinant as newton
from orbit_lift_returns import _trace, first_series, return_graph


def _direct(d, limit):
    balanced, first, losses = Counter(), Counter(), Counter()
    for e in product((0, 1), repeat=d):
        full = all(e[i:]+e[:i] != e for i in range(1, d))
        z = tuple((1-b, b) for b in e)
        seen = False
        sent = 0
        for t in range(1, 2*limit+1):
            sent += z[0][0]
            z = flow(z)
            if any(u+v != 1 for u, v in z):
                continue
            if t % 2 == 0:
                g = t//2
                if sent == g:
                    balanced[g] += 1
                if not seen:
                    first[g] += 1
                m = d//2
                if z[:m] == z[m:] and sum(v for u, v in z[:m]) % 2:
                    for primitive, earliest in product((False, True), repeat=2):
                        if (full or not primitive) and (not seen or not earliest):
                            losses[g, primitive, earliest] += 1
            seen = True
    return balanced, first, losses


class FirstTest(TestCase):
    @classmethod
    def setUpClass(cls):
        cls.counter = StripCounts()

    def test_sparse_determinant(self):
        random = Random(53)
        for n in range(9):
            for _ in range(32):
                graph = Graph((0,)*n, tuple(tuple(j for j in range(n) if random.randrange(3))
                                            for i in range(n)))
                self.assertEqual(_determinant(graph), newton(
                    {i: [(j, 0) for j in row] for i, row in enumerate(graph.edges)}))
        graph = Graph((0,)*13, tuple((i,) for i in range(13)))
        self.assertEqual(_determinant(graph), newton({i: [(i, 0)] for i in range(13)}))

    def test_catalogue(self):
        c = self.counter
        self.assertEqual(len(c.strips), 52)
        direct = {d: _direct(d, 52) for d in range(1, 9)}
        for g, x in enumerate(c.strips, 1):
            char = [_determinant(part) for part in components(x)]
            terms = c.first_series(g)
            if g <= 8:
                self.assertEqual(terms, first_series(g))
            for d, (balanced, first, _) in direct.items():
                self.assertEqual(sum(_trace(p, d, None) for p in char), balanced[g], (d, g))
                self.assertEqual(sum(n*_trace(p, d, None) for p, n in terms.items()),
                                 first[g], (d, g))
            if g <= 7 or g in (25, 32, 47, 52):
                for m in range(1, 5):
                    for primitive, earliest in product((False, True), repeat=2):
                        actual = c.halving_count(g, m, primitive=primitive, first=earliest)
                        self.assertEqual(actual, direct[2*m][2][g, primitive, earliest],
                                         (m, g, primitive, earliest))

    def test_primitive_growth(self):
        c = self.counter
        limited = {1: (), 2: (2,), 4: (3,), 5: (4,), 6: (), 47: (9, 17, 20)}
        for g, x in enumerate(c.strips, 1):
            if g in limited:
                self.assertEqual(c.first_series(g),
                                 {(1,)+(0,)*(d-1)+(-1,): 1 for d in limited[g]})
            else:
                w = c.growth_witness(g)
                self.assertTrue(w, g)
                self.assertTrue(x.supports(w))
                self.assertFalse(any(y.supports(w) for y in c.strips[:g-1]))

    def test_queries(self):
        c = self.counter
        self.assertEqual(c.first_count(47, 9*17*20*2**113, 15), 46 % 15)
        self.assertEqual(c.halving_count(32, 12, modulus=31), 8)
        self.assertEqual(c.halving_count(32, 12, primitive=True, first=True), 0)
        self.assertEqual(c.halving_count(32, 4, primitive=True, first=True), 8)
        for wrong in (True, 0, -1, 53):
            with self.assertRaises(ValueError):
                c.first_count(wrong, 1)

    def test_vertical_profiles(self):
        for g in range(1, 10):
            rows = {w: tuple(1-t+2*sum(u < t for u in w) for t in range(2*g+1))
                    for w in return_graph(g)}
            for w, edges in return_graph(g).items():
                for v, f in edges:
                    self.assertEqual(tuple(transfer(rows[w], 1-v[0])), rows[v])
                z = tuple(2*i+1-t for i, t in enumerate(w))
                if max(z) <= 1:
                    self.assertEqual(heights(w), tuple(h for b in z for h in (2*b, b))[:-1])

    def test_paired_test(self):
        survivors = {}
        windows = []
        for g in range(1, 53):
            length, words = self.counter.paired_test(g)
            windows.append(length)
            if words:
                survivors[g] = words
        self.assertEqual(max(windows), 28)
        self.assertEqual(survivors, {3: {(0, 0, 1), (1, 1, 0)}})
        self.assertEqual(viable(6), {(1, 0, 3, 2, 1, 0, 1)})
