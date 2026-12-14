import unittest
from collections import Counter
from itertools import permutations
from math import gcd, inf
from random import Random

from carry_return_minors import MatchingMinors, assignment, components, lift, odd, primitive
from phase_minors import order_one
from test_phase_minors import expansion


def fibonacci_block(k):
    n = k+4
    rows = [[None]*n for _ in range(n)]
    rows[0] = [0]*n
    rows[0][2] = rows[0][-1] = None
    rows[1] = [0]*n
    for j in range(k):
        rows[j+2][j+2] = 0
        rows[j+2][1] = 1 << j
    rows[k+2][k+2] = rows[k+2][0] = 0
    rows[k+3][k+3] = 0
    rows[k+3][0] = 1 << k
    return tuple(tuple(r) for r in rows)


class MatchingTests(unittest.TestCase):
    def test_orders(self):
        random = Random(5555)
        oracle = MatchingMinors()
        for n in range(7):
            for _ in range(60):
                a = tuple(tuple(random.choice((None, None, *range(7))) for _ in range(n))
                          for _ in range(n))
                f = expansion(a)
                want = min(f, default=inf), order_one(f)
                self.assertEqual(oracle.order(a, True), want[1])
                self.assertEqual(oracle.orders(a), want)
                self.assertEqual(oracle.order(a), want[0])

    def test_lift(self):
        random = Random(299792458)
        for n in range(1, 7):
            for _ in range(40):
                a = tuple(tuple(random.choice((None, None, *range(16))) for _ in range(n))
                          for _ in range(n))
                f = expansion(a)
                self.assertEqual(lift(a), min(f, default=inf))
                self.assertEqual(lift(a, True), order_one(f))
                self.assertEqual(lift(a, cross=True), min(f, default=inf))
                self.assertEqual(lift(a, True, cross=True), order_one(f))

    def test_long_gap(self):
        a = 1 << 450
        matrix = ((0, 0, a), (0, 0, None), (1, None, 2))
        self.assertEqual(lift(matrix, limit=100), a+1)
        self.assertEqual(lift(matrix, True, limit=100), 0)
        self.assertIsNone(lift(matrix, limit=0))
        self.assertEqual(MatchingMinors(lift_limit=0).orders(matrix), (a+1, 0))

    def test_self_reduction(self):
        gap = 1 << 450
        a = ((gap+1, 0, 0), (gap+1, 1, 0), (gap, 0, gap+2))
        b = ((None, 1, None), (0, 0, 0), (gap, None, 0))
        for matrix, at_one in ((a, False), (b, True)):
            self.assertIsNone(lift(matrix, at_one, limit=16, history=False))
            self.assertEqual(lift(matrix, at_one, limit=16), gap)

    def test_fibonacci(self):
        for k in range(3, 10):
            matrix = fibonacci_block(k)
            self.assertEqual(assignment(matrix), (0, matrix))
            self.assertEqual(list(components(matrix)), [matrix])
            self.assertEqual(primitive(matrix), (1, matrix))
            work = Counter()
            self.assertEqual(lift(matrix, work=work), 1 << k)
            self.assertEqual(work["history_steps"], (1 << (k-1))-1)
        k = 70
        work = Counter()
        matrix = fibonacci_block(k)
        self.assertEqual(lift(matrix, work=work, limit=256, cross=True), 1 << k)
        self.assertEqual(work["cross_steps"], 1)
        self.assertEqual(MatchingMinors().order(matrix), 1 << k)

    def test_phase_count(self):
        from phase_series import packed
        from snaperz import reference_count
        for n in (3, 5, 8):
            self.assertEqual(packed(n, MatchingMinors()), reference_count(n))

    def test_assignment(self):
        random = Random(1733)
        for n in range(1, 7):
            for _ in range(35):
                a = tuple(tuple(random.choice((None, None, *range(-4, 4))) for _ in range(n))
                          for _ in range(n))
                weights = []
                for p in permutations(range(n)):
                    edges = [a[i][j] for i, j in enumerate(p)]
                    if None not in edges:
                        weights.append(sum(edges))
                found = assignment(a)
                if not weights:
                    self.assertIsNone(found)
                    continue
                best, reduced = found
                self.assertEqual(min(weights), best)
                self.assertEqual(weights.count(best) % 2, odd(reduced, False))
                self.assertTrue(all(reduced[i][i] == 0 for i in range(n)))
                self.assertTrue(all(x >= 0 for row in reduced for x in row if x is not None))
                scales = []
                for part in components(reduced):
                    g, block = primitive(part)
                    if any(x for row in block for x in row):
                        scales.append(g)
                self.assertEqual(gcd(*scales), gcd(*(x-best for x in weights)))

    def test_components(self):
        k = 3 << 270
        n = 20
        a = tuple(tuple((i+2*j if i <= j else 5*k+i+2*j) if i//2 <= j//2 else None
                        for j in range(n)) for i in range(n))
        oracle = MatchingMinors()
        self.assertEqual(oracle.orders(a), (3*sum(range(n)), n//2*(k & -k)))
        self.assertEqual(oracle.work["component"], 2)
        self.assertEqual(oracle.work["eliminations"], 0)

    def test_bordered(self):
        oracle = MatchingMinors()
        p = ((0, 1), (2, 4))
        self.assertEqual(oracle.residual((None, 5), p, (None, 8)), 10)
        self.assertEqual(oracle.residual((None, 5), p, (None, 8), 10), 11)
        self.assertEqual(oracle.residual((0, 1), p, (7, 9), 7), inf)
        self.assertEqual(oracle.residual((), (), (), 5), 5)
        with self.assertRaises(ValueError):
            oracle.residual((1,), ((None,),), (2,))


if __name__ == "__main__":
    unittest.main()
