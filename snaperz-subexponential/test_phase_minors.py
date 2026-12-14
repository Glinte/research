import unittest
from itertools import permutations
from math import inf
from random import Random

from phase_minors import Minors, determinant, exact_division, order_one, product


def expansion(matrix):
    f = set()
    for permutation in permutations(range(len(matrix))):
        values = [row[j] for row, j in zip(matrix, permutation)]
        if None not in values:
            f ^= {sum(values)}
    return f


class MinorTests(unittest.TestCase):
    def test_orders(self):
        random = Random(496)
        oracle = Minors()
        for n in range(7):
            for _ in range(45):
                matrix = tuple(tuple(random.choice((None, None, *range(6))) for _ in range(n))
                               for _ in range(n))
                f = expansion(matrix)
                self.assertEqual(determinant(matrix), f)
                translated = set()
                for d in f:
                    translated ^= {j for j in range(d + 1) if j & d == j}
                expected = min(f, default=inf), min(translated, default=inf)
                self.assertEqual(oracle.orders(matrix), expected)
                self.assertEqual(oracle.orders(matrix), expected)

    def test_sparse_orders(self):
        a = 1 << 312
        f = {a + 11, 11}
        g = {0, 3}
        self.assertEqual(order_one(f), a)
        self.assertEqual(order_one(product(f, g)), a + 1)
        self.assertEqual(exact_division(product(f, g), g), f)
        with self.assertRaises(ValueError):
            exact_division({2}, {1, 3})
        with self.assertRaises(ZeroDivisionError):
            exact_division({2}, set())
        oracle = Minors()
        # The two cheapest assignments have the same weight and cancel.
        p = ((0, 1, a), (3, 4, None), (6, None, 2))
        self.assertEqual(oracle.orders(p), (a + 10, 0))

    def test_bordered(self):
        oracle = Minors()
        p = ((0, 1), (2, 4))
        self.assertEqual(oracle.residual((None, 5), p, (None, 8)), 10)
        self.assertEqual(oracle.residual((None, 5), p, (None, 8), 10), 11)
        self.assertEqual(oracle.residual((0, 1), p, (7, 9), 7), inf)
        self.assertEqual(oracle.residual((), (), (), 5), 5)
        with self.assertRaises(ValueError):
            oracle.residual((1,), ((None,),), (2,))
