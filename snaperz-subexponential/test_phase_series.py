import unittest
from itertools import product
from math import inf

from arithmetic_return_family import inverse_sweep
from phase_minors import Minors
from phase_series import Phases, basis_at_one, packed, terminal_parity
from snaperz import reference_count, states, sweep


def literal(root):
    data = {}
    x = root
    while x not in data:
        data[x] = len(data)
        x = inverse_sweep(x)
    return data


class SeriesTests(unittest.TestCase):
    def test_all_entries(self):
        for n in range(2, 10):
            table = Phases(n)
            target = literal(table.root)
            trial = table.learn()
            read = trial.reader()
            self.assertEqual(trial.error(), (inf, None, []))
            self.assertEqual(read(sweep(table.root)), len(target) - 1)
            self.assertEqual(terminal_parity(trial), reference_count(n)["epsilon"])
            for x in states(n):
                self.assertEqual(read(x), target.get(x))
            for x, y in table.probes.lags:
                self.assertEqual(inverse_sweep(x), y)
            for x in table.probes.words:
                self.assertEqual(table.data.get(x), target.get(x))
            for i, p, q in table.pivots:
                self.assertEqual(len(p), i)
                self.assertEqual(len(q), n - i)
                self.assertEqual(sum(p + q), n)
            self.assertLessEqual(table.work["trials"], len(table.pivots) + len(table.data))

    def test_rank_is_exact(self):
        for n in range(2, 9):
            table = Phases(n)
            target = literal(table.root)
            t = table.learn()
            for i in range(1, n):
                for m, u in t.probes.u[i].items():
                    v = t.probes.v[i][m]
                    a = t.matrices[i, m]
                    self.assertLess(t.oracle.orders(a)[0], inf)
                    left = {x[:i] for x in target if sum(x[:i]) == m}
                    right = {x[i:] for x in target if sum(x[:i]) == m}
                    for p, q in product(left, right):
                        row = tuple(target.get(p + s) for s in v)
                        col = tuple(target.get(s + q) for s in u)
                        self.assertEqual(t.oracle.residual(row, a, col, target.get(p + q)), inf)

    def test_count(self):
        for n in (1, 4, 6, 10):
            self.assertEqual(packed(n), reference_count(n))
        with self.assertRaises(ValueError):
            packed(0)
        with self.assertRaises(ValueError):
            Phases(1)

    def test_change_basis_at_one(self):
        # The leading two rows are independent over rational functions but
        # their specialization loses rank. The third row fixes the basis.
        matrix = ((0, 1), (2, 4), (None, 5))
        oracle = Minors()
        self.assertEqual(oracle.orders(matrix[:2]), (3, 1))
        self.assertEqual(basis_at_one(matrix, oracle), [0, 2])
        with self.assertRaises(ValueError):
            basis_at_one(((0, 1), (2, 3)), oracle)

    def test_rational_specialization(self):
        # All rows specialize to the same vector and the rank drops. Still
        # every replacement ratio on the chosen basis is regular at one.
        matrix = ((0, 1), (2, 5), (3, 8), (4, 7))
        oracle = Minors()
        chosen = basis_at_one(matrix, oracle)
        p = tuple(matrix[i] for i in chosen)
        order = oracle.orders(p)[1]
        self.assertGreater(order, 0)
        for row in matrix:
            parities = []
            for r in ((row, p[1]), (p[0], row)):
                d = oracle.orders(r)[1]
                self.assertGreaterEqual(d, order)
                parities.append(d == order)
            self.assertEqual(sum(parities), 1)
