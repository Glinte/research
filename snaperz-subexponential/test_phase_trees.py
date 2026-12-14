import itertools
from functools import cache
from math import inf
import random
import unittest

from local_history import inverse
from phase_trees import Oracle, packed, predict, retain
from snaperz import reference_count, sweep


class Table:
    def __init__(self, n, table):
        self.n = n
        self.table = table

    @cache
    def rows(self, i, j):
        r = {}
        for x, t in self.table.items():
            r.setdefault(x[i:j], {})[x[:i]+x[j:]] = t
        return r

    def minimum(self, i, row):
        return min(self.rows(i, i+len(row)).get(row, {}).values(), default=inf)

    def distance(self, i, row, t, other, s):
        data = self.rows(i, i+len(row))
        a, b = data[row], data[other]
        return min((min(a.get(x, inf)-t, b.get(x, inf)-s) for x in a.keys() | b.keys()
                    if a.get(x, inf)-t != b.get(x, inf)-s), default=inf)

    @cache
    def optimum(self, i, j):
        rows = self.rows(i, j)
        types = {frozenset((tail, t-min(values.values())) for tail, t in values.items())
                 for values in rows.values()}
        split = min((max(self.optimum(i, k), self.optimum(k, j)) for k in range(i+1, j)),
                    default=1)
        return max(split, len(types))


class PhaseTreeTests(unittest.TestCase):
    def tearDown(self):
        Table.rows.cache_clear()
        Table.optimum.cache_clear()

    def test_packed(self):
        for n in range(1, 8):
            result = packed(n)
            counts = reference_count(n)
            self.assertEqual((result.period, result.pulses, result.epsilon),
                             (counts["period"], counts["pulses"], counts["epsilon"]))
            x = (n,) + (0,)*(n-1)
            table = {}
            for t in range(result.period):
                self.assertEqual(result.diagram.time(x), t)
                table[x] = t
                x = inverse(x)
            self.assertEqual(result.visits, sum(x[-1] for x in table))
            self.assertEqual(result.diagram.width(), Table(n, table).optimum(0, n))
            self.assertEqual(sorted(set(result.corrections)), list(result.corrections))

    def test_cheapest_distinct_differences(self):
        rng = random.Random(349)
        for _ in range(60):
            data = [(rng.randrange(20), rng.randrange(20)) for _ in range(50)]
            few = []
            for p in data:
                retain(few, p)
            self.assertLessEqual(len(few), 4)
            for i in range(2):
                for avoid in range(-20, 21):
                    def cost(seq):
                        return min((p[i] for p in seq if p[0]-p[1] != avoid), default=inf)

                    self.assertEqual(cost(data), cost(few))

    def test_oracle(self):
        n = 4
        root = (n, 0, 0, 0)
        cube = list(itertools.product(range(n+1), repeat=n))
        rng = random.Random(136)
        rng.shuffle(cube)
        # G can have finite and missing predecessors, including a sweep
        # whose output exceeds the cell alphabet. Include non-Catalan rows.
        table = {x: i for i, x in enumerate(cube[:60])}
        h = predict(Table(n, table), 2*len(table), 100)
        oracle = Oracle(h)
        g = {x: table[sweep(x)]+1 for x in cube if sweep(x) in table}
        g[root] = 0
        direct = Table(n, g)
        self.assertEqual(oracle.error(), min(min(table.get(x, inf), g.get(x, inf))
                                              for x in cube if table.get(x) != g.get(x)))
        for i in range(n):
            for j in range(i+1, n+1):
                vals = list(direct.rows(i, j))
                for a in vals:
                    self.assertEqual(oracle.minimum(i, a), direct.minimum(i, a))
                for a in vals:
                    b = rng.choice(vals)
                    t, s = direct.minimum(i, a), direct.minimum(i, b)
                    self.assertEqual(oracle.distance(i, a, t, b, s),
                                     direct.distance(i, a, t, b, s))
        oracle.clear()

    def test_palindromes(self):
        table = {bits+bits[::-1]: t for t, bits in
                 enumerate(itertools.product((0, 1), repeat=5))}
        q = Table(10, table)
        self.assertEqual(len(q.rows(0, 5)), 32)
        self.assertIsNone(predict(q, 64, 1))
        tree = predict(q, 64, 2)
        self.assertEqual(tree.width(), 2)
        self.assertEqual(tree.count(), [32])
        for x, t in table.items():
            self.assertEqual(tree.time(x), t)


if __name__ == "__main__":
    unittest.main()
