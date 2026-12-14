import itertools
from math import inf
import random
import unittest

from local_history import inverse
from phase_rows import (
    END, Edge, Node, advance, differences, evaluate, learn, normalize, packed,
    totals, widths,
)
from snaperz import reference_count, states, sweep


def trie(table):
    """Direct normalization for small finite partial functions."""
    if not table:
        return None
    if () in table:
        return Edge(table[()], END)
    buckets = {}
    for (a, *rest), cost in table.items():
        buckets.setdefault(a, {})[tuple(rest)] = cost
    return normalize({a: trie(group) for a, group in buckets.items()})


def direct_widths(table):
    out = []
    for i in range(len(next(iter(table)))+1):
        groups = {}
        for word, t in table.items():
            groups.setdefault(word[:i], {})[word[i:]] = t
        rows = set()
        for group in groups.values():
            least = min(group.values())
            rows.add(frozenset((tail, t-least) for tail, t in group.items()))
        out.append(len(rows))
    return tuple(out)


class PhaseRowTests(unittest.TestCase):
    def test_prefix_independence(self):
        rng = random.Random(6754)
        cube = list(itertools.product(range(2), repeat=5))
        for _ in range(45):
            rng.shuffle(cube)
            table = {w: 3*i+1 for i, w in enumerate(cube)}
            full = trie(table)
            for h in (1, 3, 5, 12, 19, 32):
                part = {w: table[w] for w in cube[:h]}
                a = learn(trie(part), 3*h)
                b = learn(full, 3*h)
                self.assertEqual(differences()(a.node, b.node), inf)
                self.assertEqual(widths(a), widths(b))
                self.assertEqual({w: evaluate(b, w) for w in cube
                                  if evaluate(b, w) < 3*h}, part)
                self.assertTrue(all(i <= j for i, j in zip(widths(b), direct_widths(table))))

    def test_first_discrepancy(self):
        rng = random.Random(7865)
        cube = list(itertools.product(range(3), repeat=4))
        for _ in range(100):
            f = {w: rng.randrange(100) for w in cube}
            f[cube[0]] = 0
            g = dict(f)
            for w in rng.sample(cube[1:], 10):
                if rng.randrange(2):
                    g[w] += rng.randrange(30)
                else:
                    del g[w]
            expected = min((f[w] for w in cube if f[w] != g.get(w)), default=inf)
            self.assertEqual(differences()(trie(f).node, trie(g).node), expected)

    def test_advance(self):
        for n in range(1, 8):
            root = (n,) + (0,)*(n-1)
            table = {row: t for t, row in enumerate(states(n)) if t % 3}
            updated = advance(trie(table), root)
            for x in states(n):
                cost = 0 if x == root else table.get(sweep(x), inf)+1
                self.assertEqual(evaluate(updated, x), cost)

    def test_packed(self):
        for n in range(1, 14):
            result = packed(n)
            counts = reference_count(n)
            self.assertEqual((result.period, result.pulses, result.epsilon),
                             (counts["period"], counts["pulses"], counts["epsilon"]))
            x = (n,) + (0,)*(n-1)
            table = {}
            for t in range(result.period):
                table[x] = t
                x = inverse(x)
            self.assertEqual(result.visits, sum(x[-1] for x in table))
            self.assertEqual(widths(result.diagram), direct_widths(table))
            self.assertEqual(sorted(set(result.corrections)), list(result.corrections))
            for x in states(n):
                self.assertEqual(evaluate(result.diagram, x), table.get(x, inf))

    def test_long_counter(self):
        # Feed the exact prefix up to each first error of binary increment.
        n = 96
        exact = END
        for i in range(n):
            exact = Node({0: Edge(0, exact), 1: Edge(1 << i, exact)})
        times = []
        t = 0
        while t != inf:
            times.append(t)
            guess = learn(Edge(0, exact), t+1)
            t = differences()(guess.node, exact)
        self.assertEqual(times, [0] + [1 << i for i in range(n)])
        self.assertEqual(widths(guess), (1,)*(n+1))
        self.assertEqual(totals(guess), (1 << n, 1 << (n-1)))
        self.assertEqual(evaluate(guess, (1,)*n), (1 << n)-1)


if __name__ == "__main__":
    unittest.main()
