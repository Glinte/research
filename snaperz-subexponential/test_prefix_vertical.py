"""Compare literal suffix choices with independent sweeps and vertical edges."""

from collections import Counter, defaultdict
from math import comb
import unittest

from snaperz import states, sweep


def components(vertices, edges):
    remaining = set(vertices)
    graph = defaultdict(set)
    for u, v in edges:
        graph[u].add(v)
        graph[v].add(u)
    result = set()
    while remaining:
        start = remaining.pop()
        todo = [start]
        found = {start}
        while todo:
            for v in graph[todo.pop()]:
                if v not in found:
                    found.add(v)
                    todo.append(v)
        remaining -= found
        result.add(frozenset(found))
    return result


def completions(d, c):
    return 0 if c > d else comb(2*d-c, d)-comb(2*d-c, d+1)


class PrefixVerticalTest(unittest.TestCase):
    def test_components_and_weights(self):
        for n in range(3, 9):
            ordinary = [(x, sweep(x)) for x in states(n)]
            for m in range(1, n-1):
                d = n-m
                lifts = Counter(x[:m] for x, _ in ordinary)
                terminal = Counter(x[:m] for x, _ in ordinary if x[-1])
                actual = components(lifts, [(x[:m], y[:m]) for x, y in ordinary])
                edges = []
                for x in lifts:
                    c = sum(x)-m
                    self.assertEqual(lifts[x], completions(d, c))
                    self.assertEqual(terminal[x], completions(d-1, c))
                    edges.append((x, sweep(x)))
                    if x[-1] and c < d:
                        edges.append((x, x[:-1]+(x[-1]+1,)))
                self.assertEqual(actual, components(lifts, edges))
                root = (n,)+(0,)*(m-1)
                packed = next(c for c in actual if root in c)
                if (m, d) == (2, 2):
                    self.assertEqual(len(actual), 1)
                for x in packed:
                    y = sweep(x)
                    visible = set(i for i, a in enumerate(x) if a)
                    while y != x and len(visible) < m:
                        visible.update(i for i, a in enumerate(y) if a)
                        y = sweep(y)
                    self.assertEqual(len(visible), m)
