"""Cross-check extension graphs against direct cyclic factor sets."""

from collections import defaultdict
from itertools import combinations
from unittest import TestCase

from rank_block_cycles import graph_counts, growth, packed


def word(x, start, length):
    return tuple(x[i % len(x)] for i in range(start, start+length))


def check_layers(a, u, n, reverse):
    p = len(a)
    for d, joint, incoming, extra, _, _ in growth(a, u, 3*n+1):
        next_a = set()
        next_both = set()
        edges = defaultdict(dict)
        for t in range(p):
            x = word(a, t, d+1)
            y = word(u, t, d+1)
            next_a.add(x)
            next_both.add((x, y))
            key = (x, y[:-1])
            edges[key][y[-1]] = t
        assert incoming == len(next_a)-len({x[:-1] for x in next_a})
        assert joint == len(next_both)-len({(x[:-1], y[:-1]) for x, y in next_both})
        assert extra == len(next_both)-len(edges)
        if d < n+1 or not extra:
            continue
        v = [u[(n*reverse-t) % p] for t in range(p)]
        for starts in edges.values():
            for i, j in combinations(starts.values(), 2):
                assert word(v, i+n, d-n) == word(v, j+n, d-n)
                assert word(v, i+d, n+1) != word(v, j+d, n+1)


class CycleTests(TestCase):
    def test_components(self):
        self.assertEqual(graph_counts([{0}, {1}, {2}]), (0, 2))
        self.assertEqual(graph_counts([{0, 1}, {1, 2}, {2, 0}]), (1, 0))
        self.assertEqual(graph_counts([{0, 1, 2}, {0, 1, 2}, {3}]), (2, 1))

    def test_cyclic_words(self):
        for n in range(2, 13):
            for l, r in combinations(range(n+1), 2):
                for reverse in (False, True):
                    check_layers(*packed(n, l, r, reverse), n, reverse)

    def test_width_21(self):
        for reverse, count, last in [(False, 65, 13), (True, 167, 45)]:
            rows = list(growth(*packed(21, 7, 14, reverse)))
            self.assertEqual(sum(row.cycles for row in rows), count)
            self.assertEqual(max(row.depth for row in rows if row.cycles), last)
