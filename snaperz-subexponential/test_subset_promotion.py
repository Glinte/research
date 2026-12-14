import unittest
from collections import Counter
from itertools import permutations

from depth_layers import depths
from rank_geometry import labels
from snaperz import states, sweep
from sortable_sweep import avoids, permutation
from subset_promotion import (ancestry, blocker, chain, chain_count, coefficients,
                              cycle, diamond, expand, flows, gate, label, packed,
                              promote, successors)


class PromotionTests(unittest.TestCase):
    def test_chains(self):
        for n in range(1, 9):
            for p in permutations(range(n)):
                path = chain(p)
                self.assertEqual(all(y in successors(x, n)
                                     for x, y in zip(path, path[1:])), avoids(p))
            with self.assertRaises(ValueError):
                diamond((1 << n)-1)
            with self.assertRaises(ValueError):
                label((1 << n)-1, n)

    def test_gates_and_labels(self):
        for n in range(1, 10):
            for x in states(n):
                path = chain(permutation(x))
                self.assertEqual(promote(path), chain(permutation(sweep(x))))
                self.assertEqual({label(y, n) for s in path for y in ancestry(s)},
                                 labels(depths(x)))
                for a, b, c in zip(path, path[1:], path[2:]):
                    h = gate(a, b, c)
                    if h != b:
                        self.assertEqual(diamond(max(b, h)), (a, min(b, h), max(b, h), c))

    def test_all_orbit_flows(self):
        for n in range(1, 10):
            rest = {chain(permutation(x)) for x in states(n)}
            while rest:
                start = next(iter(rest))
                rest.difference_update(cycle(start))
                nodes, edges, up, down = flows(start)
                self.assertEqual(up, down)
                self.assertEqual(expand(n, nodes[0], coefficients(nodes)), edges)
                self.assertEqual(len(nodes), n+1+len(up))
                self.assertEqual(len(edges), n+2*len(up))
                self.assertEqual(set(edges), {(x, y) for x in nodes
                                             for y in successors(x, n) if y in nodes})
                partial = tuple(cycle(start))
                for i in range(1, n):
                    partial = tuple(p[:i] + (gate(*p[i-1:i+2]),) + p[i+1:]
                                    for p in partial)
                    self.assertEqual(Counter(e for p in partial
                                             for e in zip(p, p[1:])), edges)

    def test_packed(self):
        for n in range(1, 19):
            nodes, edges, up, down = flows(packed(n))
            self.assertEqual(set(up), {s for s in nodes if blocker(s)})
            self.assertEqual(up, down)
            self.assertEqual(expand(n, nodes[0], coefficients(nodes)), edges)
            self.assertEqual(nodes[(1 << n)-2], 1)
        nodes, _, up, _ = flows(packed(16))
        self.assertEqual((nodes[0], len(up), chain_count(16, nodes)),
                         (466, 381, 333798))

    def test_extra_cycle(self):
        nodes, edges, up, _ = flows(packed(16))
        p = (2, 1, 4, 3, 6, 5, 8, 7, 16, 15, 10, 9, 14, 13, 12, 11)
        start = chain(v-1 for v in p)
        self.assertTrue(avoids(p))
        other, extra, crossed, _ = flows(start)
        self.assertEqual(other[0], 34)
        self.assertLess(set(other), set(nodes))
        self.assertLess(set(extra), set(edges))
        self.assertLess(set(crossed), set(up))
        self.assertNotIn((1 << 16)-2, other)
        self.assertFalse(all((1 << j)-1 in other for j in range(17)))
