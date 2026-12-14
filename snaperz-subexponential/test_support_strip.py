"""Independent finite checks for support-strip.md."""

from itertools import product
import unittest

from gap_transfer import blocks
from local_history_words import Words
from support_strip import strip, subset_words


def expand(w, node):
    return [w.at(node, j) for j in range(w.size[node])]


def support(increments):
    start, runs = blocks(tuple(increments))
    bits = []
    for _, a, b, k in runs:
        bits.extend([0]+[1]*(a+b)+[0]*(k-1))
    return bits[-start:]+bits[:-start]


def turns(values):
    return zip(values, values[1:]+values[:1])


class Strip(unittest.TestCase):
    def check_strip(self, a, b):
        w = Words()
        roots = strip(w, w.build(a), w.build(b))
        d = [expand(w, root) for root in roots]
        self.assertEqual(len(set(map(len, d))), 1)
        self.assertEqual(list(map(min, d)), [0]*4)
        increments = [[y-x for x, y in turns(col)] for col in d]
        bits = [support(col) for col in increments]
        valid, cells = [], []
        for j in range(3):
            piles = [1+y-x for x, y in zip(d[j], d[j+1])]
            cells.append(piles)
            self.assertGreaterEqual(min(piles), 0)
            self.assertEqual([int(y > 0) for y in piles], bits[j])
            valid.append(all(v == s-x*(1-u)
                             for v, s, x, u in zip(increments[j+1], bits[j],
                                                   piles, bits[j+1])))
        self.assertEqual(valid, [True, not any(x*y for x, y in zip(a, b)), True])
        for t, (left, center, right) in enumerate(zip(*cells)):
            u, v = (left, center) if t % 2 else (center, right)
            self.assertTrue((not u and not v % 2) or (u % 2 and v % 2))

        # Reflect each edge using only that edge's own proposed increments.
        for j in (0, 1):
            pairs = list(zip(bits[j], bits[j+1]))
            rev = pairs[::-1]
            reflected = []
            for (s, u), v in zip(pairs, increments[j+1]):
                if not (s and u):
                    reflected.append((s, u))
                if s and not u:
                    reflected.extend([(1, 1)]*(-v))
            self.assertEqual(reflected, rev[-3:]+rev[:-3])

        # The signed product on each complete run rejects just the collisions.
        got = []
        start, runs = blocks(tuple(increments[1]))
        self.assertEqual(start, 2)
        for _, absence, overlap, gap in runs:
            stop = start+1+absence+overlap
            discharges = [j for j in range(start+1, stop) if not bits[2][j]]
            self.assertEqual(discharges[-1], stop-1)
            if len(discharges) == 1:
                got.append(0)
            else:
                first, middle, last = discharges
                self.assertEqual(middle-first-1, -increments[2][middle])
                got.append(overlap-1-increments[2][last]-(last-middle-1))
            start = stop-1+gap
        conflicts = [6*x*y for x, y in zip(a, b)]
        self.assertEqual(got, [0]+conflicts+conflicts[::-1]+[0])

    def test_all_triples(self):
        for a in product(range(2), repeat=3):
            for b in product(range(2), repeat=3):
                self.check_strip(a, b)

    def test_subset_sum(self):
        weights = (2, 4, 7)
        for target in range(16):
            w = Words()
            x, y = subset_words(w, weights, target)
            a, b = expand(w, x), expand(w, y)
            self.assertEqual(len(a), len(b))
            self.assertEqual(any(i*j for i, j in zip(a, b)),
                             target in (0, 2, 4, 6, 7, 9, 11, 13))
            self.check_strip(a, b)

    def test_large_ropes(self):
        w = Words()
        a, b = subset_words(w, [2]*50, 1)
        d = strip(w, a, b)
        self.assertEqual(w.size[a], 101*2**50)
        self.assertEqual({w.size[x] for x in d}, {20*w.size[a]+54})
        self.assertLess(len(w.size), 50000)
