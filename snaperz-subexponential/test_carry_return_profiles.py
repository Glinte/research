"""Cross-check profile visits against unretimed occupancy sweeps."""

from random import Random
import unittest

from carry_return_profiles import (
    Record, TreeWalks, branches, child, parent, profiles, recorded,
)
from local_history_words import Words
from rank_history import D, F, J, U
from snaperz import states, sweep


def particles(x):
    return tuple(i for i, a in enumerate(x) for _ in range(a))


def label(row, i, samples):
    depths = tuple(j-p for j, p in enumerate(row))
    return (depths[i],) + tuple(min(depths[i:j+1]) for j in sorted(samples) if i < j)


class WalkTests(unittest.TestCase):
    def test_nodes(self):
        for n in range(1, 9):
            for x in states(n):
                p = particles(x)
                for samples in ((), range(n), range(1, n, 2)):
                    q, data = recorded(p, samples)
                    self.assertEqual(q, particles(sweep(x)))
                    before, after = profiles(p, samples), profiles(q, samples)
                    for i, node in enumerate(before):
                        self.assertEqual(node, label(p, i, samples))
                        c = data[i, node]
                        expected = node
                        if c.move == U:
                            expected = child(node, c.branch)
                        if c.move == D:
                            expected = parent(node)
                        self.assertEqual(after[i], expected)

    def test_prefixes(self):
        rng = Random(23)
        words = Words()
        walks = TreeWalks(words)
        for _ in range(25):
            origin = node = rng.choice([(0, 0), (1, 0), (2, 1), (2, 2)])
            offers, used = {}, {}
            path = [(origin, {})]
            for _ in range(35):
                options = [Record(F, 0, 0), Record(J, 0, 0)]
                if node[0] < 4:
                    options += [Record(U, 0, 0, branch=b) for b in branches(node)]
                if node[0]:
                    options += [Record(D, 0, 0)] * 2
                c = rng.choice(options)
                offers[node] = words.join(offers.get(node, 0), words.letter(c))
                used[node] = used.get(node, 0)+1
                if c.move == U:
                    node = child(node, c.branch)
                elif c.move == D:
                    node = parent(node)
                path.append((node, used.copy()))
            for t, expected in enumerate(path):
                self.assertEqual(walks.read(offers, t, origin), expected)
            self.assertIsNone(walks.read(offers, len(path), origin))

    def test_long_branches(self):
        w = Words()
        start = (0, 0)
        left, right = child(start, 0), child(start, 1)
        down = w.letter(Record(D, 0, 0))
        pair = w.build([Record(U, 0, 0, branch=b) for b in (0, 1)])
        for _ in range(75):
            down, pair = w.join(down, down), w.join(pair, pair)
        laps = 1 << 75
        offers = {start: pair, left: down, right: down}
        self.assertEqual(TreeWalks(w).read(offers, 4*laps-1, start),
                         (right, {start: 2*laps, left: laps, right: laps-1}))
