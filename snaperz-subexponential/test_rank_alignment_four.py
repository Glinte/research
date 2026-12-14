"""Literal component checks for the four compressed inputs."""

import unittest
from itertools import product
from random import Random

from local_history_words import Words
from rank_alignment_four import Four, consistent
from test_rank_alignment import repeat


def components(symbols, scale):
    """Literal union of edges from the definition, independent of binning."""
    n = len(symbols)
    roots = list(range(n))

    def find(i):
        while i != roots[i]:
            roots[i] = roots[roots[i]]
            i = roots[i]
        return i

    for d in range(1, n // (2 * scale + 1) + 1):
        radius = scale * d
        for i in range(radius, n - d - radius):
            if (
                symbols[i - radius : i + radius + 1]
                == symbols[i + d - radius : i + d + radius + 1]
            ):
                roots[find(i)] = find(i + d)
    return [find(i) for i in range(n)]


def separated(labels, values):
    """One pair has a single common value on every component."""
    for root in set(labels):
        indices = [i for i, label in enumerate(labels) if root == label]
        if all(
            len({word[i] for word in pair for i in indices}) > 1
            for pair in (values[:2], values[2:])
        ):
            return False
    return True


def build(w, symbols, values):
    """Give the four words different seams even with the same projection."""
    result = []
    for pad, word in enumerate(values):
        prefix = [(None, -1)] * (7 * pad)
        node = w.build(prefix + list(zip(symbols, word, strict=True)))
        result.append(w.slice(node, len(prefix), w.size[node]))
    return result


class FourTests(unittest.TestCase):
    def test_domain_and_symbols(self):
        w = Words()
        self.assertTrue(consistent(w, 0, 0, 0, 0, 1))
        x = w.letter((None, 42))
        for bad in (0, -1, 1.5, True):
            with self.assertRaises(ValueError):
                consistent(w, x, x, x, x, bad)
        for word in (0, w.letter((1, 42)), w.join(x, x)):
            for position in range(4):
                nodes = [x] * 4
                nodes[position] = word
                self.assertFalse(consistent(w, *nodes, 1))

    def test_singletons(self):
        w = Words()
        for vals in product((None, 0, (1, 2)), repeat=4):
            words = [w.letter((None, v)) for v in vals]
            self.assertEqual(
                consistent(w, *words, 1), vals[0] == vals[1] or vals[2] == vals[3]
            )

    def test_literal_components(self):
        rng = Random(107)
        for n, period, scale in ((36, 1, 1), (255, 7, 1), (409, 2, 2), (717, 5, 1)):
            symbols = [i % period for i in range(n)]
            symbols[n // 3] = None
            labels = components(symbols, scale)
            w = Words()
            for _ in range(3):
                # Make a random pair constant on each local-shift component,
                # leaving the other two valuations completely independent.
                choices = {
                    root: (2 * rng.randrange(2), (root, rng.randrange(3)))
                    for root in set(labels)
                }
                values = [[rng.randrange(5) for _ in labels] for _ in range(4)]
                for i, root in enumerate(labels):
                    pair, value = choices[root]
                    values[pair][i] = values[pair + 1][i] = value
                self.assertTrue(separated(labels, values))
                self.assertTrue(consistent(w, *build(w, symbols, values), scale))
                for i in (0, n // 2, n - 1):
                    old = [word[i] for word in values]
                    for j, word in enumerate(values):
                        word[i] = j
                    self.assertFalse(consistent(w, *build(w, symbols, values), scale))
                    for word, v in zip(values, old, strict=True):
                        word[i] = v

    def test_inconclusive(self):
        w = Words()
        n = 1024
        values = [[int(i == t) for i in range(n)] for t in (511, -1, 510, -1)]
        nodes = build(w, [0] * n, values)
        self.assertTrue(all(x == y or u == v for x, y, u, v in zip(*values)))
        self.assertFalse(consistent(w, *nodes, 1))
        self.assertTrue(consistent(w, *nodes, 8))

    def test_fast_certificates(self):
        w = Words()
        yes = Four(w)
        x, y, u, v = [
            repeat(w, w.build(block), 1 << 35)
            for block in (
                [(0, 0), (1, 1)],
                [(0, 1), (1, 1)],
                [(0, 2), (1, 2)],
                [(0, 2), (1, 1)],
            )
        ]
        self.assertTrue(yes.certify(x, y, u, v, 1))
        self.assertTrue(yes.certify(x, x, y, u, 1))
        self.assertTrue(yes.certify(x, v, y, y, 1))
        self.assertEqual(yes.groups, 0)

    def test_compressed_repetitions(self):
        w = Words()
        # The two kinds of inequality both occur at symbol zero, but
        # on distinct phases of the same three-letter pattern.
        nodes = [
            repeat(w, w.build(zip((0, 1, 0), values)), 1 << 19)
            for values in ((1, 0, 0), (0, 0, 0), (2, 0, 3), (2, 0, 2))
        ]
        check = Four(w)
        self.assertTrue(check.certify(*nodes, 1))
        self.assertGreater(check.groups, 0)
        self.assertLess(check.groups, 1 << 16)
        n = w.size[nodes[0]]
        mid = n // 2
        y = nodes[-1]
        nodes[-1] = w.join(
            w.join(w.slice(y, 0, mid), w.letter((0, 1))), w.slice(y, mid + 1, n)
        )
        self.assertFalse(consistent(w, *nodes, 1))
