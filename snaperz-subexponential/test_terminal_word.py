import unittest
from collections import defaultdict

from frontier_retention import triangle
from snaperz import states
from terminal_atoms import factor, size
from terminal_passage import one
from terminal_word import Word, itinerary
from test_terminal_atoms import silent, vertices
from test_terminal_turns import parked


class WordTest(unittest.TestCase):
    def test_coordinates(self):
        for n in range(2, 10):
            for v in vertices(n):
                atoms, x, y = itinerary(v, 3)
                w = Word(atoms)
                self.assertEqual(w.start(x, y), v)
                last = factor(one(one(v).end).end)
                self.assertEqual(w.left(x), last.left)
                self.assertEqual(w.right(y), triangle(last.right or ()))
                for a, b in w.transitions():
                    change = len(a.after)-len(b.atom.turn.z)
                    mass = sum(a.flipped.digits)-sum(b.start.digits)
                    self.assertEqual(change+mass, size(a.atom)-size(b.atom))

    def test_cartesian_product(self):
        grouped = defaultdict(set)
        for n in range(2, 10):
            for v in vertices(n):
                a, x, y = itinerary(v, 2)
                grouped[a].add((x, y))
        mixed = 0
        for a, pairs in grouped.items():
            w = Word(a)
            left = {x for x, _ in pairs}
            right = {y for _, y in pairs}
            for x in left:
                for y in right:
                    v = w.start(x, y)
                    self.assertEqual(itinerary(v, 2), (a, x, y))
                    self.assertEqual((x, y) in pairs, size(v) <= 9)
                    mixed += int((x, y) not in pairs)
        self.assertGreater(mixed, 0)

    def test_reject_wrong_continuation(self):
        grouped = defaultdict(set)
        for n in range(2, 10):
            for v in vertices(n):
                a, x, y = itinerary(v, 2)
                grouped[a[0]].add((a[1], x, y))
        left = right = 0
        for a, cases in grouped.items():
            for b in {b for b, _, _ in cases}:
                w = Word((a, b))
                for other, x, y in cases:
                    self.assertEqual(w.start(x, y) is not None, other == b)
                    left += int(w.left(x) is None)
                    right += int(w.right(y) is None)
        self.assertTrue(left and right)

    def test_single(self):
        for n in range(2, 7):
            for v in vertices(n):
                if factor(v).atom != v:
                    continue
                w = Word([v])
                for i in range(5):
                    for x in states(i):
                        self.assertEqual(w.left(x) is not None, silent(x, w.first.deadline))
                    for y in parked(i):
                        d = w.first.start.deficit
                        ok = not y if d is None else i-sum(y) == d
                        self.assertEqual(w.right(y) is not None, ok)

    def test_input(self):
        with self.assertRaises(ValueError):
            Word([])
        v = next(v for v in vertices(6) if factor(v).atom != v)
        with self.assertRaises(ValueError):
            Word([v])
        w = Word([factor(v).atom])
        self.assertIsNone(w.left((1, 0)))
        self.assertIsNone(w.left((0, 2)))
        self.assertIsNone(w.right((0, 2)))
