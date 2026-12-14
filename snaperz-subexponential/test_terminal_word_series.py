import unittest
from collections import Counter
from itertools import product

from snaperz import states
from terminal_component import Vertex
from terminal_lifts import advance
from terminal_turns import Turn
from terminal_word import Word, itinerary
from terminal_word_series import forests, left_polynomial, right_terms, rows, series
from test_terminal_atoms import vertices


def marked(c, z=()):
    return Vertex(False, Turn(z, c))


def last_block(y):
    start = len(y)
    h = 0
    for i in reversed(range(len(y))):
        h += 1-y[i]
        if not h:
            start = i
    return y[start:]


def truncate(y, count):
    h = len(y)-sum(y)
    z = []
    for a in y[:h+count]:
        z.append(min(a, count))
        count -= z[-1]
    return tuple(z)


class SeriesTest(unittest.TestCase):
    def test_forests(self):
        for h in range(5):
            for m in range(6):
                self.assertEqual(len(set(rows(h, m))), forests(h+1, m))
        self.assertEqual([forests(0, i) for i in range(4)], [1, 0, 0, 0])

    def test_count_all_short_words(self):
        for n in range(2, 9):
            counts = Counter(itinerary(v, 2)[0] for v in vertices(n))
            for atoms, count in counts.items():
                self.assertEqual(series(atoms, n).count(n), count)

    def test_beyond_windows(self):
        a = marked((1, 1))
        b = marked((1, 2, 0))
        c = marked((2, 1, 0))
        d = marked(())
        e = marked((), (3, 0, 0))
        for atoms in [(a, a), (a, b), (b, c), (c, a), (d, e)]:
            w = Word(atoms)
            p = left_polynomial(w)
            h, length = w.left_window()
            self.assertLessEqual(length, 9)
            # Check the free advance and the cancellation separately.
            n = length+1
            count = 0
            for z in states(n):
                x = advance(z, -h)
                y = last_block(z[-length:])
                ok = w.left(x) is not None
                self.assertEqual(ok, w.left(advance(y, -h)) is not None)
                count += int(ok)
            self.assertEqual(count, sum(k*forests(1, n-i) for i, k in enumerate(p)))
            if w.first.start.deficit is None:
                continue
            terms = right_terms(w)
            m = w.right_window()
            for e in range(m, m+4):
                count = 0
                for y in rows(w.first.start.deficit, e):
                    ok = w.right(y) is not None
                    self.assertEqual(ok, w.right(truncate(y, m)) is not None)
                    count += int(ok)
                self.assertEqual(count, sum(k*forests(j, e-i)
                                            for (i, j), k in terms.items()))

    def test_pair_at_large_width(self):
        a = marked((1, 1))
        data = series([a, a])
        self.assertEqual([data.count(n) for n in range(4, 12)],
                         [1, 1, 1, 2, 8, 28, 110, 404])
        p = [1, -1, -1, -2, -2, -6, -2, -2]
        n = 1000
        self.assertEqual(data.count(n), sum(k*(forests(1, n-i-4)+forests(2, n-i-5))
                                              for i, k in enumerate(p)))
        clipped = series([a, a], 11)
        self.assertEqual(clipped.count(11), data.count(11))
        with self.assertRaises(ValueError):
            clipped.count(12)

    def test_incompatible_pairs(self):
        a, b = marked(()), marked((1, 1))
        for first, second in product([a, b], repeat=2):
            if first != second:
                self.assertFalse(series([first, second]).terms)

    def test_shortest_realizations(self):
        pair = [marked((2, 0, 2, 0)), marked((2, 0, 3, 0, 0))]
        self.assertEqual(series(pair, 9).terms, {(9, 1): 3})
        atoms = [marked(())]*7+[marked((), (3, 1, 1, 0, 0))]
        self.assertEqual(series(atoms, 12).terms, {(12, 1): 3})
