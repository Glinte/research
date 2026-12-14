from random import Random
import unittest

from carry_return_linear import _content, _modular_update, _nonsingular, first_nonzero
from local_history_words import Words


def repeat(words, word, count):
    answer = 0
    while count:
        if count % 2:
            answer = words.join(answer, word)
        count //= 2
        if count:
            word = words.join(word, word)
    return answer


class LinearTests(unittest.TestCase):
    def test_domain(self):
        w = Words()
        self.assertEqual(first_nonzero(w, [0]), 0)
        with self.assertRaises(ValueError):
            first_nonzero(w, [])
        with self.assertRaises(ValueError):
            first_nonzero(w, [w.letter(1), 0])
        for bad in (0, 1, -2, 4.5):
            with self.assertRaises(ValueError):
                first_nonzero(w, [0], modulus=bad)
        with self.assertRaises(ValueError):
            first_nonzero(w, [0], modulus=3, binary=True)

    def test_independent_pulses(self):
        w = Words()
        m = 1 << 15
        size = 2*m*(m+1)

        def pulses(period, value):
            zeros = repeat(w, w.letter(0), period-1)
            return repeat(w, w.join(w.letter(value), zeros), size // period)

        a, b = pulses(m, 1), pulses(m+1, 2)
        c, d = pulses(m, -1), pulses(m+1, -2)
        self.assertEqual(first_nonzero(w, [a, b, c, d]), size)
        bad = w.join(w.slice(c, 0, size-1), w.letter(1))
        self.assertEqual(first_nonzero(w, [a, b, bad, d]), size-1)
        self.assertEqual(first_nonzero(w, [a, b, bad, d], binary=True), size-1)

    def test_literal(self):
        rng = Random(5341)
        for r in range(1, 7):
            for _ in range(35):
                n = rng.randrange(200)
                end = rng.randrange(n+1)
                streams = [[rng.randrange(-5, 6) for _ in range(n)]
                           for _ in range(r-1)]
                last = [-sum(word[i] for word in streams) for i in range(n)]
                if end < n:
                    last[end] += 1
                w = Words()
                roots = list(map(w.build, streams + [last]))
                self.assertEqual(first_nonzero(w, roots), end)
                even = [v + 2*rng.randrange(-2, 3) for v in last]
                self.assertEqual(first_nonzero(w, roots[:-1]+[w.build(even)],
                                               binary=True), end)

    def test_binary_minor(self):
        # The determinant is twice a nonzero polynomial.
        rows = ((0, 0, 0, 0), (0, 0, 1, 1), (0, 1, 0, 1), (0, 1, 1, 0))
        self.assertTrue(_nonsingular(rows, (0, 1, 2, 3), False))
        self.assertFalse(_nonsingular(rows, (0, 1, 2, 3), True))

    def test_composite_basis(self):
        rows = ((0, 0, 0, 0), (0, 0, 1, 1), (0, 1, 0, 1), (0, 1, 1, 0))
        for m in (2, 4, 6, 12, 2*3**35*5**20):
            parts = [(m, (None,)*4)]
            self.assertEqual([_modular_update(parts, row, m) for row in rows],
                             [True, True, True, m != 2])
            if m > 2 and m % 4:
                # The last row lowers every odd-prime valuation, leaving
                # the component at two on the preceding three-row basis.
                self.assertEqual([(i, _content(a, m)) for i, a in parts],
                                 [(m//2, 2), (2, m)])
            for row in rows:
                self.assertFalse(_modular_update(parts, row, m))

    def test_modular_sums(self):
        rng = Random(31)
        for m in (2, 3, 4, 8, 12, 25, 30, 2**30*3**7):
            for _ in range(10):
                n = rng.randrange(300)
                end = rng.randrange(n+1)
                data = [[rng.randrange(-m, m+1) for _ in range(n)]
                        for _ in range(rng.randrange(1, 5))]
                last = [(-sum(row[i] for row in data)) % m for i in range(n)]
                if end < n:
                    last[end] += m//2
                w = Words()
                roots = list(map(w.build, data+[last]))
                self.assertEqual(first_nonzero(w, roots, modulus=m), end)

    def test_modular_pulses(self):
        w = Words()
        period = 1 << 10
        length = period*(period+1)

        def pulses(p, v):
            block = w.join(w.letter(v), repeat(w, w.letter(0), p-1))
            return repeat(w, block, length//p)

        for m in (4, 6, 8, 15):
            roots = [pulses(period, 1), pulses(period+1, 2),
                     pulses(period, m-1), pulses(period+1, m-2)]
            self.assertEqual(first_nonzero(w, roots, modulus=m), length)
            roots[1] = w.join(w.slice(roots[1], 0, length-1), w.letter(m//2))
            self.assertEqual(first_nonzero(w, roots, modulus=m), length-1)
