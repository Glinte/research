from random import Random
import unittest

from carry_return_linear import _nonsingular, first_nonzero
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
