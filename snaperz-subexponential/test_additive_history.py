from random import Random
import unittest

from additive_history import match
from local_history_words import Words


class AdditiveTests(unittest.TestCase):
    def test_examples(self):
        rng = Random(519)
        for n in range(90):
            w = Words()
            a, b = ([rng.randrange(-2, 3) for _ in range(n)] for _ in range(2))
            c = [x+y for x, y in zip(a, b)]
            expected = rng.randrange(n+1)
            if expected < n:
                c[expected] += 1
            result = match(w, w.build(a), w.build(b), w.build(c))
            self.assertEqual(result.length, expected)
            self.assertEqual(w.size[result.triples], expected)
            self.assertEqual([w.at(result.triples, i) for i in range(expected)],
                             list(zip(a, b, c))[:expected])

    def test_late_error(self):
        w = Words()
        # Two different descriptions of the same periodic timing.
        n = 1 << 26

        def copies(block):
            word = w.build(block)
            for _ in range(26):
                word = w.join(word, word)
            return word

        a = copies([7, -9, 0])
        b = w.join(w.letter(5), w.slice(copies([3, -1, 5]), 0, 3*n-1))
        c = copies([12, -6, -1])
        good = match(w, a, b, c)
        self.assertEqual(good.length, 3*n)
        self.assertEqual(w.at(good.triples, 3*n-1), (0, -1, -1))
        bad = w.join(w.slice(c, 0, 3*n-1), w.letter(1))
        late = match(w, a, b, bad)
        self.assertEqual(late.length, 3*n-1)
        self.assertLess(late.rounds, 1000)

    def test_unequal_lengths(self):
        w = Words()
        with self.assertRaises(ValueError):
            match(w, 0, 0, w.letter(1))
