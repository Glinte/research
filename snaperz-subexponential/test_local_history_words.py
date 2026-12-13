"""Tests for compressed searches, including shifted, exponentially long words."""

from itertools import product
from random import Random
import unittest

from local_history_words import Progression, Words


def expand(ap):
    return list(range(ap.first, ap.last+1, ap.step)) if ap is not None else []


class Searches(unittest.TestCase):
    def test_intersection(self):
        rng = Random(31)
        for _ in range(500):
            def sample():
                start, step = rng.randrange(21), rng.randrange(1, 21)
                return Progression(start, start + step*rng.randrange(1, 16), step)
            a, b = sample(), sample()
            self.assertEqual(expand(a.intersect(b)), sorted(set(expand(a)) & set(expand(b))))

    def test_all_short_binary_words(self):
        words = Words()
        for n in range(1, 8):
            for text in product(range(2), repeat=n):
                t = words.build(text)
                for m in range(1, min(n, 4)+1):
                    for pat in product(range(2), repeat=m):
                        p = words.build(pat)
                        for i in range(n-m+1):
                            want = [k for k in range(i, i+m+1) if text[k:k+m] == pat]
                            self.assertEqual(expand(words.near(p, t, i, i+m)), want)

    def test_rope_operations(self):
        rng = Random(47)
        words = Words()
        a = b = 0
        x = y = []
        for _ in range(350):
            start = rng.randrange(len(y)+1)
            end = rng.randint(start, min(start+50, len(y)))
            extra = [rng.randrange(4)]
            more = words.join(words.slice(b, start, end), words.build(extra))
            a, b = b, words.join(more, a)
            x, y = y, y[start:end] + extra + x
            i = rng.randrange(len(y))
            self.assertEqual(words.at(b, i), y[i])
            if x:
                j = rng.randrange(len(x))
                size = min(len(x)-j, len(y)-i)
                want = next((k for k in range(size) if x[j+k] != y[i+k]), size)
                self.assertEqual(words.common(a, j, b, i, size), want)
        self.assertEqual(words.size[b], len(y))
        self.assertEqual([words.at(b, i) for i in range(len(y))], y)

    def test_shifted_periods(self):
        words = Words()
        a, b = words.build([0, 1, 1]), words.build([1, 1, 0])
        for _ in range(70):
            a = words.join(a, a)
            b = words.join(b, b)
        length = 3 << 70
        self.assertEqual(words.common(a, 1, b, 0, length-1), length-1)
        self.assertEqual(words.common(a, 1, b, 1, length-1), 1)
        pat = words.slice(a, 0, length//4)
        expected = Progression(0, length//4, 3)
        self.assertEqual(words.near(pat, a, 0, length//4), expected)
        self.assertLess(len(words.crossings), 50000)
