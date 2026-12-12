from itertools import product
from math import gcd
from random import Random
import unittest

from height_three_shift import (
    BLOCKS, certificate, decode, diagonal, fixed_count, periods, state, valid,
)
from ring_dynamics import ring_inverse


class HeightThreeTests(unittest.TestCase):
    def test_pairs(self):
        self.assertEqual(certificate(), 628)
        for bits in product(range(2), repeat=5):
            h = diagonal(bits)
            for s in (0, 7, 94, 103):
                w = h[s:]+h[:s]
                self.assertTrue(valid(w))
                x = state(w)
                self.assertEqual(state(w, 1), ring_inverse(x))
                self.assertEqual(decode(x), w*(15//gcd(len(w), 15)))
                self.assertEqual(sum(x), len(x))
                self.assertLessEqual(max(x), 4)

    def test_orders(self):
        for bits in ((0,), (1,), (1, 0), (0, 1, 1), (0, 1)*2, (0, 1, 0, 1, 1)):
            h = diagonal(bits)
            space, time = periods(h)
            x = y = state(h)
            self.assertEqual(bytes(x+x).index(bytes(x), 1), space)
            for t in range(1, time+1):
                y = ring_inverse(y)
                self.assertEqual(x == y, t == time)
                self.assertEqual(y, state(h, t))
            self.assertEqual(state(h, -(1 << 500)), state(h, -(1 << 500) % time))

    def test_counts(self):
        # Exhaust all labelled diagonal words through 15*48 cells.
        # Distinct diagonal phases must give distinct sampled states.
        all_words = {}
        for r in range(1, 9):
            for bits in product(range(2), repeat=r):
                h = diagonal(bits)
                if len(h) // gcd(15, len(h)) <= 48:
                    all_words.setdefault(len(h), set()).update(h[i:]+h[:i] for i in range(len(h)))
        for n in range(1, 49):
            words = all_words.get(15*n, ())
            self.assertEqual(fixed_count(n), len(words))
            self.assertEqual(len({state(h) for h in words}), len(words))
            for t in (1, 19, 54, 285, 570, 15*n):
                d = gcd(15*n, 2*t)
                self.assertEqual(fixed_count(n, t), len(all_words.get(d, ())))
        self.assertEqual(fixed_count(19), 285)

    def test_reject(self):
        rng = Random(15)
        for x in ((), (1,), (1,)*19, (0,)*18+(19,), (0, 1, 2)*19):
            with self.assertRaises(ValueError):
                decode(x)
        for h in BLOCKS:
            k = rng.randrange(len(h))
            bad = h[:k]+(h[k]+1,)+h[k+1:]
            self.assertFalse(valid(bad))
            with self.assertRaises(ValueError):
                state(bad)
        with self.assertRaises(ValueError):
            state(BLOCKS[1], width=1)
