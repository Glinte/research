"""Compare separate grammar sums with progression and product targets."""

import unittest
from random import Random

from local_history_words import Progression, Words
from rank_product_sum import equal_sum
from test_rank_disjoint import pulse
from test_support_product import repeat


class SumTests(unittest.TestCase):
    def test_signed_terms(self):
        rng = Random(765)
        for r in range(1, 5):
            for n in (1, 64, 125):
                w = Words()
                target = []
                values = [0]*n
                for _ in range(5):
                    start, gap = rng.randrange(n), rng.randrange(1, 11)
                    end = start+gap*rng.randrange((n-1-start)//gap+1)
                    weight = rng.randrange(-8, 9)
                    target.append((weight, Progression(start, end, gap)))
                    for j in range(start, end+1, gap):
                        values[j] += weight
                streams = []
                for _ in range(r-1):
                    noise = [rng.randrange(-5, 6) for _ in range(n)]
                    streams.append(w.build(noise))
                    values = [a-b for a, b in zip(values, noise)]
                streams.append(w.build(values))
                self.assertTrue(equal_sum(w, streams, target))
                j = rng.randrange(n)
                self.assertFalse(equal_sum(w, streams, [*target, (1, Progression(j, j))]))

    def test_coprime(self):
        w = Words()
        p, q = 129, 131
        n = 3*p*q
        roots = [pulse(w, n, 0, gap) for gap in (p, q)]
        target = [(1, Progression(0, n-gap, gap)) for gap in (p, q)]
        self.assertTrue(equal_sum(w, roots, target))
        target.append((-1, Progression(n//2, n//2)))
        self.assertFalse(equal_sum(w, roots, target))

    def test_long_target(self):
        w = Words()
        n = 1 << 60
        root = repeat(w, w.letter(2), n)
        target = [(2, Progression(j, n-2+j, 2)) for j in (0, 1)]
        self.assertTrue(equal_sum(w, [root], target))
        i = n-789
        self.assertFalse(equal_sum(w, [root], [*target, (1, Progression(i, i))]))
