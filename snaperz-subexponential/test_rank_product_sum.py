"""Compare separate grammar sums with progression and product targets."""

import unittest
from random import Random

from local_history_words import Progression, Words
from rank_product_sum import ProductSum, equal_sum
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


class ProductTests(unittest.TestCase):
    def test_literal_comparisons(self):
        rng = Random(765)
        for n in (54, 100, 193):
            w = Words()
            xs = [rng.randrange(-3, 5) for _ in range(n)]
            ys = [rng.randrange(-3, 5) for _ in range(n)]
            zs = [rng.randrange(-5, 6) for _ in range(n)]
            target = [x*y-z for x, y, z in zip(xs, ys, zs)]
            words = [w.build(data) for data in (xs, ys, zs)]
            check = ProductSum(w, 4)
            self.assertTrue(check.certify(*words, w.build(target)))
            target[-2] -= 1
            self.assertFalse(check.certify(*words, w.build(target)))

    def test_arbitrary_summands(self):
        w = Words()
        n = 1 << 20
        x, y = pulse(w, n, 0, 130), pulse(w, n, 1, 132)
        left, right = w.letter(1), w.letter(-1)
        for _ in range(20):
            left, right = w.join(left, right), w.join(right, left)
        check = ProductSum(w, 1)
        self.assertIsNone(check._decompose(left))
        self.assertTrue(check.arithmetic(x, y, left, right))
        bad = w.join(w.slice(right, 0, n-1), w.letter(5))
        self.assertFalse(check.arithmetic(x, y, left, bad))

    def test_mixed_residues(self):
        rng = Random(87)
        w = Words()
        a, b = [], []
        for i in range(150):
            a.extend((2+(i == 9), rng.randrange(3), int(i % 7 == 0)))
            b.extend((rng.randrange(4), 5-(i == 43), int(i % 9 == 0)))
        target = [x*y for x, y in zip(a, b)]
        x, y = w.build(a), w.build(b)
        check = ProductSum(w, 3)
        self.assertIsNone(check._decompose(x))
        self.assertIsNone(check._decompose(y))
        self.assertTrue(check.arithmetic(x, y, w.build(target)))
        for j in (3*9, 3*43+1, 3*63+2):
            bad = target.copy()
            bad[j] += 1
            self.assertFalse(check.arithmetic(x, y, w.build(bad)))

    def test_earlier_pair_with_changed_summands(self):
        w = Words()
        base = [i.bit_count() % 2 for i in range(128)]
        copies = 1 << 28
        x = repeat(w, w.build(base), copies)
        y = repeat(w, w.build(1-i for i in base), copies)
        # The product repeats every block. The two summands change on
        # alternate blocks, so a valid copy can require comparing sums.
        a = repeat(w, w.build([0]*128+[1]*128), copies//2)
        b = repeat(w, w.build([0]*128+[-1]*128), copies//2)
        check = ProductSum(w, 2)
        self.assertTrue(check.certify(x, y, a, b))
        self.assertGreater(check.copies, 0)
        bad = w.join(w.slice(b, 0, w.size[b]-1), w.letter(4))
        self.assertFalse(check.certify(x, y, a, bad))
