"""Test certified skipping and fresh-factor accounting on pairs of bit streams."""

import unittest
from itertools import pairwise, product
from random import Random

from local_history_words import Words
from rank_disjoint import Disjoint
from test_support_product import repeat


def pulse(w, n, first, period):
    zero, one = w.letter(0), w.letter(1)
    cycle = w.join(one, repeat(w, zero, period-1))
    q, r = divmod(n-first, period)
    tail = w.join(repeat(w, cycle, q), w.slice(cycle, 0, r))
    return w.join(repeat(w, zero, first), tail)


def easy(u, limit):
    def runs(hits):
        gaps = [b-a for a, b in pairwise(hits)]
        return sum(i == 0 or d != gaps[i-1] for i, d in enumerate(gaps))

    for q in range(1, limit+1):
        for r in range(q):
            a = [i for i in range(r, len(u), q) if u[i] == 1]
            b = [i for i in range(r, len(u), q) if u[i] == 2]
            if min(len(a), len(b)) > limit and max(runs(a), runs(b)) > limit:
                break
        else:
            return True
    return False


class DisjointTests(unittest.TestCase):
    def test_exact_on_short_inputs(self):
        w = Words()
        scan = Disjoint(w, 1)
        for n in range(7):
            words = [(bits, w.build(bits)) for bits in product(range(2), repeat=n)]
            for a, x in words:
                for b, y in words:
                    self.assertEqual(scan.certify(x, y), not any(i*j for i, j in zip(a, b)))

    def test_freshness_budget(self):
        rng = Random(774)
        for n in (17, 47, 76):
            w = Words()
            for _ in range(12):
                data = tuple(rng.randrange(3) for _ in range(n))
                x = w.build(int(i == 1) for i in data)
                y = w.build(int(i == 2) for i in data)
                for scale in (1, 2, 4):
                    scan = Disjoint(w, scale)
                    self.assertEqual(scan.arithmetic(x, y) is True, easy(data, scale))
                    # Count the difficult joint words at the relevant lengths.
                    k = 1
                    small = True
                    while k <= n:
                        factors = {data[t:t+k] for t in range(n+1-k)}
                        small &= sum(not easy(f, scale) for f in factors) <= k*scale
                        k *= 2
                    result = scan.certify(x, y)
                    self.assertIsNot(result, False)
                    if small:
                        self.assertTrue(result)

    def test_drifts_and_one_change(self):
        w = Words()
        m = (1 << 64)+1
        n = 2*m*(m+1)
        x = pulse(w, n, 0, 2*m)
        y = pulse(w, n, 1, 2*(m+1))
        scan = Disjoint(w, 1)
        self.assertTrue(scan.certify(x, y))
        self.assertEqual(scan.splits, 0)
        self.assertFalse(scan.certify(x, pulse(w, n, 2, 2*(m+1))))

    def test_different_methods_on_one_word(self):
        w = Words()
        m, n = (1 << 24)+1, 1 << 52
        x = pulse(w, n, 0, 2*m)
        y = pulse(w, n, 1, 2*(m+1))
        a, b = w.letter(0), w.letter(1)
        for _ in range(52):
            a, b = w.join(a, b), w.join(b, a)
        u, v = w.join(x, a), w.join(y, b)
        scan = Disjoint(w, 4)
        self.assertIsNone(scan.arithmetic(u, v))
        self.assertTrue(scan.certify(u, v))
        self.assertGreater(scan.copies, 0)
        self.assertLess(scan.splits, 300)
        late = w.join(w.slice(v, 0, 2*n-2), w.build([1, 1]))
        self.assertIs(scan.certify(u, late), False)
