"""Signed update checks with actual residual queues on independent tails."""

from collections import Counter
from itertools import product
import unittest

from erasure_polynomials import insert, levels
from local_score_obstruction import sector
from paired_erasure_clocks import paired_step
from queue_cycles import drive
from reverse_erasure import dual
from snaperz import states, sweep
from test_erasure_law import coverage
from test_erasure_traffic import run


def erasers(h):
    for n in range(h+1):
        for x in states(n):
            y, w = run(x, (0,)*h)
            if not y:
                yield x, w


def power(terms, j, limit, paired=False):
    """Apply B^j on finite words, retaining coefficients through limit."""
    for _ in range(j):
        updated = Counter()
        for (m, word), c in terms.items():
            if c:
                updated[m, (0,)+word] += c
                if m < limit:
                    updated[m+1, (1,)+word] += c
                    updated[m+1, (0,)+insert(word, paired)] -= c
        terms = updated
    return terms


class ErasureOperatorsTest(unittest.TestCase):
    def test_signed_cancellation(self):
        for j in range(8):
            source = tuple(erasers(j))
            target = tuple(erasers(j+1))
            for tail in product(range(2), repeat=4):
                # T_(j+1) - B T_j on a tail equals the residual sum U_(j+1).
                diff = Counter((len(x), w+tail) for x, w in target)
                expected = Counter()
                for x, w in source:
                    m = len(x)
                    diff[m, (0,)+w+tail] -= 1
                    diff[m+1, (1,)+w+tail] -= 1
                    diff[m+1, (0,)+drive((1,), w+tail)] += 1
                    residual, emitted = run(x+(1,), (0,)*j)
                    if residual:
                        expected[m+1, (0,)+emitted+drive(residual, tail)] += 1
                self.assertEqual(diff, expected)

    def test_absolute_coefficient_bound(self):
        for h, layer in enumerate(levels(10)):
            d = Counter(len(x) for x, _ in erasers(h))
            bound = [1]
            for n in range(1, h+1):
                bound.append(d[n]+sum(d[k]*bound[n-k] for k in range(1, n+1)))
            for n, b in enumerate(bound):
                self.assertLessEqual(sum(abs(q[n]) for q in layer.values()), b)

    def test_suffix_of_ones(self):
        for j in range(1, 10):
            tail = (1,)*j
            terms = power({(0, tail): 1}, j, j)
            self.assertEqual(Counter({(n, w): c for (n, w), c in terms.items()
                                      if w[-j:] == tail}),
                             Counter((len(x), w+tail) for x, w in erasers(j)))

    def test_insertion_residence(self):
        for paired in (False, True):
            expected = []
            for h, layer in enumerate(levels(11, paired=paired)):
                if h:
                    last = [sum(w[-1]*q[i] for w, q in layer.items())
                            for i in range(h+1)]
                    self.assertEqual(last, [0]+expected)
                expected = [0]*(h+1)
                for w, q in layer.items():
                    width = 1+sum(w)-sum(insert(w, paired))
                    for i, c in enumerate(q):
                        expected[i] += width*c

    def test_covered_conjugation(self):
        limit = 5
        for j in range(1, 6):
            pairs = []
            for n in range(limit+1):
                for x in states(n):
                    seen = set()
                    y = x
                    for _ in range(j):
                        y = sweep(y)
                        seen.update(i for i, a in enumerate(y) if a)
                    if len(seen) == n:
                        pairs.append((x, y))
            for tail in product(range(2), repeat=3):
                source = Counter((len(y), drive(y, tail)) for _, y in pairs)
                target = Counter((len(x), drive(x, (0,)*j+tail)) for x, _ in pairs)
                self.assertEqual(power(source, j, limit), target)

    def test_paired_coverage_and_reversal(self):
        def phi(x):
            return sweep(dual(x))

        def move(x, a):
            return (x+(2, 0), 0) if a else paired_step(x)

        counts = Counter()
        complete = Counter()
        for n in range(6):
            for x in states(2*n):
                if n and sector(x) != 1:
                    continue
                for a in range(2):
                    y, b = move(x, a)
                    self.assertEqual(move(phi(y), b), (phi(x), a))
                for h in range(1, 9):
                    counts[h, n] += coverage(x, 2*h)
                    if n <= h <= 5:
                        y, w = run(x, (0,)*(2*h))
                        if not y:
                            complete[h, n, w[::2]] += 1
        for h, layer in enumerate(levels(8, paired=True)):
            if not h:
                continue
            zero = layer[(0,)*h]
            for n in range(6):
                self.assertEqual(sum(c*counts[h, n-i] for i, c in enumerate(zero)),
                                 int(n == 0))
            if h <= 5:
                tail = (1,)*h
                terms = power({(0, tail): 1}, h, h, paired=True)
                self.assertEqual(Counter({(n, w): c for (n, w), c in terms.items()
                                          if w[-h:] == tail}),
                                 Counter({(n, w+tail): c
                                          for (j, n, w), c in complete.items() if j == h}))
