"""Signed update checks with actual residual queues on independent tails."""

from collections import Counter
from itertools import product
import unittest

from erasure_polynomials import levels
from queue_cycles import drive
from snaperz import states
from test_erasure_traffic import run


def erasers(h):
    for n in range(h+1):
        for x in states(n):
            y, w = run(x, (0,)*h)
            if not y:
                yield x, w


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
