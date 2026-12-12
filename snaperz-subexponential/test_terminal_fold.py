import unittest

from arithmetic_return_family import inverse_sweep
from defect_front import front
from snaperz import reference_count, states, sweep
from terminal_fold import (Result, audit_fold, first_contact, fold, forbidden,
                           passes_first, unfold_pair)


def literal(left, k):
    x = start = (1,)*(left+k)
    t = v = 0
    while True:
        y = sweep(x)
        t += 1
        v += x[-1]
        if fold(y, k) != sweep(fold(x, k)):
            return Result(t, True, v)
        if y == start:
            return Result(t, False, v)
        x = y


class TerminalFoldTests(unittest.TestCase):
    def test_inverse_pattern(self):
        for n in range(3, 10):
            for x in states(n):
                y = inverse_sweep(x)
                for k in range(2, n):
                    self.assertEqual(forbidden(x, k),
                                     inverse_sweep(fold(x, k)) != fold(y, k))

    def test_pair_inverse(self):
        for n in range(4, 13, 2):
            for x in states(n):
                if front(x) is None:
                    y = fold(x, 2)
                    self.assertEqual(unfold_pair(y), x)
                    self.assertEqual(sweep(y), fold(sweep(x), 2))

    def test_contact(self):
        for left in range(1, 65):
            u = (1,)*left
            d = first_contact(left)
            for t in range(1, d+1):
                u = sweep(u)
                self.assertEqual(bool(u[-1]), t == d)
        for d in (1, 2, 6, 16, 436):
            for k in range(2, 33):
                z = (1,)*k
                for _ in range(d-1):
                    z = sweep(z)
                if k >= 16:
                    self.assertEqual(z[0], 1 if d == 1 else 2)
                for left in range(1, 17):
                    if d == first_contact(left):
                        self.assertEqual(passes_first(left, k), z[0] == k)

    def test_audit(self):
        for n in range(3, 25):
            for k in range(2, n):
                r = audit_fold(n-k, k)
                self.assertEqual(r, literal(n-k, k))
                if not r.fail:
                    self.assertEqual(r.count(n), reference_count(n))
                else:
                    self.assertIsNone(r.count(n))

    def test_four(self):
        for left, t in [(8, -34), (16, -470), (24, 478), (32, 9310),
                        (40, 1936), (48, 1778), (80, 1778), (88, 6900)]:
            answer = audit_fold(left, 4)
            self.assertEqual(answer, literal(left, 4))
            self.assertEqual((answer.steps, answer.fail), (abs(t), t > 0))
