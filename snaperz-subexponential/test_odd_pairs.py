import unittest
from collections import Counter

from fuss_sweep import sweep, words
from odd_pairs import certificate, emit, first, parse, root, split_step


def odds(p):
    return tuple(x for x, v in Counter(p).items() if v % 2)


class OddPairsTests(unittest.TestCase):
    def test_single(self):
        for n in range(1, 12, 2):
            for p in words(n, 1):
                if len(odds(p)) > 1:
                    with self.assertRaises(ValueError):
                        parse(p)
                    continue
                args = parse(p)
                self.assertEqual(p, emit(*args))
                after = sweep(sweep(p, 1), 1)
                self.assertEqual(split_step(*args), (odds(after), after), p)

    def test_first(self):
        for n in range(1, 10, 2):
            for p in words(n, 1):
                if len(odds(p)) > 1:
                    continue
                w, a, z = parse(p)
                calls = []

                def visit(v, target, calls=calls):
                    calls.append(target)
                    start = v
                    for t in range(1, 10000):
                        v = sweep(v, 2)
                        if v[-1] == target:
                            return t, v
                        if v == start:
                            return None
                    raise AssertionError('short oracle missed its return')

                answer = first(w, a, z[0] if z else None, visit)
                self.assertLessEqual(len(calls), 1)
                x = p
                for t in range(1, 10000):
                    x = sweep(sweep(x, 1), 1)
                    if len(odds(x)) > 1:
                        self.assertEqual(answer, (t, odds(x)), p)
                        break
                    if x == p:
                        self.assertIsNone(answer)
                        break
                else:
                    self.fail('missed first event or return')

    def test_root(self):
        for n in (*range(3, 100, 2), 145, 177, 209, 353, 511):
            expected = root(n)
            p = sweep((0,)*n, 1)
            for k in range(expected.step):
                w, a, _ = parse(p)
                self.assertEqual(len(w), n//2-max(0, k-expected.contact))
                self.assertEqual(bool(w and w[-1] == a),
                                 expected.contact <= k < expected.step-1)
                p = sweep(sweep(p, 1), 1)
            self.assertEqual(odds(p), expected.odd)

    def test_certificate(self):
        self.assertTrue(certificate())
