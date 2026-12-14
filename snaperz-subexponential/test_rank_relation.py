"""Checks of the finite-alphabet version of the difficult substring scan."""

import unittest
from random import Random

from local_history_words import Words
from rank_relation import Relation
from test_rank_disjoint import pulse
from test_support_product import repeat


class RelationTests(unittest.TestCase):
    def test_four_inputs(self):
        def allowed(a, b, c, d):
            return a == b or a+c != b+d

        rng = Random(921)
        for k in (64, 75, 120, 173):
            for _ in range(10):
                w = Words()
                rows = [(i % 3, *[rng.randrange(4) for _ in range(3)]) for i in range(k)]
                good = [(a, b, c, d if allowed(a, b, c, d) else d+1)
                        for a, b, c, d in rows]
                for data in (rows, good):
                    words = tuple(w.build(tape) for tape in zip(*data))
                    truth = all(allowed(*row) for row in data)
                    for limit in (1, 4, 8):
                        test = Relation(w, limit, allowed)
                        result = test.certify(*words)
                        if limit == 8 or result is not None:
                            self.assertIs(result, truth)

    def test_default_and_cancellation(self):
        w = Words()
        p, q = (1 << 40)+1, (1 << 40)+3
        n = p*q
        a, b = pulse(w, n, 0, p), pulse(w, n, 0, q)
        c = pulse(w, n, 0, n)
        # Dense zero sets overflow the gap budget. Only the first pulse is shared.
        d = repeat(w, w.letter(2), n)
        check = Relation(w, 1, lambda i, j, k, v: i*j == k and v == 2)
        self.assertTrue(check.certify(a, b, c, d))
        self.assertFalse(check.certify(a, b, pulse(w, n, 1, n), d))
        self.assertEqual(check.splits, 0)

    def test_only_a_copy_decides(self):
        w = Words()
        a, b = w.letter(0), w.letter(1)
        for _ in range(35):
            a, b = w.join(a, b), w.join(b, a)
        test = Relation(w, 4, lambda x, y, z: x == y and y != z)
        self.assertTrue(test.certify(a, a, b))
        self.assertGreater(test.copies, 0)
