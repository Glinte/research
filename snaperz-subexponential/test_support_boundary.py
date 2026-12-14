"""Independent short-stretch tests for the pair counter."""

from itertools import product
import unittest

from idle_history import _Wrong
from local_history_words import Words
from snaperz import reference_count
from support_boundary import Boundary, BoundaryVerify
from test_support_repeat import lap, records
from test_support_unmarked import proposal


class BoundaryTests(unittest.TestCase):
    def test_packed(self):
        for n in range(1, 16):
            self.assertEqual(Boundary().packed(n), reference_count(n))

    def test_prefixes(self):
        for n in range(1, 14):
            rows = lap(n)
            w = Words()
            data, _ = proposal(w, n, len(rows))
            verify = BoundaryVerify(w, n)
            for t in range(1, len(rows)+1):
                frame = verify.prefix(data, t)
                self.assertEqual(tuple(a.x for a in frame.tails), rows[t % len(rows)])
                self.assertEqual(frame.parity, sum(x[-1] for x in rows[:t]) % 2)

    def test_masks(self):
        for n in range(2, 20):
            rows = [x+(0,) for x in lap(n)]
            w = Words()
            verify = BoundaryVerify(w, n)
            data, _ = proposal(w, n, len(rows))
            for i in range(1, n):
                a = verify.records(data[i-1, 0], True)
                b = verify.records(data[i, 0], False)
                x, l = verify.boundaries(a, True)
                y, r = verify.boundaries(b, False)
                left = right = 0
                for j, (c, overlap, chi, u, after, _) in enumerate(records(rows, i)):
                    m = c[1]
                    if m in (2, 3):
                        self.assertEqual(w.at(x, j), (c, 0))
                        self.assertEqual(w.at(y, j), (c, 0))
                        left = left+1 if overlap == m-1 else 0
                        right = right+1 if chi else 0
                        self.assertEqual(right, left*(1-after))
                    else:
                        self.assertEqual(w.at(x, j), (c, left))
                        self.assertEqual(w.at(y, j), (c, right))
                        self.assertEqual(right, left*(1-u))
                        left = right = 0
                self.assertEqual((left, right), (l, r))

    def test_false_short_sequences(self):
        # Exhaust the two marks on one stretch, with either forced or free
        # outgoing right support. The signed discharge terms predict the
        # reduced product even on spurious marks.
        w = Words()
        verify = BoundaryVerify(w, 6)
        verify.records = lambda word, left: word
        for seq in product(product(range(2), repeat=2), repeat=4):
            for end in (None, 1, 5):
                a, chi = zip(*seq)
                m = (2, 3, 2, 3)
                expected = False
                for right in ([0] if end == 1 else [0, 1]):
                    candidate = []
                    for bit in reversed(a):
                        right = 1-int(bit and not right)
                        candidate.append(1-right)
                    expected |= tuple(reversed(candidate)) == chi
                keys = [(1, z) for z in m]
                left = [(c, c[1]-1-i) for c, i in zip(keys, a)]
                target = [(c, j) for c, j in zip(keys, chi)]
                if end:
                    left.append(((1, end), 0))
                    target.append(((1, end), 0))
                terms = [-(c[1]-2)*j for c, j in target]
                try:
                    verify.check_runs(None, 1, w.build(left), w.build(target), 0, 0,
                                      w.build([0]*len(left)), w.build(terms))
                    passed = True
                except _Wrong:
                    passed = False
                self.assertEqual(passed, expected, (seq, end))

    def test_compressed_switch(self):
        # One visible switch inside a block of about 2^36 identical keys.
        w = Words()
        v = BoundaryVerify(w, 5)
        v.records = lambda word, left: word

        def copies(x):
            node = w.letter(x)
            for _ in range(35):
                node = w.join(node, node)
            return node

        a, b = ((1, 2), 0), ((1, 2), 1)
        x, y = copies(a), copies(b)
        one = w.letter(b)
        left = w.join(x, w.join(one, x))
        right = w.join(x, w.join(w.letter(a), y))
        zero = w.join(copies(0), w.join(w.letter(0), copies(0)))
        v.check_runs(None, 1, left, right, 0, 0, zero, zero)
        wrong = w.join(x, w.join(y, one))
        with self.assertRaises(_Wrong):
            v.check_runs(None, 1, left, wrong, 0, 0, zero, zero)

    def test_whole_lap_power(self):
        w = Words()
        v = BoundaryVerify(w, 7)
        data, tails = proposal(w, 7, 28)
        for _ in range(22):
            data = {k: w.join(x, x) for k, x in data.items()}
        self.assertIsNone(v.prefix(data, 28 << 22))
        frame = v.prefix(data, 28 << 22, unique=False)
        self.assertEqual((frame.tails, frame.parity), (tails, 0))
