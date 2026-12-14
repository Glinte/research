"""Check arithmetic progression decompositions and the packed verifier."""

import unittest
from pathlib import Path
from random import Random
from runpy import run_path

from local_history_words import Words
from snaperz import reference_count
from support_product import Product
from test_support_product import repeat
from test_support_unmarked import proposal

code = run_path(str(Path(__file__).with_name('rank-product-progressions.py')))
decompose, certify = code['decompose'], code['certify']
ProgressionCounter = code['ProgressionCounter']
ProgressionVerify = code['ProgressionVerify']


class Checks(unittest.TestCase):
    def test_sums(self):
        rng = Random(501)
        w = Words()
        for n in range(1, 120):
            values = [rng.randrange(-2, 5) for _ in range(n)]
            tagged = n & 1
            x = w.build([(1, v) for v in values] if tagged else values)
            for scale in (1, 4, n):
                terms = decompose(w, x, tagged, scale)
                if terms is None:
                    self.assertLess(scale, n)
                    continue
                result = [0]*n
                for v, p in terms:
                    for j in range(p.first, p.last+1, p.step):
                        result[j] += v
                self.assertEqual(result, values)

    def test_coprime(self):
        # The variable episodes of the eleven-column strips. Restore the
        # other three fixed episodes as well, on an independent phase.
        w = Words()
        p = (1 << 64)+1
        q = p+2
        length = p*q
        keys = [(13, m) for m in (13, 7, 7, 15)]
        tails = [(1, 1, 9), (1, 1, 1), (0, 0, 4), (-1, -1, -13)]

        def block(i, x):
            letters = (x, *tails[i])
            return w.build(zip(keys, letters) if i < 2 else letters)

        def pulses(i, period, default, pulse):
            tail = repeat(w, block(i, default), period-1)
            return repeat(w, w.join(block(i, pulse), tail), length//period)

        a = pulses(0, p, 7, 3)
        b = pulses(1, q, 0, 1)
        c = pulses(2, q, 0, 2)
        d = pulses(3, q, 0, -9)

        def replace(word, i, v):
            return w.join(w.slice(word, 0, i),
                          w.join(w.letter(v), w.slice(word, i+1, 4*length)))

        # A double episode at the common pulse has a different transfer.
        c = replace(c, 0, 4)
        d = replace(d, 0, -7)
        roots = a, b, c, d
        self.assertTrue(certify(w, roots, 0, 4*length, 4))
        self.assertTrue(certify(w, roots, 19, 4*length-37, 4))
        self.assertFalse(certify(w, (a, b, c, replace(d, 0, -9)), 0, 4*length, 4))
        self.assertFalse(certify(w, (a, b, c, replace(d, 4*length-1, -12)),
                                 0, 4*length, 4))
        self.assertTrue(Product(w).certify(a, b, (c, d), 4, fallback=lambda *x: certify(w, *x)))

    def test_local_fallback(self):
        # The two varying marks use a constant key. The component test
        # fails. Force the progression certificate to operate inside a scan.
        w = Words()
        a = repeat(w, w.build((0, int(i == 1)) for i in range(24)), 8192*4)
        part = repeat(w, w.build((0, int(i == 3)) for i in range(24)), 8192)
        b = 0
        for shift in (18, 0, 6, 12):
            b = w.join(b, w.slice(part, shift, w.size[part]))
            b = w.join(b, w.slice(part, 0, shift))
        self.assertFalse(Product(w).certify(a, b))
        calls = []

        def fallback(roots, u, k, scale):
            if k == w.size[a]:
                return False
            calls.append((u, k))
            return certify(w, roots, u, k, scale)

        self.assertTrue(Product(w).certify(a, b, fallback=fallback))
        self.assertTrue(calls)
        t = w.size[a]-23
        bad = w.join(w.slice(b, 0, t), w.join(w.letter((0, 1)), w.slice(b, t+1, w.size[b])))
        self.assertFalse(Product(w).certify(a, bad, fallback=fallback))

    def test_packed(self):
        for n in range(1, 15):
            self.assertEqual(ProgressionCounter().packed(n), reference_count(n))
        w = Words()
        data, tails = proposal(w, 7, 28)
        for _ in range(35):
            data = {key: w.join(z, z) for key, z in data.items()}
        v = ProgressionVerify(w, 7)
        v.scale = 32
        self.assertIsNone(v.prefix(data, 28 << 35))
        frame = v.prefix(data, 28 << 35, unique=False)
        self.assertEqual((frame.tails, frame.parity), (tails, 0))


if __name__ == '__main__':
    unittest.main()
