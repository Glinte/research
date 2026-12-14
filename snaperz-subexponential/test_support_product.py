"""Compressed arithmetic and the local test used by the support pair verifier."""

from random import Random
import unittest

from local_history_words import Words
from support_product import Product


def repeat(w, word, count):
    if count <= 1:
        return word if count else 0
    pair = repeat(w, w.join(word, word), count//2)
    return w.join(pair, word if count % 2 else 0)


class ProductTests(unittest.TestCase):
    def test_independent_periods(self):
        w = Words()
        m = 1_000_001

        def stream(period, ordinary, event):
            cycle = w.join(repeat(w, w.build(ordinary), period-1), w.build(event))
            return repeat(w, cycle, m*(m+1)//period)

        a = stream(m, [(0, 0), (1, 2)], [(0, 1), (1, 2)])
        b = stream(m+1, [(0, 3), (1, 0)], [(0, 3), (1, 1)])
        c = stream(m, [0, 0], [-3, 0])
        d = stream(m+1, [0, 0], [0, -2])
        self.assertEqual(w.size[a], 2*m*(m+1))
        p = Product(w)
        self.assertTrue(p.certify(a, b, (c, d)))
        bad = w.join(w.slice(d, 0, w.size[d]-1), w.letter(0))
        self.assertFalse(p.certify(a, b, (c, bad)))

    def test_neighbor_distinguishes_phases(self):
        w = Words()
        a = repeat(w, w.build([(0, 1), (0, 0), (1, 1)]*2+[(0, 0), (0, 0), (1, 1)]),
                   4*20000)
        b = repeat(w, w.build([(0, 0), (0, 1), (1, 0)]*3+[(0, 0), (0, 0), (1, 0)]),
                   3*20000)
        p = Product(w)
        self.assertTrue(p.certify(a, b))
        self.assertEqual(p.visits, 0)

    def test_local_linearity(self):
        w = Words()
        rng = Random(213)
        for size in (1, 3, 19, 40):
            pattern = [(0, rng.randrange(-8, 8), rng.randrange(-3, 4))
                       for _ in range(size)]
            copies = 1 << 10
            a = repeat(w, w.build((t, i) for t, i, j in pattern), copies)
            b = repeat(w, w.build((t, j) for t, i, j in pattern), copies)
            c = repeat(w, w.build(-i*j for t, i, j in pattern), copies)
            p = Product(w)
            self.assertTrue(p.certify(a, b, [c]))
            if size > 1:
                self.assertGreater(p.skips, 0)
            for x in (0, w.size[c]//2, w.size[c]-1):
                bad = w.join(w.slice(c, 0, x), w.join(w.letter(w.at(c, x)+1),
                                                      w.slice(c, x+1, w.size[c])))
                self.assertFalse(p.certify(a, b, [bad]))

    def test_quadrants(self):
        w = Words()
        p = Product(w)
        # Only one site in each operand can differ from its default.
        for k in (4, 64):
            start = 1024*k
            blank = repeat(w, w.letter((0, 0)), 2*start)
            def change(t):
                return w.join(w.slice(blank, 0, t), w.join(w.letter((0, 1)),
                                                          w.slice(blank, t+1, 2*start)))
            a, b = change(start), change(start+1)
            self.assertTrue(p._stable(a, blank, start, k, 1))
            self.assertFalse(p._stable(a, b, start, k, 1))
        self.assertGreater(p.bins, 0)

    def test_differing_translations(self):
        # A and B have disjoint pulses. Rotate B by a different multiple
        # of six in each quarter. The key distinguishes the two pulse
        # phases only if the neighborhood reaches at least two records.
        for marker in (0, 1):
            w = Words()
            keys = [0, 0, 0, 0, 0, marker]*4
            a = repeat(w, w.build(zip(keys, [0, 1]+[0]*22)), 8192)
            b = repeat(w, w.build(zip(keys, [0, 0, 0, 1]+[0]*20)), 8192)
            left = repeat(w, a, 4)
            right = 0
            for shift in (18, 0, 6, 12):
                right = w.join(right, w.slice(b, shift, w.size[b]))
                right = w.join(right, w.slice(b, 0, shift))
            p = Product(w)
            # With a constant key the test is inconclusive at scale one.
            self.assertEqual(p.certify(left, right), bool(marker))
            self.assertGreater(p.tests, 0)
            if marker:
                # The last A pulse in the third quarter now overlaps B.
                t = 3*w.size[b]-23
                self.assertEqual(w.at(left, t), (0, 1))
                bad = w.join(w.slice(right, 0, t),
                             w.join(w.letter((0, 1)), w.slice(right, t+1, w.size[right])))
                self.assertFalse(p.certify(left, bad))

    def test_reject(self):
        w = Words()
        p = Product(w)
        self.assertTrue(p.certify(0, 0))
        self.assertFalse(p.certify(0, w.letter((0, 0))))
        self.assertFalse(p.certify(w.letter((0, 0)), w.letter((1, 0))))
        with self.assertRaises(ValueError):
            p.certify(0, 0, scale=0)
