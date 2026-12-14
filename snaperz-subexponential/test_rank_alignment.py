import unittest
from random import Random

from local_history_words import Words
from rank_alignment import Separation


def repeat(w, x, count):
    y = 0
    while count:
        if count % 2:
            y = w.join(y, x)
        x = w.join(x, x)
        count //= 2
    return y


def separate(seq, a, b, scale):
    """Literal components of close equal neighborhoods."""
    n = len(seq)
    parent = list(range(n))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for d in range(1, n//(2*scale)+1):
        radius = scale*d
        for i in range(radius, n-radius-d):
            if seq[i-radius:i+radius+1] == seq[i+d-radius:i+d+radius+1]:
                parent[find(i)] = find(i+d)
    return {find(i) for i in a}.isdisjoint(find(i) for i in b)


class SeparationTests(unittest.TestCase):
    def test_components(self):
        rng = Random(556)
        for n in (10, 201, 321, 605):
            for period in (1, 2, 7, 42):
                symbols = [i % period for i in range(n)]
                symbols[n//5] = -1
                w = Words()
                check = Separation(w)
                for scale in (1, 2):
                    a = {rng.randrange(n//4, 3*n//4) for _ in range(8)}
                    for b in (a, {rng.randrange(n) for _ in range(8)},
                              {i for i in range(n) if symbols[i] == -1}):
                        x, y = (w.build((v, i in mask) for i, v in enumerate(symbols))
                                for mask in (a, b))
                        yes = check.certify(x, y, scale)
                        if a & b:
                            self.assertFalse(yes)
                        if separate(symbols, a, b, scale):
                            self.assertTrue(yes)

    def test_inconclusive(self):
        w = Words()
        check = Separation(w)
        x = w.build((0, i == 511) for i in range(1024))
        y = w.build((0, i == 510) for i in range(1024))
        self.assertFalse(check.certify(x, y, 1))
        self.assertTrue(check.certify(x, y, 8))
        self.assertFalse(check.certify(x, x, 8))

    def test_compressed(self):
        w = Words()
        check = Separation(w)
        x = repeat(w, w.build([(0, True), (1, False), (2, False)]), 1 << 30)
        y = repeat(w, w.build([(0, False), (1, False), (2, True)]), 1 << 30)
        self.assertTrue(check.certify(x, y, 1))
        x = repeat(w, w.build([(0, True), (1, False), (0, False)]), 1024)
        y = repeat(w, w.build([(0, False), (1, False), (0, True)]), 1024)
        self.assertTrue(check.certify(x, y, 1))
        self.assertGreater(check.groups, 0)
        self.assertLess(check.groups, 1 << 19)
        self.assertFalse(check.certify(x, x, 1))

    def test_domain(self):
        w = Words()
        check = Separation(w)
        self.assertTrue(check.certify(0, 0, 1))
        x = w.letter((0, False))
        self.assertFalse(check.certify(x, w.letter((1, False)), 1))
        for bad in (0, -1, 1.5):
            with self.assertRaises(ValueError):
                check.certify(x, x, bad)
