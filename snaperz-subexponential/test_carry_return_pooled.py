"""Check dictionary reuse after independently parsed task results are merged."""

from random import Random
import unittest

from carry_return_nested import Dictionary, Limit, Sample
from carry_return_nested_words import UniformWords
from carry_return_pooled import Pooled, PooledLearner, overlay, overloaded
from carry_return_strides import Gaps, Parities
from snaperz import reference_count


def read(w, data, depth, product, prior=None, reuse=False, cap=3):
    h = PooledLearner(Sample(w), len(data)+1, depth=depth, product=product,
                      prior=prior, reuse=reuse)
    i = 0
    while i < len(data):
        trial, limit = h.propose(i)
        size = min(limit, len(data)-i, cap)
        good = 0
        if size:
            text = h.block(i, trial, size)
            while good < size and text.at(w, good) == data[i+good]:
                good += 1
        literal = data[i+good] if not size or good < size else None
        h.accept(i, trial, good, literal)
        i += good+int(literal is not None)
    return h.seal()


def contents(w, root):
    return bytes(w.at(root, i) for i in range(w.size[root]))


def book(w, data):
    b = Dictionary()
    b.append(w, w.build(data), range(len(data)))
    return b


class Tests(unittest.TestCase):
    def verify(self, w, b):
        text = contents(w, b.data)
        lower = {m: contents(w, c.data) for m, c in b.books.items() if c.data}
        pos = 0
        for anchor in b.anchors:
            self.assertGreaterEqual(anchor, pos)
            piece = text[pos:anchor+1]
            self.assertTrue(piece[:-1] in text[:pos] or
                            any(all(piece[i::m] in other for i in range(m))
                                for m, other in lower.items()), (pos, piece, text))
            pos = anchor+1
        self.assertEqual(pos, len(text))
        for child in b.books.values():
            self.verify(w, child)

    def test_band_limit(self):
        self.assertEqual(overloaded([3, 4, 5, 6], 16), (True, 2))
        self.assertEqual(overloaded([9, 10, 11, 12], 16), (False, 2))
        self.assertIsNone(overloaded([3, 4, 9, 10], 16))
        w = UniformWords()
        h = PooledLearner(Sample(w), None, depth=0, product=1)
        for t in range(13):
            trial, size = h.propose(t)
            self.assertEqual(size, 0)
            h.accept(t, trial, 0, t)
        with self.assertRaises(Limit):
            h.propose(13)
        self.assertEqual(overloaded(h.starts, h.length), (True, 2))

    def test_automatic(self):
        for circuit in (Gaps, Parities):
            counter = Pooled(initial_budget=1, circuit=circuit)
            self.assertEqual(counter.packed(11), reference_count(11))
            self.assertEqual(counter.initial_budget, 1)
            for h in counter.histories.values():
                self.assertGreater(h.product, 1)
                self.assertEqual(h.depth, h.product.bit_length()-1)

    def test_packed(self):
        for circuit in (Gaps, Parities):
            for depth in (0, 1, 2):
                for n in (1, 4, 8, 11):
                    counter = Pooled(initial_budget=4, depth=depth, circuit=circuit)
                    self.assertEqual(counter.packed(n), reference_count(n))
                    if n > 1:
                        for h in counter.histories.values():
                            self.verify(counter.words, h.seal())
        with self.assertRaises(ValueError):
            Pooled(depth=-1)
        with self.assertRaises(ValueError):
            Pooled().packed(0)

    def test_crossing_private_joins(self):
        w = UniformWords()
        initial = book(w, b'01234')
        addition = read(w, b'567801234567', 0, 1, prior=initial, cap=8)
        self.assertIn(8, addition.anchors)
        initial.deposit(w, book(w, b'9'))
        initial.deposit(w, addition)
        self.verify(w, initial)

        # A reuse-only call can cross several pending joins in its source.
        initial = book(w, b'01234')
        private = overlay(w, overlay(w, initial))
        self.assertEqual(private.cuts, (5,))
        private.deposit(w, book(w, b'56'))
        other = overlay(w, private)
        other.deposit(w, book(w, b'789'))
        package = read(w, b'0123456789', 0, 1, prior=other, reuse=True, cap=9)
        self.assertIn(4, package.anchors)
        self.assertIn(6, package.anchors)
        initial.deposit(w, book(w, b'X56Y789'))
        initial.deposit(w, package)
        self.verify(w, initial)

    def test_children_and_reuse(self):
        rng = Random(581)
        for depth, product in ((1, 3), (2, 6), (3, 8)):
            w = UniformWords()
            seed = bytes(rng.randrange(4) for _ in range(90))
            base = read(w, seed, depth, product)
            self.verify(w, base)
            snapshot = contents(w, base.data)
            packages = []
            for _ in range(4):
                data = bytes(rng.randrange(5) for _ in range(96))+seed[12:59]
                package = read(w, data, depth, product, prior=base)
                self.assertEqual(contents(w, package.data), data)
                self.assertEqual(contents(w, base.data), snapshot)
                packages.append(package)
            for package in reversed(packages):
                base.deposit(w, package)
            self.verify(w, base)
            text = contents(w, base.data)
            for i in range(0, len(text)-120, 63):
                data = text[i:i+120]
                copy = read(w, data, depth, product, prior=base, reuse=True)
                self.assertEqual(contents(w, copy.data), data)


if __name__ == '__main__':
    unittest.main()
